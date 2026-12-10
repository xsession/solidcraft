//! Electromagnetic waves in a box (Yee's scheme, as `crate::fdtd::Maxwell3D`) on a graphics
//! card: the buffers, the kernels in `maxwell.wgsl` and the steps. The card works in single
//! precision; each step's energy and probe values are kept on it and read once at the end.
use super::{failure, Device};
use crate::{fdtd::EPSILON0, require, Result};
use bytemuck::{Pod, Zeroable};

pub const MAX_PROBES: usize = 16;
const NONE: u32 = u32::MAX;
/// Steps sent to the card at once.
const BATCH: usize = 16;

/// A run of the waves, in SI units.
pub struct Setup {
    pub size: [usize; 3],
    pub spacing: [f64; 3],
    pub dt: f64,
    /// Permittivity along x, y and z, F/m.
    pub permittivity: [f64; 3],
    /// Permeability, H/m.
    pub permeability: f64,
    /// Magnetic walls (no magnetic field in the edge cells); else electric ones.
    pub magnetic_walls: bool,
    /// The electric field at the start, per cell; empty for none.
    pub start: Vec<[f32; 4]>,
    /// A cell whose Ez gains `gains[n]` before step `n + 1`.
    pub driven: Option<usize>,
    pub gains: Vec<f32>,
    /// Cells whose Ez is kept after each step.
    pub probes: Vec<usize>,
    pub steps: usize,
    /// Read the fields back at the end.
    pub fields: bool,
}

pub struct Ran {
    /// The field energy after each step, J.
    pub energy: Vec<f64>,
    /// Each step's Ez at the probes, a row of the probes per step.
    pub probes: Vec<f32>,
    /// The fields at the end per cell, when asked for.
    pub electric: Vec<[f32; 4]>,
    pub magnetic: Vec<[f32; 4]>,
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct Params {
    size: [u32; 4],
    marks: [u32; 4],
    curl_h: [f32; 4],
    curl_e: [f32; 4],
    inverse: [f32; 4],
    weight: [f32; 4],
}

/// The card's memory a run of `cells` cells needs, bytes.
pub fn bytes_for(cells: usize) -> u64 {
    cells as u64 * 32
}

fn storage(device: &wgpu::Device, label: &str, size: u64) -> wgpu::Buffer {
    device.create_buffer(&wgpu::BufferDescriptor {
        label: Some(label),
        size: size.max(16),
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::COPY_SRC,
        mapped_at_creation: false,
    })
}

fn wait(device: &wgpu::Device) -> Result<()> {
    device.poll(wgpu::PollType::Wait { submission_index: None, timeout: Some(std::time::Duration::from_secs(600)) }).map_err(failure)?;
    Ok(())
}

/// `size` bytes of `buffer` from `offset`, read in pieces so the staging buffer stays small.
fn read(device: &wgpu::Device, queue: &wgpu::Queue, buffer: &wgpu::Buffer, size: u64) -> Result<Vec<u8>> {
    const PIECE: u64 = 64 << 20;
    let mut out = Vec::with_capacity(size as usize);
    let mut offset = 0;
    while offset < size {
        let piece = PIECE.min(size - offset);
        let staging = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("waves staging"),
            size: piece,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let mut encoder = device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("waves readback") });
        encoder.copy_buffer_to_buffer(buffer, offset, &staging, 0, piece);
        queue.submit([encoder.finish()]);
        let (send, receive) = std::sync::mpsc::channel();
        staging.slice(..).map_async(wgpu::MapMode::Read, move |result| {
            let _ = send.send(result);
        });
        wait(device)?;
        receive.recv().map_err(failure)?.map_err(failure)?;
        out.extend_from_slice(&staging.slice(..).get_mapped_range().map_err(failure)?);
        staging.unmap();
        offset += piece;
    }
    Ok(out)
}

/// Run all of `setup`'s steps on the card.
pub fn run(gpu: &Device, setup: &Setup) -> Result<Ran> {
    let [nx, ny, nz] = setup.size;
    let cells = nx.checked_mul(ny).and_then(|v| v.checked_mul(nz)).unwrap_or(0);
    require(nx >= 4 && ny >= 4 && nz >= 4 && cells > 0 && cells < 1 << 31, "the grid of the waves is too small or too large for one graphics card")?;
    require(setup.start.is_empty() || setup.start.len() == cells, "the starting field and the cells must agree")?;
    require(setup.probes.len() <= MAX_PROBES && setup.probes.iter().all(|&p| p < cells), "at most 16 probes, each inside the grid")?;
    require(setup.driven.is_none_or(|cell| cell < cells && setup.gains.len() >= setup.steps), "the driven cell needs a gain for each step, inside the grid")?;
    require(setup.steps >= 1 && setup.steps <= 1 << 20, "the waves need 1 to 1048576 steps")?;
    let field = 16 * cells as u64;
    let limit = gpu.limits.max_storage_buffer_binding_size.min(gpu.limits.max_buffer_size);
    require(field <= limit, format!("{cells} cells need buffers of {field} bytes; {} allows {limit}: use fewer cells", gpu.name))?;
    let groups = |n: usize, by: usize| n.div_ceil(by) as u32;
    require(
        groups(nx.max(ny).max(nz), 4) <= gpu.limits.max_compute_workgroups_per_dimension,
        format!("{} cannot run a grid this long along one axis", gpu.name),
    )?;
    let (device, queue) = (&gpu.device, &gpu.queue);
    let memory = device.push_error_scope(wgpu::ErrorFilter::OutOfMemory);
    let electric = storage(device, "electric field", field);
    let magnetic = storage(device, "magnetic field", field);
    if let Some(error) = pollster::block_on(memory.pop()) {
        return Err(failure(format!("{} cannot hold {cells} cells ({} MB): {error}", gpu.name, bytes_for(cells) / 1_000_000)));
    }
    // In pieces: one write of a large field would need as large a staging copy.
    for (piece, at) in setup.start.chunks(1 << 22).zip((0u64..).step_by(16 << 22)) {
        queue.write_buffer(&electric, at, bytemuck::cast_slice(piece));
    }
    let probes = setup.probes.len();
    let drive = storage(device, "drive", 4 * setup.gains.len() as u64);
    queue.write_buffer(&drive, 0, bytemuck::cast_slice(&setup.gains));
    let clock = storage(device, "clock", 4);
    let probe_cells = storage(device, "probe cells", 4 * probes as u64);
    let cells_of: Vec<u32> = setup.probes.iter().map(|&p| p as u32).collect();
    queue.write_buffer(&probe_cells, 0, bytemuck::cast_slice(&cells_of));
    let probe_series = storage(device, "probe series", 4 * (probes * setup.steps) as u64);
    // The energy is summed by the work groups of the electric field's step (4 cells a side),
    // then along rows of those, then planes.
    let along = [nx.div_ceil(4), ny.div_ceil(4), nz.div_ceil(4)];
    let blocks = storage(device, "energy of blocks", 4 * (along[0] * along[1] * along[2]) as u64);
    let rows = storage(device, "energy of rows", 4 * (along[1] * along[2]) as u64);
    let planes = storage(device, "energy of planes", 4 * along[2] as u64);
    let energy = storage(device, "energy", 4 * setup.steps as u64);
    let [dx, dy, dz] = setup.spacing;
    let over_mu = setup.dt / setup.permeability;
    let params = Params {
        size: [nx as u32, ny as u32, nz as u32, u32::from(setup.magnetic_walls)],
        marks: [probes as u32, setup.driven.map_or(NONE, |cell| cell as u32), 0, 0],
        curl_h: [(over_mu / dx) as f32, (over_mu / dy) as f32, (over_mu / dz) as f32, 0.0],
        curl_e: [
            (setup.dt / setup.permittivity[0]) as f32,
            (setup.dt / setup.permittivity[1]) as f32,
            (setup.dt / setup.permittivity[2]) as f32,
            0.0,
        ],
        inverse: [(1.0 / dx) as f32, (1.0 / dy) as f32, (1.0 / dz) as f32, 0.0],
        weight: [
            (setup.permittivity[0] / EPSILON0) as f32,
            (setup.permittivity[1] / EPSILON0) as f32,
            (setup.permittivity[2] / EPSILON0) as f32,
            (setup.permeability / EPSILON0) as f32,
        ],
    };
    let params_buffer = device.create_buffer(&wgpu::BufferDescriptor {
        label: Some("waves parameters"),
        size: std::mem::size_of::<Params>() as u64,
        usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
        mapped_at_creation: false,
    });
    queue.write_buffer(&params_buffer, 0, bytemuck::bytes_of(&params));
    let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
        label: Some("waves"),
        source: wgpu::ShaderSource::Wgsl(include_str!("maxwell.wgsl").into()),
    });
    let entry = |binding: u32, ty: wgpu::BufferBindingType| wgpu::BindGroupLayoutEntry {
        binding,
        visibility: wgpu::ShaderStages::COMPUTE,
        ty: wgpu::BindingType::Buffer { ty, has_dynamic_offset: false, min_binding_size: None },
        count: None,
    };
    let read_only = wgpu::BufferBindingType::Storage { read_only: true };
    let written = wgpu::BufferBindingType::Storage { read_only: false };
    let bound: [(&wgpu::Buffer, wgpu::BufferBindingType); 11] = [
        (&params_buffer, wgpu::BufferBindingType::Uniform),
        (&electric, written),
        (&magnetic, written),
        (&drive, read_only),
        (&clock, written),
        (&probe_cells, read_only),
        (&probe_series, written),
        (&rows, written),
        (&planes, written),
        (&energy, written),
        (&blocks, written),
    ];
    let entries: Vec<wgpu::BindGroupLayoutEntry> = bound.iter().zip(0u32..).map(|((_, ty), binding)| entry(binding, *ty)).collect();
    let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some("waves"), entries: &entries });
    let buffers: Vec<wgpu::BindGroupEntry> =
        bound.iter().zip(0u32..).map(|((buffer, _), binding)| wgpu::BindGroupEntry { binding, resource: buffer.as_entire_binding() }).collect();
    let group = device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some("waves"), layout: &layout, entries: &buffers });
    let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
        label: Some("waves"),
        bind_group_layouts: &[Some(&layout)],
        immediate_size: 0,
    });
    let pipeline = |name: &str| {
        device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some(name),
            layout: Some(&pipeline_layout),
            module: &module,
            entry_point: Some(name),
            compilation_options: Default::default(),
            cache: None,
        })
    };
    let validation = device.push_error_scope(wgpu::ErrorFilter::Validation);
    let whole = [groups(nx, 4), groups(ny, 4), groups(nz, 4)];
    // Each step's passes, in order, with the work groups each is sent to.
    let mut passes = vec![(pipeline("magnetic"), whole), (pipeline("electric_step"), whole)];
    if probes > 0 {
        passes.push((pipeline("record"), [probes as u32, 1, 1]));
    }
    passes.push((pipeline("energy_rows"), [whole[1].div_ceil(8), whole[2].div_ceil(8), 1]));
    passes.push((pipeline("energy_planes"), [whole[2].div_ceil(16), 1, 1]));
    passes.push((pipeline("energy_total"), [1, 1, 1]));
    let mut left = setup.steps;
    while left > 0 {
        let batch = left.min(BATCH);
        let mut encoder = device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("waves steps") });
        for _ in 0..batch {
            for (pipeline, [x, y, z]) in &passes {
                let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: None, timestamp_writes: None });
                pass.set_pipeline(pipeline);
                pass.set_bind_group(0, &group, &[]);
                pass.dispatch_workgroups(*x, *y, *z);
            }
        }
        queue.submit([encoder.finish()]);
        left -= batch;
        // Not too far ahead of the card.
        wait(device)?;
    }
    if let Some(error) = pollster::block_on(validation.pop()) {
        return Err(failure(error));
    }
    let floats = |raw: Vec<u8>| -> Vec<f32> { bytemuck::pod_collect_to_vec(&raw) };
    let scale = 0.5 * EPSILON0 * dx * dy * dz;
    let energy: Vec<f64> = floats(read(device, queue, &energy, 4 * setup.steps as u64)?).iter().map(|&v| f64::from(v) * scale).collect();
    let probes = if probes > 0 { floats(read(device, queue, &probe_series, 4 * (probes * setup.steps) as u64)?) } else { Vec::new() };
    let (mut electric_field, mut magnetic_field): (Vec<[f32; 4]>, Vec<[f32; 4]>) = (Vec::new(), Vec::new());
    if setup.fields {
        electric_field = bytemuck::pod_collect_to_vec(&read(device, queue, &electric, field)?);
        magnetic_field = bytemuck::pod_collect_to_vec(&read(device, queue, &magnetic, field)?);
        if setup.magnetic_walls {
            for (n, v) in magnetic_field.iter_mut().enumerate() {
                let (i, j, k) = (n % nx, (n / nx) % ny, n / (nx * ny));
                if i == 0 || i + 1 == nx || j == 0 || j + 1 == ny || k == 0 || k + 1 == nz {
                    *v = [0.0f32; 4];
                }
            }
        }
    }
    Ok(Ran { energy, probes, electric: electric_field, magnetic: magnetic_field })
}
