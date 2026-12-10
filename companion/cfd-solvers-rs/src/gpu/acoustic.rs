//! Sound in two dimensions by the k-space method (as `crate::acoustics::KSpaceAcoustic2D`, in
//! a uniform medium without loss) on a graphics card: the buffers, the kernels in
//! `acoustic.wgsl` and the steps. The card works in single precision; a step is four Fourier
//! transforms, each a pass per stage.
use super::{failure, Device};
use crate::{require, Result};
use bytemuck::{Pod, Zeroable};

pub const MAX_SENSORS: usize = 4096;
/// Steps sent to the card at once.
const BATCH: usize = 4;

/// A run of the sound, in SI units.
pub struct Setup {
    /// Cells along x and y, each a power of two.
    pub size: [usize; 2],
    pub spacing: [f64; 2],
    pub dt: f64,
    pub sound_speed: f64,
    /// The sound speed of the k-space correction.
    pub reference_sound_speed: f64,
    pub density: f64,
    /// What a step leaves of a field in each column and in each row.
    pub damping_x: Vec<f64>,
    pub damping_y: Vec<f64>,
    /// The velocity (x, y) and the density's two parts at the start, per cell.
    pub velocity: Vec<[f32; 2]>,
    pub parts: Vec<[f32; 2]>,
    /// Cells whose pressure is kept after each step.
    pub sensors: Vec<usize>,
    pub steps: usize,
}

pub struct Ran {
    /// The velocity and the density's two parts at the end, per cell.
    pub velocity: Vec<[f32; 2]>,
    pub parts: Vec<[f32; 2]>,
    /// Each step's pressure at the sensors, a row of the sensors per step.
    pub sensors: Vec<f32>,
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct Params {
    size: [u32; 4],
    medium: [f32; 4],
    wave: [f32; 4],
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct Stage {
    span: u32,
    half: u32,
    axis: u32,
    shift: u32,
    sign: f32,
    pad: [f32; 3],
}

fn buffer(device: &wgpu::Device, label: &str, size: u64, usage: wgpu::BufferUsages) -> wgpu::Buffer {
    device.create_buffer(&wgpu::BufferDescriptor { label: Some(label), size: size.max(16), usage, mapped_at_creation: false })
}

fn wait(device: &wgpu::Device) -> Result<()> {
    device.poll(wgpu::PollType::Wait { submission_index: None, timeout: Some(std::time::Duration::from_secs(600)) }).map_err(failure)?;
    Ok(())
}

fn read(device: &wgpu::Device, queue: &wgpu::Queue, from: &wgpu::Buffer, size: u64) -> Result<Vec<u8>> {
    let staging = buffer(device, "sound staging", size, wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST);
    let mut encoder = device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("sound readback") });
    encoder.copy_buffer_to_buffer(from, 0, &staging, 0, size);
    queue.submit([encoder.finish()]);
    let (send, receive) = std::sync::mpsc::channel();
    staging.slice(..).map_async(wgpu::MapMode::Read, move |result| {
        let _ = send.send(result);
    });
    wait(device)?;
    receive.recv().map_err(failure)?.map_err(failure)?;
    let data = staging.slice(..).get_mapped_range().map_err(failure)?.to_vec();
    staging.unmap();
    Ok(data)
}

/// A pass of a step: a kernel, or a stage of a transform (by its place in the stages).
enum Pass {
    Kernel(usize, bool),
    Stage(usize),
}

/// Run all of `setup`'s steps on the card.
pub fn run(gpu: &Device, setup: &Setup) -> Result<Ran> {
    let [nx, ny] = setup.size;
    let cells = nx.checked_mul(ny).unwrap_or(0);
    require(
        nx.is_power_of_two() && ny.is_power_of_two() && nx >= 4 && ny >= 4 && cells < 1 << 28,
        "the sound's grid needs a power of two of cells along each axis, at least 4, and under 268 million cells in all",
    )?;
    require(
        setup.velocity.len() == cells && setup.parts.len() == cells && setup.damping_x.len() == nx && setup.damping_y.len() == ny,
        "the sound's starting fields and its cells must agree",
    )?;
    require(setup.sensors.len() <= MAX_SENSORS && setup.sensors.iter().all(|&s| s < cells), "at most 4096 sensors on the graphics card, each inside the grid")?;
    require(setup.steps >= 1 && setup.steps <= 1 << 20, "the sound needs 1 to 1048576 steps")?;
    let field = 8 * cells as u64;
    let limit = gpu.limits.max_storage_buffer_binding_size.min(gpu.limits.max_buffer_size);
    require(field <= limit, format!("{cells} cells need buffers of {field} bytes; {} allows {limit}: use fewer cells", gpu.name))?;
    let (device, queue) = (&gpu.device, &gpu.queue);
    let stored = wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::COPY_SRC;
    let memory = device.push_error_scope(wgpu::ErrorFilter::OutOfMemory);
    let work = [buffer(device, "sound work A", field, stored), buffer(device, "sound work B", field, stored)];
    let velocity = buffer(device, "sound velocity", field, stored);
    let parts = buffer(device, "sound density", field, stored);
    if let Some(error) = pollster::block_on(memory.pop()) {
        return Err(failure(format!("{} cannot hold {cells} cells ({} MB): {error}", gpu.name, 4 * field / 1_000_000)));
    }
    queue.write_buffer(&velocity, 0, bytemuck::cast_slice(&setup.velocity));
    queue.write_buffer(&parts, 0, bytemuck::cast_slice(&setup.parts));
    let kept: Vec<f32> = setup.damping_x.iter().chain(&setup.damping_y).map(|&v| v as f32).collect();
    let damping = buffer(device, "sound damping", 4 * kept.len() as u64, stored);
    queue.write_buffer(&damping, 0, bytemuck::cast_slice(&kept));
    let clock = buffer(device, "sound clock", 4, stored);
    let sensors = setup.sensors.len();
    let sensor_cells = buffer(device, "sound sensors", 4 * sensors as u64, stored);
    let cells_of: Vec<u32> = setup.sensors.iter().map(|&s| s as u32).collect();
    queue.write_buffer(&sensor_cells, 0, bytemuck::cast_slice(&cells_of));
    let series = buffer(device, "sound sensor series", 4 * (sensors * setup.steps) as u64, stored);
    let tau = std::f64::consts::TAU;
    let params = Params {
        size: [nx as u32, ny as u32, sensors as u32, 0],
        medium: [
            (setup.sound_speed * setup.sound_speed) as f32,
            (setup.dt / setup.density) as f32,
            (setup.dt * setup.density) as f32,
            (0.5 * setup.reference_sound_speed * setup.dt) as f32,
        ],
        wave: [(tau / (nx as f64 * setup.spacing[0])) as f32, (tau / (ny as f64 * setup.spacing[1])) as f32, (1.0 / cells as f64) as f32, 0.0],
    };
    let uniform = wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST;
    let params_buffer = buffer(device, "sound parameters", std::mem::size_of::<Params>() as u64, uniform);
    queue.write_buffer(&params_buffer, 0, bytemuck::bytes_of(&params));
    let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
        label: Some("sound"),
        source: wgpu::ShaderSource::Wgsl(include_str!("acoustic.wgsl").into()),
    });
    let entry = |binding: u32, ty: wgpu::BufferBindingType| wgpu::BindGroupLayoutEntry {
        binding,
        visibility: wgpu::ShaderStages::COMPUTE,
        ty: wgpu::BindingType::Buffer { ty, has_dynamic_offset: false, min_binding_size: None },
        count: None,
    };
    let read_only = wgpu::BufferBindingType::Storage { read_only: true };
    let written = wgpu::BufferBindingType::Storage { read_only: false };
    let kinds = [wgpu::BufferBindingType::Uniform, read_only, written, written, written, read_only, written, read_only, written];
    let entries: Vec<wgpu::BindGroupLayoutEntry> = kinds.iter().zip(0u32..).map(|(ty, binding)| entry(binding, *ty)).collect();
    let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some("sound"), entries: &entries });
    let stage_layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
        label: Some("sound stage"),
        entries: &[entry(0, wgpu::BufferBindingType::Uniform)],
    });
    // One group reads work buffer A and writes B, the other the reverse.
    let group = |from: usize| {
        let bound = [&params_buffer, &work[from], &work[1 - from], &velocity, &parts, &damping, &clock, &sensor_cells, &series];
        let entries: Vec<wgpu::BindGroupEntry> =
            bound.iter().zip(0u32..).map(|(buffer, binding)| wgpu::BindGroupEntry { binding, resource: buffer.as_entire_binding() }).collect();
        device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some("sound"), layout: &layout, entries: &entries })
    };
    let groups = [group(0), group(1)];
    // The stages of a transform: along x then along y, forward (0) or back (1).
    let stages_of = |sign: f32| -> Vec<Stage> {
        let mut out = Vec::new();
        for (axis, n) in [(0u32, nx), (1u32, ny)] {
            let bits = n.trailing_zeros();
            for s in 0..bits {
                out.push(Stage { span: 2 << s, half: 1 << s, axis, shift: if s == 0 { 32 - bits } else { 32 }, sign, pad: [0.0; 3] });
            }
        }
        out
    };
    let per_transform = (nx.trailing_zeros() + ny.trailing_zeros()) as usize;
    let stage_groups: Vec<wgpu::BindGroup> = stages_of(-1.0)
        .into_iter()
        .chain(stages_of(1.0))
        .map(|stage| {
            let held = buffer(device, "sound stage", std::mem::size_of::<Stage>() as u64, uniform);
            queue.write_buffer(&held, 0, bytemuck::bytes_of(&stage));
            device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: Some("sound stage"),
                layout: &stage_layout,
                entries: &[wgpu::BindGroupEntry { binding: 0, resource: held.as_entire_binding() }],
            })
        })
        .collect();
    let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
        label: Some("sound"),
        bind_group_layouts: &[Some(&layout), Some(&stage_layout)],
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
    let transform = pipeline("transform");
    // Each with whether it leaves its result in the work buffer it writes.
    let kernels = [
        pipeline("pressure"),
        pipeline("pressure_slopes"),
        pipeline("velocity_step"),
        pipeline("velocity_slopes"),
        pipeline("density_step"),
        pipeline("tick"),
    ];
    let forward = (0..per_transform).map(Pass::Stage);
    let back = (per_transform..2 * per_transform).map(Pass::Stage);
    let mut passes: Vec<Pass> = vec![Pass::Kernel(0, true)];
    passes.extend(forward.clone());
    passes.push(Pass::Kernel(1, true));
    passes.extend(back.clone());
    passes.push(Pass::Kernel(2, true));
    passes.extend(forward);
    passes.push(Pass::Kernel(3, true));
    passes.extend(back);
    passes.push(Pass::Kernel(4, false));
    passes.push(Pass::Kernel(5, false));
    let whole = [nx.div_ceil(8) as u32, ny.div_ceil(8) as u32];
    // The work buffer the next pass reads.
    let mut latest = 0;
    let mut left = setup.steps;
    while left > 0 {
        let batch = left.min(BATCH);
        let mut encoder = device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("sound steps") });
        for _ in 0..batch {
            for pass in &passes {
                let (kernel, stage, flips, size) = match pass {
                    Pass::Kernel(5, _) => (kernels.get(5), 0, false, [1, 1]),
                    Pass::Kernel(k, flips) => (kernels.get(*k), 0, *flips, whole),
                    Pass::Stage(s) => (Some(&transform), *s, true, whole),
                };
                let (Some(kernel), Some(group), Some(stage)) = (kernel, groups.get(latest), stage_groups.get(stage)) else { continue };
                let mut sent = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: None, timestamp_writes: None });
                sent.set_pipeline(kernel);
                sent.set_bind_group(0, group, &[]);
                sent.set_bind_group(1, stage, &[]);
                sent.dispatch_workgroups(size[0], size[1], 1);
                drop(sent);
                if flips {
                    latest = 1 - latest;
                }
            }
        }
        queue.submit([encoder.finish()]);
        left -= batch;
        wait(device)?;
    }
    if let Some(error) = pollster::block_on(validation.pop()) {
        return Err(failure(error));
    }
    Ok(Ran {
        velocity: bytemuck::pod_collect_to_vec(&read(device, queue, &velocity, field)?),
        parts: bytemuck::pod_collect_to_vec(&read(device, queue, &parts, field)?),
        sensors: if sensors > 0 { bytemuck::pod_collect_to_vec(&read(device, queue, &series, 4 * (sensors * setup.steps) as u64)?) } else { Vec::new() },
    })
}
