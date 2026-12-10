//! Lattice Boltzmann flow (D3Q19) on a graphics card: the buffers, the kernels in
//! `lattice.wgsl` and the steps. Everything here is in lattice units (cells, steps); the case
//! (`crate::case::lattice`) converts.
use super::{failure, Device};
use crate::{require, Result};
use bytemuck::{Pod, Zeroable};

/// A cell of the lattice, as `info` holds it: bits 0–2 the kind, 3–7 the fan (1-based), 8–12
/// the porous block (1-based), 13–15 the inlet, 16–17 the rotating region (1-based: of a solid
/// whose surface moves, or of a fluid cell the region's turning parts may sweep), 18–25 the
/// share bodies fill, 26–27 the region whose turning part stands here at angle 0, with bit 28
/// for a body and bit 29 for a porous block (the cell's porous bits then name the block that
/// turns, not one that stands here), bit 30 for an inlet or opening on a body's face (a cell of
/// the body, which takes what it cannot know from the air cell its face looks at: the direction
/// to it, 1 to 6 as +x, −x, +y, −y, +z, −z, is in the fan's bits).
pub const FLUID: u32 = 0;
pub const SOLID: u32 = 1;
pub const VELOCITY: u32 = 2;
pub const PRESSURE: u32 = 3;
pub const MAX_FANS: usize = 31;
pub const MAX_POROUS: usize = 31;
pub const MAX_REGIONS: usize = 3;
/// Inlet slots; the last carries the starting velocity.
pub const INLETS: usize = 8;
pub const MAX_PROBES: usize = 64;

/// Where a cell's word holds the share of it that bodies fill, in 255ths (eight bits).
pub const COVER_SHIFT: u32 = 18;
/// Where a cell's word holds the region whose turning part stands in it at angle 0.
pub const REST_SHIFT: u32 = 26;
pub const REST_BODY: u32 = 1 << 28;
pub const REST_POROUS: u32 = 1 << 29;
/// An inlet or opening that is a body's cell behind one of its faces, not an edge cell of a side.
pub const BODY_FACE: u32 = 1 << 30;

pub fn cell(kind: u32, fan: usize, porous: usize, inlet: usize, region: usize) -> u32 {
    kind | ((fan as u32 & 31) << 3) | ((porous as u32 & 31) << 8) | ((inlet as u32 & 7) << 13) | ((region as u32 & 3) << 16)
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Default, Pod, Zeroable)]
struct Params {
    nx: u32,
    ny: u32,
    nz: u32,
    n: u32,
    row: u32,
    fans: u32,
    porous: u32,
    regions: u32,
    tau: f32,
    smag: f32,
    pressure_density: f32,
    probes: u32,
    gravity: [f32; 4],
    sides: [u32; 8],
    grid: [u32; 4],
}

/// One fan, as the kernel reads it (see `Fan` in `lattice.wgsl`).
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, Pod, Zeroable, PartialEq)]
pub struct FanGpu {
    pub axis: [f32; 4],
    pub centre: [f32; 4],
    pub shape: [f32; 4],
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Default, Pod, Zeroable, PartialEq)]
pub struct RegionGpu {
    /// A point of the axis (lattice cells); w the angle its parts have turned (radians), which
    /// [`Lattice::advance`] keeps.
    pub point: [f32; 4],
    /// The unit axis; w the turn per step (radians).
    pub axis: [f32; 4],
    /// Inner and outer radius (lattice cells); z 1 when they apply; w 1 when the region's parts
    /// turn through the lattice.
    pub radii: [f32; 4],
}

/// A box of cells, `lo` to `hi` (half-open), whose axial velocity along `dir` (kind 0) or
/// density (kind 1) is summed.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, Pod, Zeroable, PartialEq)]
pub struct ProbeGpu {
    pub lo: [u32; 4],
    pub hi: [u32; 4],
    pub dir: [f32; 4],
}

/// What the lattice is: its size, each cell, and the constant parts of the physics.
pub struct Setup {
    pub size: [usize; 3],
    pub info: Vec<u32>,
    /// Relaxation time of the molecular viscosity.
    pub tau: f32,
    /// The Smagorinsky constant.
    pub smagorinsky: f32,
    /// The density pressure cells hold.
    pub pressure_density: f32,
    pub gravity: [f32; 3],
    /// Per side (-x, +x, -y, +y, -z, +z): 0 wall, 1 slip, 2 open.
    pub sides: [u32; 6],
    pub fans: Vec<FanGpu>,
    /// Per porous block: viscous and inertial resistance (lattice).
    pub porous: Vec<[f32; 2]>,
    pub regions: Vec<RegionGpu>,
    pub inlets: [[f32; 4]; INLETS],
    pub probes: Vec<ProbeGpu>,
    /// The case's grid, when each of its cells carries an acceleration of its own (buoyancy):
    /// see `Lattice::set_acceleration`.
    pub grid: Option<[usize; 3]>,
    /// With `grid`, when its cells are not even: the grid cell along x of each lattice index
    /// along x, then the same for y and for z. Empty: an even grid.
    pub grid_planes: Vec<u32>,
}

/// Bytes of graphics memory a lattice of `cells` cells takes: two copies of the populations
/// (four buffers of five directions each), the cell kinds and the moments.
pub fn bytes_for(cells: usize) -> u64 {
    cells as u64 * (2 * 20 * 4 + 4 + 16)
}

pub struct Lattice {
    device: wgpu::Device,
    queue: wgpu::Queue,
    params: Params,
    params_buffer: wgpu::Buffer,
    fans: wgpu::Buffer,
    regions: wgpu::Buffer,
    /// The regions as set up, and whether any turns its parts.
    region_values: Vec<RegionGpu>,
    turning: bool,
    /// Steps taken.
    steps: u64,
    inlets: wgpu::Buffer,
    moments: wgpu::Buffer,
    sums: wgpu::Buffer,
    probes: usize,
    /// Cells of the grid that carries accelerations (0 without one).
    grid_cells: usize,
    groups: [wgpu::BindGroup; 2],
    step: wgpu::ComputePipeline,
    measure: wgpu::ComputePipeline,
    probe: wgpu::ComputePipeline,
    dispatch: (u32, u32),
    /// Which copy holds the latest populations: 0 for A (bind group 0 reads A).
    latest: usize,
    cells: usize,
}

fn storage(device: &wgpu::Device, label: &str, size: u64, extra: wgpu::BufferUsages) -> wgpu::Buffer {
    device.create_buffer(&wgpu::BufferDescriptor {
        label: Some(label),
        size: size.max(16),
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST | extra,
        mapped_at_creation: false,
    })
}

/// A storage buffer holding `data`, never empty (WGSL arrays need one element).
fn filled<T: Pod + Default>(device: &wgpu::Device, queue: &wgpu::Queue, label: &str, data: &[T]) -> wgpu::Buffer {
    let one = [T::default()];
    let data = if data.is_empty() { &one[..] } else { data };
    let bytes: &[u8] = bytemuck::cast_slice(data);
    let buffer = storage(device, label, bytes.len() as u64, wgpu::BufferUsages::empty());
    queue.write_buffer(&buffer, 0, bytes);
    buffer
}

impl Lattice {
    pub fn new(gpu: &Device, setup: &Setup) -> Result<Self> {
        let [nx, ny, nz] = setup.size;
        let cells = nx.checked_mul(ny).and_then(|v| v.checked_mul(nz)).unwrap_or(0);
        require(cells > 0 && setup.info.len() == cells, "lattice cells and their kinds must agree")?;
        require(cells <= u32::MAX as usize / 5, "the lattice is too large for one graphics card")?;
        require(
            setup.fans.len() <= MAX_FANS
                && setup.porous.len() <= MAX_POROUS
                && setup.regions.len() <= MAX_REGIONS
                && setup.probes.len() <= MAX_PROBES,
            "too many fans, porous blocks, rotating regions or probes for the graphics card",
        )?;
        let block = 5 * cells as u64 * 4;
        let moments_bytes = 16 * cells as u64;
        let largest = block.max(moments_bytes);
        let limit = gpu.limits.max_storage_buffer_binding_size.min(gpu.limits.max_buffer_size);
        require(largest <= limit, format!("{cells} lattice cells need buffers of {largest} bytes; {} allows {limit}: use fewer cells", gpu.name))?;
        let device = gpu.device.clone();
        let queue = gpu.queue.clone();
        let memory = device.push_error_scope(wgpu::ErrorFilter::OutOfMemory);
        let copies: Vec<wgpu::Buffer> = (0..8)
            .map(|i| storage(&device, &format!("populations {}{}", if i < 4 { "A" } else { "B" }, i % 4), block, wgpu::BufferUsages::empty()))
            .collect();
        let info = filled(&device, &queue, "cells", &setup.info);
        let moments = storage(&device, "moments", moments_bytes, wgpu::BufferUsages::COPY_SRC);
        let sums = storage(&device, "sums", 16 * MAX_PROBES as u64, wgpu::BufferUsages::COPY_SRC);
        if let Some(error) = pollster::block_on(memory.pop()) {
            return Err(failure(format!("{} cannot hold {cells} lattice cells ({} MB): {error}", gpu.name, bytes_for(cells) / 1_000_000)));
        }
        let porous: Vec<[f32; 4]> = setup.porous.iter().map(|k| [k[0], k[1], 0.0, 0.0]).collect();
        let fans = filled(&device, &queue, "fans", &padded(&setup.fans, MAX_FANS));
        let porous = filled(&device, &queue, "porous", &porous);
        let regions = filled(&device, &queue, "regions", &setup.regions);
        // The inlets, then (with a grid) each grid cell's acceleration, none to start with.
        let grid_cells = match setup.grid {
            Some(g) => {
                let cells = g.iter().try_fold(1usize, |p, x| p.checked_mul(*x)).filter(|c| *c > 0 && g.iter().all(|x| *x <= 1 << 20));
                cells.ok_or_else(|| failure("the grid for accelerations must have cells, at most 1 048 576 along an axis"))?
            }
            None => 0,
        };
        let mut inlet_values = setup.inlets.to_vec();
        inlet_values.resize(INLETS + grid_cells, [0.0; 4]);
        let listed = grid_cells > 0 && !setup.grid_planes.is_empty();
        if listed {
            require(setup.grid_planes.len() == nx + ny + nz, "one grid cell per lattice index along each axis")?;
            inlet_values.extend(setup.grid_planes.iter().map(|c| [*c as f32, 0.0, 0.0, 0.0]));
        }
        let inlets = filled(&device, &queue, "inlets", &inlet_values);
        let probes = filled(&device, &queue, "probes", &setup.probes);
        // Rows of the 2-D dispatch: no dimension may pass the card's limit.
        let groups = cells.div_ceil(64) as u64;
        let most = u64::from(gpu.limits.max_compute_workgroups_per_dimension.max(1));
        let gx = groups.min(most);
        let gy = groups.div_ceil(gx);
        require(gy <= most, "the lattice is too large to dispatch")?;
        let s = setup.sides;
        let params = Params {
            nx: nx as u32,
            ny: ny as u32,
            nz: nz as u32,
            n: cells as u32,
            row: (gx * 64) as u32,
            fans: setup.fans.len() as u32,
            porous: setup.porous.len() as u32,
            regions: setup.regions.len() as u32,
            tau: setup.tau,
            smag: 18.0 * setup.smagorinsky * setup.smagorinsky,
            pressure_density: setup.pressure_density,
            probes: setup.probes.len() as u32,
            gravity: [setup.gravity[0], setup.gravity[1], setup.gravity[2], 0.0],
            sides: [s[0], s[1], s[2], s[3], s[4], s[5], 0, 0],
            grid: setup.grid.map_or([0; 4], |g| [g[0] as u32, g[1] as u32, g[2] as u32, if listed { 2 } else { 1 }]),
        };
        let params_buffer = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("lattice parameters"),
            size: std::mem::size_of::<Params>() as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        queue.write_buffer(&params_buffer, 0, bytemuck::bytes_of(&params));
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("lattice"),
            source: wgpu::ShaderSource::Wgsl(include_str!("lattice.wgsl").into()),
        });
        let entry = |binding: u32, ty: wgpu::BufferBindingType| wgpu::BindGroupLayoutEntry {
            binding,
            visibility: wgpu::ShaderStages::COMPUTE,
            ty: wgpu::BindingType::Buffer { ty, has_dynamic_offset: false, min_binding_size: None },
            count: None,
        };
        let read = wgpu::BufferBindingType::Storage { read_only: true };
        let write = wgpu::BufferBindingType::Storage { read_only: false };
        let mut entries = vec![entry(0, wgpu::BufferBindingType::Uniform), entry(1, read)];
        entries.extend((2..6).map(|b| entry(b, read)));
        entries.extend((6..10).map(|b| entry(b, write)));
        entries.extend((10..14).map(|b| entry(b, read)));
        entries.push(entry(14, write));
        entries.push(entry(15, read));
        entries.push(entry(16, write));
        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some("lattice"), entries: &entries });
        let group = |from: &[wgpu::Buffer], to: &[wgpu::Buffer]| {
            let mut bound: Vec<(u32, &wgpu::Buffer)> = vec![(0, &params_buffer), (1, &info)];
            bound.extend(from.iter().enumerate().map(|(i, b)| (2 + i as u32, b)));
            bound.extend(to.iter().enumerate().map(|(i, b)| (6 + i as u32, b)));
            bound.extend([(10, &fans), (11, &porous), (12, &regions), (13, &inlets), (14, &moments), (15, &probes), (16, &sums)]);
            let entries: Vec<wgpu::BindGroupEntry> =
                bound.into_iter().map(|(binding, buffer)| wgpu::BindGroupEntry { binding, resource: buffer.as_entire_binding() }).collect();
            device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some("lattice"), layout: &layout, entries: &entries })
        };
        let (a, b) = copies.split_at(4);
        let groups = [group(a, b), group(b, a)];
        let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("lattice"),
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
        let (step, measure, probe, start) = (pipeline("step"), pipeline("measure"), pipeline("probe"), pipeline("start"));
        let lattice = Self {
            device,
            queue,
            params,
            params_buffer,
            fans,
            regions,
            region_values: setup.regions.clone(),
            turning: setup.regions.iter().any(|r| r.radii[3] > 0.5),
            steps: 0,
            inlets,
            moments,
            sums,
            probes: setup.probes.len(),
            grid_cells,
            groups,
            step,
            measure,
            probe,
            dispatch: (gx as u32, gy as u32),
            latest: 0,
            cells,
        };
        // The starting state goes to copy A (bind group 1 writes A).
        lattice.run_pass(&start, 1);
        if let Some(error) = pollster::block_on(validation.pop()) {
            return Err(failure(error));
        }
        Ok(lattice)
    }

    pub fn cells(&self) -> usize {
        self.cells
    }

    fn run_pass(&self, pipeline: &wgpu::ComputePipeline, group: usize) {
        let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("lattice") });
        {
            let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: None, timestamp_writes: None });
            pass.set_pipeline(pipeline);
            if let Some(group) = self.groups.get(group) {
                pass.set_bind_group(0, group, &[]);
            }
            pass.dispatch_workgroups(self.dispatch.0, self.dispatch.1, 1);
        }
        self.queue.submit([encoder.finish()]);
    }

    /// New fan pushes and turns (the same fans, in the same order).
    pub fn set_fans(&self, fans: &[FanGpu]) {
        if !fans.is_empty() {
            self.queue.write_buffer(&self.fans, 0, bytemuck::cast_slice(fans));
        }
    }

    /// The acceleration (lattice units) of each cell of the setup's grid, x fastest: every
    /// lattice cell in a grid cell is pushed by it, on top of the case's own acceleration.
    pub fn set_acceleration(&self, cells: &[[f32; 4]]) -> Result<()> {
        require(self.grid_cells > 0 && cells.len() == self.grid_cells, "one acceleration per cell of the lattice's grid")?;
        self.queue.write_buffer(&self.inlets, 16 * INLETS as u64, bytemuck::cast_slice(cells));
        Ok(())
    }

    /// New inlet velocities.
    pub fn set_inlets(&self, inlets: &[[f32; 4]; INLETS]) {
        self.queue.write_buffer(&self.inlets, 0, bytemuck::cast_slice(inlets));
    }

    /// Advance `steps` steps, recorded a batch at a time so the card stays busy.
    pub fn advance(&mut self, steps: usize) -> Result<()> {
        // With turning parts each step has its own angle, so each is sent on its own.
        let most = if self.turning { 1 } else { 32 };
        let mut left = steps;
        while left > 0 {
            let batch = left.min(most);
            if self.turning {
                // The parts at their angle at the end of the step.
                let turned = (self.steps + 1) as f64;
                for region in &mut self.region_values {
                    region.point[3] = (f64::from(region.axis[3]) * turned).rem_euclid(std::f64::consts::TAU) as f32;
                }
                self.queue.write_buffer(&self.regions, 0, bytemuck::cast_slice(&self.region_values));
            }
            let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("lattice steps") });
            for _ in 0..batch {
                let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: None, timestamp_writes: None });
                pass.set_pipeline(&self.step);
                if let Some(group) = self.groups.get(self.latest) {
                    pass.set_bind_group(0, group, &[]);
                }
                pass.dispatch_workgroups(self.dispatch.0, self.dispatch.1, 1);
                drop(pass);
                self.latest = 1 - self.latest;
            }
            self.queue.submit([encoder.finish()]);
            self.steps += batch as u64;
            left -= batch;
        }
        self.device.poll(wgpu::PollType::Wait { submission_index: None, timeout: Some(std::time::Duration::from_secs(600)) }).map_err(failure)?;
        Ok(())
    }

    /// Each probe's sum and the count of fluid cells it summed.
    pub fn probe(&self) -> Result<Vec<[f32; 4]>> {
        if self.probes == 0 {
            return Ok(Vec::new());
        }
        let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("lattice probes") });
        {
            let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: None, timestamp_writes: None });
            pass.set_pipeline(&self.probe);
            if let Some(group) = self.groups.get(self.latest) {
                pass.set_bind_group(0, group, &[]);
            }
            pass.dispatch_workgroups(self.probes as u32, 1, 1);
        }
        let bytes = 16 * self.probes as u64;
        let raw = self.read(&mut encoder, &self.sums, 0, bytes)?;
        Ok(bytemuck::cast_slice::<u8, [f32; 4]>(&raw).to_vec())
    }

    /// Each cell's density and velocity (lattice), solids as density 1 at rest.
    pub fn moments(&self) -> Result<Vec<[f32; 4]>> {
        let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("lattice moments") });
        {
            let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: None, timestamp_writes: None });
            pass.set_pipeline(&self.measure);
            if let Some(group) = self.groups.get(self.latest) {
                pass.set_bind_group(0, group, &[]);
            }
            pass.dispatch_workgroups(self.dispatch.0, self.dispatch.1, 1);
        }
        self.queue.submit([encoder.finish()]);
        // Read back in pieces, so the staging buffer stays small.
        const PIECE: u64 = 64 << 20;
        let total = 16 * self.cells as u64;
        let mut out: Vec<[f32; 4]> = Vec::with_capacity(self.cells);
        let mut offset = 0;
        while offset < total {
            let size = PIECE.min(total - offset);
            let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("lattice readback") });
            let raw = self.read(&mut encoder, &self.moments, offset, size)?;
            out.extend_from_slice(bytemuck::cast_slice::<u8, [f32; 4]>(&raw));
            offset += size;
        }
        Ok(out)
    }

    /// Copy `size` bytes of `buffer` from `offset` to the host, finishing `encoder` first.
    fn read(&self, encoder: &mut wgpu::CommandEncoder, buffer: &wgpu::Buffer, offset: u64, size: u64) -> Result<Vec<u8>> {
        let staging = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("lattice staging"),
            size,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        encoder.copy_buffer_to_buffer(buffer, offset, &staging, 0, size);
        let finished = std::mem::replace(encoder, self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: None })).finish();
        self.queue.submit([finished]);
        let (send, receive) = std::sync::mpsc::channel();
        staging.slice(..).map_async(wgpu::MapMode::Read, move |result| {
            let _ = send.send(result);
        });
        self.device.poll(wgpu::PollType::Wait { submission_index: None, timeout: Some(std::time::Duration::from_secs(600)) }).map_err(failure)?;
        receive.recv().map_err(failure)?.map_err(failure)?;
        let data = staging.slice(..).get_mapped_range().map_err(failure)?.to_vec();
        staging.unmap();
        Ok(data)
    }

    /// The starting velocity everywhere (lattice), as the next [`Self::advance`] begins from.
    pub fn parameters_changed(&self) {
        self.queue.write_buffer(&self.params_buffer, 0, bytemuck::bytes_of(&self.params));
    }
}

/// `items` padded with defaults to at least one entry, at most `most` taken.
fn padded<T: Copy + Default>(items: &[T], most: usize) -> Vec<T> {
    let mut out: Vec<T> = items.iter().take(most).copied().collect();
    if out.is_empty() {
        out.push(T::default());
    }
    out
}
