//! Lattice Boltzmann flow (D3Q19) on a graphics card: the buffers, the kernels in
//! `lattice.wgsl` and the steps. Everything here is in lattice units (cells, steps); the case
//! (`crate::case::lattice`) converts.
use super::{failure, Device};
use crate::{require, Result};
use bytemuck::{Pod, Zeroable};
use std::ops::Range;
use std::sync::mpsc::{Receiver, Sender};

/// The directions with a part along +z, which a slab's lowest layer takes from the layer below.
const UP: [u32; 5] = [5, 9, 11, 16, 18];
/// Those with a part along -z, which its highest layer takes from the layer above.
const DOWN: [u32; 5] = [6, 10, 12, 15, 17];
const DIRECTIONS: u32 = 19;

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
    slab: [u32; 4],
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

/// What a dispatch runs over: each has its own parameters.
#[derive(Clone, Copy)]
enum Cells {
    /// Every layer the card holds, its neighbours' edge layers too.
    Held = 0,
    /// The layers the card computes.
    Own = 1,
    /// Its lowest layer, its highest one, and those between, when it has neighbours.
    Low = 2,
    High = 3,
    Inner = 4,
}

/// A neighbouring slab's end of the exchange of edge layers.
pub(super) struct Link {
    pub to: Sender<Vec<u8>>,
    pub from: Receiver<Vec<u8>>,
}

/// A lattice, or the slab of it one card computes: layers `own` along z, and a copy of the
/// layer beyond each end that another slab computes.
pub struct Lattice {
    device: wgpu::Device,
    queue: wgpu::Queue,
    params: Params,
    /// One per [`Cells`], with its dispatch.
    params_buffers: Vec<wgpu::Buffer>,
    dispatches: [(u32, u32); 5],
    most_groups: u32,
    own: Range<usize>,
    /// Layers the buffers have room for.
    room: usize,
    /// While layers move between slabs: the layers this one will compute.
    next: Option<Range<usize>>,
    copies: Vec<wgpu::Buffer>,
    probe_boxes: wgpu::Buffer,
    probe_values: Vec<ProbeGpu>,
    /// Layers with an inlet or opening on a body's face, which reads all of a cell beside it.
    face_layers: Vec<bool>,
    /// The lower and the higher edge layer on their way to the neighbours.
    staging: Option<[wgpu::Buffer; 2]>,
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
    /// Per [`Cells`], the group reading copy A and the one reading B.
    groups: Vec<[wgpu::BindGroup; 2]>,
    step: wgpu::ComputePipeline,
    measure: wgpu::ComputePipeline,
    probe: wgpu::ComputePipeline,
    /// Which copy holds the latest populations: 0 for A (bind group 0 reads A).
    latest: usize,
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
        Self::slab(gpu, setup, 0..setup.size[2], setup.size[2])
    }

    /// The slab of layers `own` along z, in buffers with room for `room` layers.
    pub(super) fn slab(gpu: &Device, setup: &Setup, own: Range<usize>, room: usize) -> Result<Self> {
        let [nx, ny, nz] = setup.size;
        let all = nx.checked_mul(ny).and_then(|v| v.checked_mul(nz)).unwrap_or(0);
        require(all > 0 && setup.info.len() == all, "lattice cells and their kinds must agree")?;
        require(all <= u32::MAX as usize, "the lattice has too many cells to number")?;
        require(own.start < own.end && own.end <= nz && room >= held(&own, nz).len(), "a slab of the lattice needs layers, and room for them")?;
        let cells = nx * ny * room;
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
        let largest = block.max(moments_bytes).max(4 * all as u64);
        let limit = gpu.limits.max_storage_buffer_binding_size.min(gpu.limits.max_buffer_size);
        require(largest <= limit, format!("{cells} lattice cells need buffers of {largest} bytes; {} allows {limit}: use fewer cells", gpu.name))?;
        let device = gpu.device.clone();
        let queue = gpu.queue.clone();
        let memory = device.push_error_scope(wgpu::ErrorFilter::OutOfMemory);
        let copies: Vec<wgpu::Buffer> = (0..8)
            .map(|i| storage(&device, &format!("populations {}{}", if i < 4 { "A" } else { "B" }, i % 4), block, wgpu::BufferUsages::COPY_SRC))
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
        let most = gpu.limits.max_compute_workgroups_per_dimension.max(1);
        require(cells.div_ceil(64) as u64 <= u64::from(most) * u64::from(most), "the lattice is too large to dispatch")?;
        let s = setup.sides;
        let params = Params {
            nx: nx as u32,
            ny: ny as u32,
            nz: nz as u32,
            n: cells as u32,
            row: 0,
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
            slab: [0; 4],
        };
        let params_buffers: Vec<wgpu::Buffer> = (0..5)
            .map(|_| {
                device.create_buffer(&wgpu::BufferDescriptor {
                    label: Some("lattice parameters"),
                    size: std::mem::size_of::<Params>() as u64,
                    usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
                    mapped_at_creation: false,
                })
            })
            .collect();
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
        let group = |params: &wgpu::Buffer, from: &[wgpu::Buffer], to: &[wgpu::Buffer]| {
            let mut bound: Vec<(u32, &wgpu::Buffer)> = vec![(0, params), (1, &info)];
            bound.extend(from.iter().enumerate().map(|(i, b)| (2 + i as u32, b)));
            bound.extend(to.iter().enumerate().map(|(i, b)| (6 + i as u32, b)));
            bound.extend([(10, &fans), (11, &porous), (12, &regions), (13, &inlets), (14, &moments), (15, &probes), (16, &sums)]);
            let entries: Vec<wgpu::BindGroupEntry> =
                bound.into_iter().map(|(binding, buffer)| wgpu::BindGroupEntry { binding, resource: buffer.as_entire_binding() }).collect();
            device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some("lattice"), layout: &layout, entries: &entries })
        };
        let (a, b) = copies.split_at(4);
        let groups = params_buffers.iter().map(|p| [group(p, a, b), group(p, b, a)]).collect();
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
        let face_layers = setup.info.chunks(nx * ny).map(|layer| layer.iter().any(|c| c & BODY_FACE != 0)).collect();
        let mut lattice = Self {
            device,
            queue,
            params,
            params_buffers,
            dispatches: [(0, 0); 5],
            most_groups: most,
            own: 0..0,
            room,
            next: None,
            copies,
            probe_boxes: probes,
            probe_values: setup.probes.clone(),
            face_layers,
            staging: None,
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
            latest: 0,
        };
        lattice.place(own);
        // The starting state goes to copy A (bind group 1 writes A).
        lattice.run_pass(&start, Cells::Held, 1);
        if let Some(error) = pollster::block_on(validation.pop()) {
            return Err(failure(error));
        }
        Ok(lattice)
    }

    /// The cells this card computes.
    pub fn cells(&self) -> usize {
        self.own.len() * self.layer()
    }

    pub(super) fn own(&self) -> Range<usize> {
        self.own.clone()
    }

    pub(super) fn room(&self) -> usize {
        self.room
    }

    /// Cells of a layer.
    fn layer(&self) -> usize {
        self.params.nx as usize * self.params.ny as usize
    }

    fn layers(&self) -> usize {
        self.params.nz as usize
    }

    /// Compute layers `own` from here on: the dispatches and the probes' parts in them.
    fn place(&mut self, own: Range<usize>) {
        let layer = self.layer();
        let held = held(&own, self.layers());
        let below = usize::from(own.start > held.start);
        let above = usize::from(own.end < held.end);
        let ranges = [held.clone(), own.clone(), own.start..own.start + below, own.end - above..own.end, own.start + below..own.end - above];
        for ((range, buffer), dispatch) in ranges.into_iter().zip(&self.params_buffers).zip(&mut self.dispatches) {
            let count = range.len() * layer;
            let groups = count.div_ceil(64) as u32;
            let along = groups.clamp(1, self.most_groups);
            // Rows of the 2-D dispatch: no dimension may pass the card's limit.
            *dispatch = (along, groups.div_ceil(along));
            let slab = [(held.start * layer) as u32, (range.start * layer) as u32, count as u32, 0];
            let params = Params { n: (self.room * layer) as u32, row: along * 64, slab, ..self.params };
            self.queue.write_buffer(buffer, 0, bytemuck::bytes_of(&params));
        }
        let clip = |z: u32| (z as usize).clamp(own.start, own.end) as u32;
        let boxes: Vec<ProbeGpu> = self
            .probe_values
            .iter()
            .map(|b| ProbeGpu { lo: [b.lo[0], b.lo[1], clip(b.lo[2]), b.lo[3]], hi: [b.hi[0], b.hi[1], clip(b.hi[2]), b.hi[3]], dir: b.dir })
            .collect();
        if !boxes.is_empty() {
            self.queue.write_buffer(&self.probe_boxes, 0, bytemuck::cast_slice(&boxes));
        }
        self.own = own;
    }

    /// Record `pipeline` over `cells`, reading the copy `from`.
    fn record(&self, encoder: &mut wgpu::CommandEncoder, pipeline: &wgpu::ComputePipeline, cells: Cells, from: usize) {
        let (along, rows) = self.dispatches.get(cells as usize).copied().unwrap_or((0, 0));
        if rows == 0 {
            return;
        }
        let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: None, timestamp_writes: None });
        pass.set_pipeline(pipeline);
        if let Some(group) = self.groups.get(cells as usize).and_then(|g| g.get(from)) {
            pass.set_bind_group(0, group, &[]);
        }
        pass.dispatch_workgroups(along, rows, 1);
    }

    fn run_pass(&self, pipeline: &wgpu::ComputePipeline, cells: Cells, from: usize) {
        let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("lattice") });
        self.record(&mut encoder, pipeline, cells, from);
        self.queue.submit([encoder.finish()]);
    }

    /// Where direction `q` of layer `z` lies in copy `copy`, the first layer held being `first`.
    fn place_of(&self, copy: usize, q: u32, z: usize, first: usize) -> Option<(&wgpu::Buffer, u64)> {
        let buffer = self.copies.get(4 * copy + (q / 5) as usize)?;
        let layers = (q % 5) as usize * self.room + z.checked_sub(first)?;
        Some((buffer, 4 * (layers * self.layer()) as u64))
    }

    /// The directions that cross from layer `z - 1` to layer `z` (`up`) or back.
    fn crossing(&self, z: usize, up: bool) -> Vec<u32> {
        let face = |z: usize| self.face_layers.get(z).copied().unwrap_or(false);
        if face(z) || face(z.saturating_sub(1)) {
            return (0..DIRECTIONS).collect();
        }
        if up { UP.to_vec() } else { DOWN.to_vec() }
    }

    fn wait_for(&self, submission: Option<wgpu::SubmissionIndex>) -> Result<()> {
        let wait = wgpu::PollType::Wait { submission_index: submission, timeout: Some(std::time::Duration::from_secs(600)) };
        self.device.poll(wait).map_err(failure)?;
        Ok(())
    }

    /// Wait until the card has done all it was sent.
    pub(super) fn settle(&self) -> Result<()> {
        self.wait_for(None)
    }

    /// The parts that turn, at their angle at the end of the next step.
    fn turn(&mut self) {
        if !self.turning {
            return;
        }
        let turned = (self.steps + 1) as f64;
        for region in &mut self.region_values {
            region.point[3] = (f64::from(region.axis[3]) * turned).rem_euclid(std::f64::consts::TAU) as f32;
        }
        self.queue.write_buffer(&self.regions, 0, bytemuck::cast_slice(&self.region_values));
    }

    /// One step of a slab beside others. The edge layers go first, so they travel while the card
    /// works on the rest, and the next step is sent before it is done with them: the card never
    /// waits for the exchange. A `timed` step starts and ends with the card idle, and tells the
    /// seconds the card worked, without waiting for neighbours.
    pub(super) fn step_beside(&mut self, below: Option<&Link>, above: Option<&Link>, timed: bool) -> Result<Option<f64>> {
        if timed {
            self.wait_for(None)?;
        }
        let begun = std::time::Instant::now();
        self.turn();
        let bytes = 4 * self.layer() as u64;
        let staging = self.staging.take().unwrap_or_else(|| {
            [(); 2].map(|()| {
                self.device.create_buffer(&wgpu::BufferDescriptor {
                    label: Some("lattice edge"),
                    size: u64::from(DIRECTIONS) * bytes,
                    usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
                    mapped_at_creation: false,
                })
            })
        });
        let (from, to) = (self.latest, 1 - self.latest);
        let first = held(&self.own, self.layers()).start;
        // What leaves: from the lowest layer downward, from the highest upward.
        let leaving = [
            below.map(|link| (link, self.own.start, self.crossing(self.own.start, false))),
            above.map(|link| (link, self.own.end - 1, self.crossing(self.own.end, true))),
        ];
        let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("lattice edges") });
        self.record(&mut encoder, &self.step, Cells::Low, from);
        self.record(&mut encoder, &self.step, Cells::High, from);
        for (edge, held_in) in leaving.iter().zip(&staging) {
            let Some((_, z, directions)) = edge else { continue };
            for (q, at) in directions.iter().zip((0u64..).step_by(bytes as usize)) {
                if let Some((buffer, offset)) = self.place_of(to, *q, *z, first) {
                    encoder.copy_buffer_to_buffer(buffer, offset, held_in, at, bytes);
                }
            }
        }
        let edges = self.queue.submit([encoder.finish()]);
        let mut mapped = Vec::new();
        for (edge, held_in) in leaving.iter().zip(&staging) {
            let Some((link, _, directions)) = edge else { continue };
            let slice = held_in.slice(..directions.len() as u64 * bytes);
            let (send, receive) = std::sync::mpsc::channel();
            slice.map_async(wgpu::MapMode::Read, move |result| {
                let _ = send.send(result);
            });
            mapped.push((link, slice, receive, held_in));
        }
        let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("lattice inner") });
        self.record(&mut encoder, &self.step, Cells::Inner, from);
        let inner = self.queue.submit([encoder.finish()]);
        self.wait_for(Some(edges))?;
        for (link, slice, receive, held_in) in mapped {
            receive.recv().map_err(failure)?.map_err(failure)?;
            let data = slice.get_mapped_range().map_err(failure)?.to_vec();
            held_in.unmap();
            link.to.send(data).map_err(|_| neighbour_lost())?;
        }
        let worked = if timed {
            self.wait_for(Some(inner))?;
            Some(begun.elapsed().as_secs_f64())
        } else {
            None
        };
        let coming = [
            below.map(|link| (link, self.own.start.wrapping_sub(1), self.crossing(self.own.start, true))),
            above.map(|link| (link, self.own.end, self.crossing(self.own.end, false))),
        ];
        for (link, z, directions) in coming.into_iter().flatten() {
            let data = link.from.recv().map_err(|_| neighbour_lost())?;
            require(data.len() as u64 == directions.len() as u64 * bytes, "two slabs of the lattice disagree on their edge")?;
            for (q, layer) in directions.iter().zip(data.chunks(bytes as usize)) {
                if let Some((buffer, offset)) = self.place_of(to, *q, z, first) {
                    self.queue.write_buffer(buffer, offset, layer);
                }
            }
        }
        drop(leaving);
        self.staging = Some(staging);
        self.latest = to;
        self.steps += 1;
        Ok(worked)
    }

    /// Begin to compute layers `own` instead: the layers kept go to the spare copy at their new
    /// place. Returns the layers to bring from other slabs ([`Self::take`]); the copy the others
    /// read from stays as it is until [`Self::moved`].
    pub(super) fn begin_move(&mut self, own: Range<usize>) -> Result<Vec<usize>> {
        let new = held(&own, self.layers());
        require(!own.is_empty() && new.len() <= self.room, "a slab of the lattice has no room for its new layers")?;
        let old = held(&self.own, self.layers());
        let kept = self.own.start.max(new.start)..self.own.end.min(new.end);
        if !kept.is_empty() {
            let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("lattice move") });
            let size = 4 * (kept.len() * self.layer()) as u64;
            for q in 0..DIRECTIONS {
                let places = (self.place_of(self.latest, q, kept.start, old.start), self.place_of(1 - self.latest, q, kept.start, new.start));
                if let (Some((source, from)), Some((target, to))) = places {
                    encoder.copy_buffer_to_buffer(source, from, target, to, size);
                }
            }
            self.queue.submit([encoder.finish()]);
        }
        self.next = Some(own);
        Ok(new.filter(|z| !kept.contains(z)).collect())
    }

    /// All of layer `z`, which this slab computes, as the last step left it.
    pub(super) fn give(&self, z: usize) -> Result<Vec<u8>> {
        let bytes = 4 * self.layer() as u64;
        let size = u64::from(DIRECTIONS) * bytes;
        let gathered = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("lattice layer"),
            size,
            usage: wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let first = held(&self.own, self.layers()).start;
        let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("lattice layer") });
        for q in 0..DIRECTIONS {
            if let Some((buffer, offset)) = self.place_of(self.latest, q, z, first) {
                encoder.copy_buffer_to_buffer(buffer, offset, &gathered, u64::from(q) * bytes, bytes);
            }
        }
        self.read(&mut encoder, &gathered, 0, size)
    }

    /// Layer `z` of the slab to be, from another slab's [`Self::give`].
    pub(super) fn take(&self, z: usize, data: &[u8]) {
        let Some(own) = &self.next else { return };
        let first = held(own, self.layers()).start;
        for (q, layer) in (0..DIRECTIONS).zip(data.chunks(4 * self.layer())) {
            if let Some((buffer, offset)) = self.place_of(1 - self.latest, q, z, first) {
                self.queue.write_buffer(buffer, offset, layer);
            }
        }
        // Sent on at once, so the copies on their way do not pile up.
        self.queue.submit([]);
    }

    /// The layers are in place: go on from them.
    pub(super) fn moved(&mut self) {
        if let Some(own) = self.next.take() {
            self.place(own);
            self.latest = 1 - self.latest;
        }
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
            self.turn();
            let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("lattice steps") });
            for _ in 0..batch {
                self.record(&mut encoder, &self.step, Cells::Own, self.latest);
                self.latest = 1 - self.latest;
            }
            self.queue.submit([encoder.finish()]);
            self.steps += batch as u64;
            left -= batch;
        }
        self.wait_for(None)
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
            if let Some(group) = self.groups.get(Cells::Own as usize).and_then(|g| g.get(self.latest)) {
                pass.set_bind_group(0, group, &[]);
            }
            pass.dispatch_workgroups(self.probes as u32, 1, 1);
        }
        let bytes = 16 * self.probes as u64;
        let raw = self.read(&mut encoder, &self.sums, 0, bytes)?;
        Ok(bytemuck::cast_slice::<u8, [f32; 4]>(&raw).to_vec())
    }

    /// The density and velocity (lattice) of each cell this card computes, solids as density 1
    /// at rest.
    pub fn moments(&self) -> Result<Vec<[f32; 4]>> {
        self.run_pass(&self.measure, Cells::Own, self.latest);
        // Read back in pieces, so the staging buffer stays small.
        const PIECE: u64 = 64 << 20;
        let mut offset = 16 * ((self.own.start - held(&self.own, self.layers()).start) * self.layer()) as u64;
        let end = offset + 16 * self.cells() as u64;
        let mut out: Vec<[f32; 4]> = Vec::with_capacity(self.cells());
        while offset < end {
            let size = PIECE.min(end - offset);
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
}

/// The layers a slab computing `own` holds: those, and one beyond each end inside the lattice.
pub(super) fn held(own: &Range<usize>, layers: usize) -> Range<usize> {
    own.start.saturating_sub(1)..(own.end + 1).min(layers)
}

pub(super) fn neighbour_lost() -> crate::SolverError {
    failure(NEIGHBOUR_LOST)
}

/// What a slab says when another stopped: the other's own error tells why.
pub(super) const NEIGHBOUR_LOST: &str = "another card of the run stopped";

/// `items` padded with defaults to at least one entry, at most `most` taken.
fn padded<T: Copy + Default>(items: &[T], most: usize) -> Vec<T> {
    let mut out: Vec<T> = items.iter().take(most).copied().collect();
    if out.is_empty() {
        out.push(T::default());
    }
    out
}
