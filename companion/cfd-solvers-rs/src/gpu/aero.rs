//! Lattice Boltzmann flow and sound around a turning rotor (`aero.wgsl`): the shader's written-out
//! loops, the buffers, and batches of steps. Everything here is in lattice units (cells, steps);
//! the case (`crate::case::fan_noise`) converts.
use super::{failure, Device};
use crate::{require, Result};
use bytemuck::{Pod, Zeroable};
use std::fmt::Write as _;

pub const SOLID: u32 = 1;
pub const EDGE: u32 = 2;
/// Beside a solid cell, and in the box the rotor may sweep.
pub const NEAR: u32 = 1 << 2;
pub const ROTOR: u32 = 1 << 3;
pub const RESISTANCE_SHIFT: u32 = 4;
pub const MAX_RESISTANCES: usize = 15;
pub const SPONGE_SHIFT: u32 = 8;
pub const INWARD_SHIFT: u32 = 16;
/// The most cells one probe sums: a workgroup.
pub const PROBE_CELLS: u32 = 256;
/// Steps recorded for the card at once, each with its own block of `Now`.
const BATCH: usize = 128;
const NOW_STRIDE: u64 = 256;

const C: [[i32; 3]; 19] = [
    [0, 0, 0],
    [1, 0, 0],
    [-1, 0, 0],
    [0, 1, 0],
    [0, -1, 0],
    [0, 0, 1],
    [0, 0, -1],
    [1, 1, 0],
    [-1, -1, 0],
    [1, 0, 1],
    [-1, 0, -1],
    [0, 1, 1],
    [0, -1, -1],
    [1, -1, 0],
    [-1, 1, 0],
    [1, 0, -1],
    [-1, 0, 1],
    [0, 1, -1],
    [0, -1, 1],
];

fn weight(q: usize) -> f64 {
    match C[q].iter().filter(|c| **c != 0).count() {
        0 => 1.0 / 3.0,
        1 => 1.0 / 18.0,
        _ => 1.0 / 36.0,
    }
}

fn opposite(q: usize) -> usize {
    match q {
        0 => 0,
        q if q % 2 == 1 => q + 1,
        q => q - 1,
    }
}

/// `src1[2u * p.n + n]`: where direction `q` of the cell `at` lies.
fn slot(copy: &str, q: usize, at: &str) -> String {
    match q % 5 {
        0 => format!("{copy}{}[{at}]", q / 5),
        k => format!("{copy}{}[{k}u * p.n + {at}]", q / 5),
    }
}

/// The sum of the parts of `v` along the direction, as `v.x - v.y`; empty for none.
fn along(q: usize, v: [&str; 3]) -> String {
    let mut out = String::new();
    for (c, name) in C[q].iter().zip(v) {
        match c {
            1 if out.is_empty() => out.push_str(name),
            1 => _ = write!(out, " + {name}"),
            -1 => _ = write!(out, " - {name}"),
            _ => {}
        }
    }
    out
}

fn equilibrium(q: usize, r: &str, rho: &str, u: &str, uu: &str) -> String {
    let w = weight(q);
    let c = along(q, [&format!("{u}.x"), &format!("{u}.y"), &format!("{u}.z")]);
    if c.is_empty() {
        return format!("{w:?} * ({r} - {rho} * {uu})");
    }
    format!("{w:?} * ({r} + {rho} * (3.0 * ({c}) + 4.5 * ({c}) * ({c}) - {uu}))")
}

/// The kernel with its loops over the directions written out.
pub fn shader() -> String {
    let mut out = String::new();
    for line in include_str!("aero.wgsl").lines() {
        let Some(name) = line.trim().strip_prefix("//@") else {
            out.push_str(line);
            out.push('\n');
            continue;
        };
        let mut add = |text: String| {
            out.push_str(&text);
            out.push('\n');
        };
        match name {
            "gather" => {
                add(format!("let f0 = {};", slot("src", 0, "n")));
                for q in 1..19 {
                    let step = along(opposite(q), ["sx", "sy", "sz"]);
                    // Wraps in whole numbers: the cell is never at the lattice's edge.
                    let from = if step.starts_with(' ') { format!("n{step}") } else { format!("n + {step}") };
                    add(format!("let s{q} = {from};"));
                    add(format!("var f{q} = {};", slot("src", q, &format!("s{q}"))));
                }
                add("if (near) {".into());
                for q in 1..19 {
                    add(format!("if ((cells[s{q}] & 3u) == SOLID) {{ f{q} = {}; }}", slot("src", opposite(q), "n")));
                }
                add("}".into());
            }
            "held" => {
                for q in 0..19 {
                    add(format!("let f{q} = {};", slot("src", q, "n")));
                }
                add(moments("f", "r", "m"));
            }
            "moments" => add(moments("f", "r", "m")),
            "own" => {
                for q in 0..19 {
                    add(format!("let b{q} = {};", slot("src", q, "i")));
                }
                add(moments("b", "own_r", "own_m"));
                add("let own = Air(own_r, own_m);".into());
            }
            "edge" => {
                for q in 0..19 {
                    add(format!("{} = k * (b{q} + c * o{q}) - {:?} * loss;", slot("dst", q, "i"), weight(q)));
                }
            }
            "equilibrium" => {
                for q in 0..19 {
                    add(format!("let e{q} = {};", equilibrium(q, "r", "rho", "u", "uu")));
                }
            }
            "begin" => {
                for q in 0..19 {
                    add(format!("{} = e{q};", slot("dst", q, "n")));
                }
            }
            "stress" => {
                for q in 1..19 {
                    add(format!("let d{q} = f{q} - e{q};"));
                }
                for (name, a, b) in [("pxx", 0, 0), ("pyy", 1, 1), ("pzz", 2, 2), ("pxy", 0, 1), ("pxz", 0, 2), ("pyz", 1, 2)] {
                    let mut sum = String::new();
                    for q in 1..19 {
                        match C[q][a] * C[q][b] {
                            1 => _ = write!(sum, " + d{q}"),
                            -1 => _ = write!(sum, " - d{q}"),
                            _ => {}
                        }
                    }
                    let sum = sum.trim_start_matches(" + ");
                    add(format!("var {name} = {sum};"));
                }
            }
            "collided" => {
                for q in 0..19 {
                    let w = weight(q);
                    let mut form = String::from("-trace");
                    for (a, name) in ["pxx", "pyy", "pzz"].iter().enumerate() {
                        if C[q][a] != 0 {
                            _ = write!(form, " + {name}");
                        }
                    }
                    for (a, b, name) in [(0, 1, "pxy"), (0, 2, "pxz"), (1, 2, "pyz")] {
                        match C[q][a] * C[q][b] {
                            1 => _ = write!(form, " + 2.0 * {name}"),
                            -1 => _ = write!(form, " - 2.0 * {name}"),
                            _ => {}
                        }
                    }
                    let cu = along(q, ["u.x", "u.y", "u.z"]);
                    let cf = along(q, ["force.x", "force.y", "force.z"]);
                    let source = if cu.is_empty() {
                        format!("{w:?} * (-3.0 * dot(u, force))")
                    } else {
                        format!("{w:?} * (3.0 * (({cf}) - dot(u, force)) + 9.0 * ({cu}) * ({cf}))")
                    };
                    add(format!("let o{q} = e{q} + rest_of * {:?} * ({form}) + keep * {source};", 4.5 * w));
                }
            }
            "collide" => {
                add("if (share > 0.0) {".into());
                for q in 0..19 {
                    add(format!("{} = mix(o{q}, {}, share);", slot("dst", q, "n"), equilibrium(q, "r", "rho", "part", "vv")));
                }
                add("} else {".into());
                for q in 0..19 {
                    add(format!("{} = o{q};", slot("dst", q, "n")));
                }
                add("}".into());
            }
            other => unreachable!("aero.wgsl asks for {other}"),
        }
    }
    out
}

/// The sums over the populations `f0`…`f18`: density less one, and momentum.
fn moments(f: &str, density: &str, momentum: &str) -> String {
    let sum: Vec<String> = (0..19).map(|q| format!("{f}{q}")).collect();
    let part = |a: usize| {
        let mut s = String::new();
        for (q, c) in C.iter().enumerate() {
            match c[a] {
                1 => _ = write!(s, " + {f}{q}"),
                -1 => _ = write!(s, " - {f}{q}"),
                _ => {}
            }
        }
        s.trim_start_matches(" + ").to_owned()
    };
    format!("let {density} = {};\nlet {momentum} = vec3<f32>({}, {}, {});", sum.join(" + "), part(0), part(1), part(2))
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Default, Pod, Zeroable)]
struct Params {
    nx: u32,
    ny: u32,
    nz: u32,
    n: u32,
    row: u32,
    count: u32,
    tau: f32,
    smag: f32,
    axis_x: f32,
    axis_y: f32,
    omega: f32,
    grip: f32,
    rest_lo: [u32; 4],
    rest_size: [u32; 4],
    probes: u32,
    torque_scale: f32,
    sponge: f32,
    rotor_row: u32,
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Default, Pod, Zeroable)]
struct Now {
    cosine: f32,
    sine: f32,
    slot: u32,
    speed: f32,
}

/// A box of at most [`PROBE_CELLS`] cells, whose density less one and velocity along `axis` are
/// summed at each sample.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, Pod, Zeroable, PartialEq)]
pub struct ProbeBox {
    pub lo: [u32; 3],
    pub axis: u32,
    pub size: [u32; 3],
    pub spare: u32,
}

/// The rotor: how deep each cell of its box lies in it at angle 0 (x fastest): 0 two cells or more
/// outside, 128 on the surface, 255 two cells inside.
#[derive(Clone, Debug, Default)]
pub struct Rotor {
    pub lo: [u32; 3],
    pub size: [u32; 3],
    pub share: Vec<u8>,
    /// The axis, which is along z (lattice cells).
    pub axis: [f64; 2],
    /// The turn per step (radians, signed), and the steps in which it is reached.
    pub omega: f64,
    pub ramp: u64,
    /// The pull per step of a cell it half fills; 0 takes the bare share each step.
    pub grip: f64,
}

pub struct Setup {
    pub size: [usize; 3],
    pub cells: Vec<u32>,
    pub tau: f32,
    pub smagorinsky: f32,
    /// The relaxation time added where the sponge is full.
    pub sponge: f32,
    pub rotor: Rotor,
    /// Inertial resistances (per cell), by their number in the cells' words.
    pub resistances: Vec<f32>,
    pub probes: Vec<ProbeBox>,
    /// The start (velocity, density less one); empty for air at rest.
    pub start: Vec<[f32; 4]>,
}

/// What was recorded at one step.
#[derive(Clone, Debug, Default)]
pub struct Sample {
    /// Per probe: the sums of density less one and of velocity.
    pub probes: Vec<[f32; 2]>,
    /// The turning moment the rotor gives the air (lattice).
    pub torque: f64,
    pub push_x: f64,
}

pub struct Aero {
    device: wgpu::Device,
    queue: wgpu::Queue,
    params: Params,
    now: wgpu::Buffer,
    copies: Vec<wgpu::Buffer>,
    sums: wgpu::Buffer,
    squares: wgpu::Buffer,
    record: wgpu::Buffer,
    turned: wgpu::Buffer,
    staging: wgpu::Buffer,
    groups: [wgpu::BindGroup; 2],
    step: wgpu::ComputePipeline,
    average: wgpu::ComputePipeline,
    probe: wgpu::ComputePipeline,
    torque: wgpu::ComputePipeline,
    dispatch: (u32, u32),
    rotor_dispatch: (u32, u32),
    omega: f64,
    ramp: u64,
    angle: f64,
    steps: u64,
    latest: usize,
    averaged: u64,
    slots: usize,
}

/// Bytes of graphics memory for `cells` cells.
pub fn bytes_for(cells: usize) -> u64 {
    cells as u64 * (2 * 20 * 4 + 4 + 32)
}

fn spread(groups: u32, most: u32) -> (u32, u32) {
    let along = groups.clamp(1, most);
    (along, groups.div_ceil(along))
}

impl Aero {
    pub fn new(gpu: &Device, setup: &Setup) -> Result<Self> {
        let [nx, ny, nz] = setup.size;
        let count = nx.checked_mul(ny).and_then(|v| v.checked_mul(nz)).unwrap_or(0);
        require(nx > 4 && ny > 4 && nz > 4 && setup.cells.len() == count, "lattice cells and their kinds must agree")?;
        require(count <= u32::MAX as usize / 5, "the lattice is too large for one graphics card")?;
        require(setup.start.is_empty() || setup.start.len() == count, "the start needs a value for every cell")?;
        require(setup.resistances.len() <= MAX_RESISTANCES, "too many resistances")?;
        let rotor = &setup.rotor;
        let swept: usize = rotor.size.iter().map(|n| *n as usize).product();
        require(rotor.share.len() == swept, "the rotor's box and its shares must agree")?;
        require(rotor.lo.iter().zip(&rotor.size).zip(setup.size).all(|((lo, n), most)| (lo + n) as usize <= most), "the rotor's box leaves the lattice")?;
        for b in &setup.probes {
            require(
                b.axis < 3 && b.size.iter().product::<u32>() <= PROBE_CELLS && b.lo.iter().zip(&b.size).zip(setup.size).all(|((lo, n), most)| *n > 0 && (lo + n) as usize <= most),
                "a probe leaves the lattice or is too large",
            )?;
        }
        let limits = &gpu.limits;
        let block = 5 * count as u64 * 4;
        let limit = limits.max_storage_buffer_binding_size.min(limits.max_buffer_size);
        require(block.max(16 * count as u64) <= limit, format!("{count} lattice cells need buffers of {block} bytes; {} allows {limit}: use fewer cells", gpu.name))?;
        let (device, queue) = (gpu.device.clone(), gpu.queue.clone());
        let storage = |label: &str, size: u64| {
            device.create_buffer(&wgpu::BufferDescriptor {
                label: Some(label),
                size: size.max(16).next_multiple_of(16),
                usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::COPY_SRC,
                mapped_at_creation: false,
            })
        };
        let uniform = |label: &str, size: u64| {
            device.create_buffer(&wgpu::BufferDescriptor {
                label: Some(label),
                size,
                usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            })
        };
        // As many samples per batch as fit 32 MB, at most one per step.
        let probes = setup.probes.len().max(1);
        let slots = ((32usize << 20) / (8 * probes)).clamp(1, BATCH);
        let memory = device.push_error_scope(wgpu::ErrorFilter::OutOfMemory);
        let copies: Vec<wgpu::Buffer> = (0..8).map(|i| storage(&format!("populations {i}"), block)).collect();
        let cells = storage("cells", 4 * count as u64);
        let sums = storage("sums", 16 * count as u64);
        let squares = storage("squares", 16 * count as u64);
        let rest = storage("rotor at rest", swept as u64);
        let boxes = storage("probes", 32 * probes as u64);
        let record = storage("record", (8 * probes * slots) as u64);
        let turned = storage("torque", 8 * slots as u64);
        let resistance = storage("resistance", 16 * MAX_RESISTANCES as u64);
        let staging = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("samples"),
            size: (8 * (probes + 1) * slots) as u64,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        if let Some(error) = pollster::block_on(memory.pop()) {
            return Err(failure(format!("{} cannot hold {count} lattice cells ({} MB): {error}", gpu.name, bytes_for(count) / 1_000_000)));
        }
        let write = |buffer: &wgpu::Buffer, bytes: &[u8]| {
            // In pieces, so the staging copies do not pile up.
            for (i, piece) in bytes.chunks(64 << 20).enumerate() {
                queue.write_buffer(buffer, (i * (64 << 20)) as u64, piece);
                queue.submit([]);
            }
        };
        write(&cells, bytemuck::cast_slice(&setup.cells));
        let mut share = rotor.share.clone();
        share.resize(share.len().next_multiple_of(16).max(16), 0);
        write(&rest, &share);
        if !setup.probes.is_empty() {
            write(&boxes, bytemuck::cast_slice(&setup.probes));
        }
        let mut k = [[0f32; 4]; MAX_RESISTANCES];
        for (slot, value) in k.iter_mut().zip(&setup.resistances) {
            slot[0] = *value;
        }
        write(&resistance, bytemuck::cast_slice(&k));
        if !setup.start.is_empty() {
            write(&sums, bytemuck::cast_slice(&setup.start));
        }
        let most = limits.max_compute_workgroups_per_dimension.max(1);
        let dispatch = spread(count.div_ceil(64) as u32, most);
        let rotor_dispatch = if swept == 0 { (0, 0) } else { spread(swept.div_ceil(256) as u32, most) };
        // The largest moment the blades could give: a disc of blades moving all the air they touch.
        let radius = f64::from(rotor.size[0].max(rotor.size[1])) / 2.0;
        let speed = rotor.omega.abs() * radius;
        let area = radius * f64::from(rotor.size[2]) * std::f64::consts::TAU;
        let largest = (8.0 * speed * speed * area * radius).max(1e-3);
        let params = Params {
            nx: nx as u32,
            ny: ny as u32,
            nz: nz as u32,
            n: count as u32,
            row: dispatch.0 * 64,
            count: count as u32,
            tau: setup.tau,
            smag: 18.0 * setup.smagorinsky * setup.smagorinsky,
            axis_x: rotor.axis[0] as f32,
            axis_y: rotor.axis[1] as f32,
            omega: rotor.omega as f32,
            grip: rotor.grip as f32,
            rest_lo: [rotor.lo[0], rotor.lo[1], rotor.lo[2], 0],
            rest_size: [rotor.size[0], rotor.size[1], rotor.size[2], 0],
            probes: setup.probes.len() as u32,
            torque_scale: (f64::from(1u32 << 30) / largest) as f32,
            sponge: setup.sponge,
            rotor_row: rotor_dispatch.0 * 256,
        };
        let fixed = uniform("lattice", std::mem::size_of::<Params>() as u64);
        queue.write_buffer(&fixed, 0, bytemuck::bytes_of(&params));
        let now = uniform("steps", NOW_STRIDE * BATCH as u64);

        let validation = device.push_error_scope(wgpu::ErrorFilter::Validation);
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("aero"), source: wgpu::ShaderSource::Wgsl(shader().into()) });
        let entry = |binding: u32, ty: wgpu::BufferBindingType, moving: bool| wgpu::BindGroupLayoutEntry {
            binding,
            visibility: wgpu::ShaderStages::COMPUTE,
            ty: wgpu::BindingType::Buffer {
                ty,
                has_dynamic_offset: moving,
                min_binding_size: moving.then(|| std::num::NonZeroU64::new(std::mem::size_of::<Now>() as u64)).flatten(),
            },
            count: None,
        };
        let entries: Vec<_> = (0..18u32)
            .map(|b| match b {
                0 | 1 => entry(b, wgpu::BufferBindingType::Uniform, b == 1),
                7..=10 | 12 | 13 | 15 | 16 => entry(b, wgpu::BufferBindingType::Storage { read_only: false }, false),
                _ => entry(b, wgpu::BufferBindingType::Storage { read_only: true }, false),
            })
            .collect();
        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some("aero"), entries: &entries });
        let (a, b) = copies.split_at(4);
        let group = |from: &[wgpu::Buffer], to: &[wgpu::Buffer]| {
            let mut bound: Vec<&wgpu::Buffer> = vec![&fixed, &now, &cells];
            bound.extend(from);
            bound.extend(to);
            bound.extend([&rest, &sums, &squares, &boxes, &record, &turned, &resistance]);
            let entries: Vec<_> = bound
                .into_iter()
                .enumerate()
                .map(|(i, buffer)| wgpu::BindGroupEntry {
                    binding: i as u32,
                    resource: if i == 1 {
                        wgpu::BindingResource::Buffer(wgpu::BufferBinding { buffer, offset: 0, size: std::num::NonZeroU64::new(std::mem::size_of::<Now>() as u64) })
                    } else {
                        buffer.as_entire_binding()
                    },
                })
                .collect();
            device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some("aero"), layout: &layout, entries: &entries })
        };
        let groups = [group(a, b), group(b, a)];
        let pipeline_layout =
            device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some("aero"), bind_group_layouts: &[Some(&layout)], immediate_size: 0 });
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
        let (step, average, probe, torque, start) = (pipeline("step"), pipeline("average"), pipeline("probe"), pipeline("torque"), pipeline("start"));
        let out = Self {
            device: device.clone(),
            queue: queue.clone(),
            params,
            now,
            copies,
            sums,
            squares,
            record,
            turned,
            staging,
            groups,
            step,
            average,
            probe,
            torque,
            dispatch,
            rotor_dispatch,
            omega: rotor.omega,
            ramp: rotor.ramp,
            angle: 0.0,
            steps: 0,
            latest: 0,
            averaged: 0,
            slots,
        };
        let mut encoder = out.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("aero start") });
        // The start goes to copy A, which the second group writes.
        out.record_pass(&mut encoder, &start, 1, 0, out.dispatch);
        out.queue.submit([encoder.finish()]);
        if let Some(error) = pollster::block_on(validation.pop()) {
            return Err(failure(error));
        }
        Ok(out)
    }

    fn record_pass(&self, encoder: &mut wgpu::CommandEncoder, pipeline: &wgpu::ComputePipeline, from: usize, now: usize, dispatch: (u32, u32)) {
        if dispatch.1 == 0 {
            return;
        }
        let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: None, timestamp_writes: None });
        pass.set_pipeline(pipeline);
        pass.set_bind_group(0, &self.groups[from & 1], &[(now as u64 * NOW_STRIDE) as u32]);
        pass.dispatch_workgroups(dispatch.0, dispatch.1, 1);
    }

    /// Advance `steps` steps. Before every `every`th step (counted from the beginning) a sample is
    /// taken; with `averaging` those moments also go into the mean fields.
    pub fn advance(&mut self, steps: usize, every: usize, averaging: bool, mut take: impl FnMut(u64, Sample)) -> Result<()> {
        let every = every.max(1) as u64;
        let probes = self.params.probes as usize;
        let mut left = steps;
        while left > 0 {
            let mut now = vec![0u8; NOW_STRIDE as usize * BATCH];
            let mut taken = Vec::new();
            let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("aero steps") });
            encoder.clear_buffer(&self.turned, 0, None);
            let mut batch = 0;
            while batch < left.min(BATCH) {
                let sampled = self.steps % every == 0;
                if sampled && taken.len() == self.slots {
                    break;
                }
                let speed = if self.ramp > 0 { ((self.steps + 1) as f64 / self.ramp as f64).min(1.0) } else { 1.0 };
                self.angle = (self.angle + self.omega * speed).rem_euclid(std::f64::consts::TAU);
                let block = Now { cosine: self.angle.cos() as f32, sine: self.angle.sin() as f32, slot: taken.len() as u32, speed: speed as f32 };
                let at = batch * NOW_STRIDE as usize;
                now[at..at + std::mem::size_of::<Now>()].copy_from_slice(bytemuck::bytes_of(&block));
                if sampled {
                    if probes > 0 {
                        self.record_pass(&mut encoder, &self.probe, self.latest, batch, (256, (probes as u32).div_ceil(256)));
                    }
                    self.record_pass(&mut encoder, &self.torque, self.latest, batch, self.rotor_dispatch);
                    if averaging {
                        self.record_pass(&mut encoder, &self.average, self.latest, batch, self.dispatch);
                        self.averaged += 1;
                    }
                    taken.push(self.steps);
                }
                self.record_pass(&mut encoder, &self.step, self.latest, batch, self.dispatch);
                self.latest = 1 - self.latest;
                self.steps += 1;
                batch += 1;
            }
            left -= batch;
            self.queue.write_buffer(&self.now, 0, &now);
            if taken.is_empty() {
                self.queue.submit([encoder.finish()]);
                self.wait()?;
                continue;
            }
            let split = (8 * probes.max(1) * self.slots) as u64;
            let used = (8 * probes * taken.len()) as u64;
            if used > 0 {
                encoder.copy_buffer_to_buffer(&self.record, 0, &self.staging, 0, used);
            }
            encoder.copy_buffer_to_buffer(&self.turned, 0, &self.staging, split, 8 * taken.len() as u64);
            self.queue.submit([encoder.finish()]);
            let raw = self.mapped(&self.staging, split + 8 * taken.len() as u64)?;
            let values: &[[f32; 2]] = bytemuck::cast_slice(&raw[..used as usize]);
            let turned: &[[i32; 2]] = bytemuck::cast_slice(&raw[split as usize..]);
            let scale = f64::from(self.params.torque_scale);
            for (i, (step, t)) in taken.into_iter().zip(turned).enumerate() {
                let sample = Sample { probes: values[i * probes..(i + 1) * probes].to_vec(), torque: f64::from(t[0]) / scale, push_x: f64::from(t[1]) / scale };
                take(step, sample);
            }
        }
        Ok(())
    }

    fn wait(&self) -> Result<()> {
        self.device.poll(wgpu::PollType::Wait { submission_index: None, timeout: Some(std::time::Duration::from_secs(600)) }).map_err(failure)?;
        Ok(())
    }

    fn mapped(&self, buffer: &wgpu::Buffer, size: u64) -> Result<Vec<u8>> {
        let (send, receive) = std::sync::mpsc::channel();
        buffer.slice(..size).map_async(wgpu::MapMode::Read, move |result| {
            let _ = send.send(result);
        });
        self.wait()?;
        receive.recv().map_err(failure)?.map_err(failure)?;
        let data = buffer.slice(..size).get_mapped_range().map_err(failure)?.to_vec();
        buffer.unmap();
        Ok(data)
    }

    fn read(&self, buffer: &wgpu::Buffer) -> Result<Vec<[f32; 4]>> {
        const PIECE: u64 = 64 << 20;
        let size = 16 * u64::from(self.params.count);
        let staging = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("fields"),
            size: PIECE.min(size),
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let mut out = Vec::with_capacity(self.params.count as usize);
        let mut at = 0;
        while at < size {
            let part = PIECE.min(size - at);
            let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("fields") });
            encoder.copy_buffer_to_buffer(buffer, at, &staging, 0, part);
            self.queue.submit([encoder.finish()]);
            out.extend_from_slice(bytemuck::cast_slice::<u8, [f32; 4]>(&self.mapped(&staging, part)?));
            at += part;
        }
        Ok(out)
    }

    /// Per cell, the mean over the samples averaged of velocity and density less one, and the
    /// variance of each.
    pub fn means(&self) -> Result<(Vec<[f32; 4]>, Vec<[f32; 4]>)> {
        require(self.averaged > 0, "nothing was averaged")?;
        let k = 1.0 / self.averaged as f64;
        let mut mean = self.read(&self.sums)?;
        let mut variance = self.read(&self.squares)?;
        for (m, v) in mean.iter_mut().flatten().zip(variance.iter_mut().flatten()) {
            let average = f64::from(*m) * k;
            *v = (f64::from(*v) * k - average * average).max(0.0) as f32;
            *m = average as f32;
        }
        Ok((mean, variance))
    }

    /// Velocity and density less one of every cell as it is now. The mean fields begin anew.
    pub fn snapshot(&mut self) -> Result<Vec<[f32; 4]>> {
        let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("snapshot") });
        encoder.clear_buffer(&self.sums, 0, None);
        encoder.clear_buffer(&self.squares, 0, None);
        self.record_pass(&mut encoder, &self.average, self.latest, 0, self.dispatch);
        self.queue.submit([encoder.finish()]);
        let out = self.read(&self.sums)?;
        let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("snapshot") });
        encoder.clear_buffer(&self.sums, 0, None);
        encoder.clear_buffer(&self.squares, 0, None);
        self.queue.submit([encoder.finish()]);
        self.averaged = 0;
        Ok(out)
    }

    pub fn steps(&self) -> u64 {
        self.steps
    }

    /// Bytes the populations take.
    pub fn bytes(&self) -> u64 {
        self.copies.iter().map(wgpu::Buffer::size).sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_directions_are_a_lattice() {
        assert!(((0..19).map(weight).sum::<f64>() - 1.0).abs() < 1e-15);
        for q in 0..19 {
            assert_eq!(C[opposite(q)], C[q].map(|c| -c));
        }
        for a in 0..3 {
            let second: f64 = (0..19).map(|q| weight(q) * f64::from(C[q][a] * C[q][a])).sum();
            assert!((second - 1.0 / 3.0).abs() < 1e-15);
        }
    }

    #[test]
    fn every_loop_of_the_shader_is_written_out() {
        let text = shader();
        assert!(!text.contains("//@"));
        assert_eq!(text.matches("let o18 =").count(), 1);
    }
}
