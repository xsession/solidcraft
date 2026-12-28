//! A fan's air and its sound together (`fan_aeroacoustic3d_v1`), on the graphics card.
//!
//! The case is a box of air with solid bodies standing in it and a rotor turning about an axis
//! along z. The flow is a large-eddy lattice Boltzmann simulation at the true speed of sound, so
//! the sound the blades make is part of the solution and nothing is modelled for it. The blades
//! really turn through the lattice (no frozen rotor). The walls have no wall function: the grid
//! has to resolve what matters of their boundary layers, which suits a small fan's low Reynolds
//! number and needs a grid study.
//!
//! Round everything lies a surface, a box a few cells inside the domain. Pressure and normal
//! velocity on its patches are recorded in time, and the Ffowcs Williams–Hawkings integral over
//! it gives the sound at microphones outside the domain in free field:
//! `4π p' = ∫ ∂t[ρ₀ uₙ / r + p' cos θ / (c r)] + p' cos θ / r² dS` at retarded time. The surface
//! stands still in still air; what flows through it (the fan's jet) is not sound but looks like it
//! at low frequency, and averaging each patch over a few millimetres takes the small eddies of it
//! away while the much longer sound waves stay.
//!
//! With `sound_speed_factor` under 1 the sound is slower than it is and the time steps longer in
//! proportion: a screening run for flow, pressure and power whose noise is not to be used.
use super::{
    acoustic3d::{a_weighting_db, analyse, levels_up_to, Microphone, MicrophoneReport},
    bodies::SurfaceBody,
    poly::PolyMeshSpec,
    RunManifest,
};
use crate::{core::Vec3, require, Result};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::{fmt::Write as _, path::Path};

/// The most cells: what a 32 GB card holds, less the room to work in.
pub const MAX_CELLS: usize = 140_000_000;
pub const MAX_STEPS: f64 = 5.0e6;
pub const MAX_MICROPHONES: usize = 64;
pub const MAX_PLANES: usize = 32;
/// The most values the record in time may hold in memory (patches times samples).
const MAX_RECORD: usize = 400_000_000;
/// The rotor's surface within a cell: parts per side along x and y, and along z.
const FINE: [usize; 3] = [4, 4, 2];
/// Cells per wavelength for a frequency to count as resolved.
const CELLS_PER_WAVELENGTH: f64 = 12.0;
/// The smallest eddy counted, in cells.
const CELLS_PER_EDDY: f64 = 6.0;

fn sound() -> f64 {
    343.0
}
fn density() -> f64 {
    1.204
}
fn viscosity() -> f64 {
    1.51e-5
}
fn whole() -> f64 {
    1.0
}
fn smagorinsky() -> f64 {
    0.1
}
fn sample_rate() -> f64 {
    80_000.0
}
fn inset() -> usize {
    8
}
fn sponge() -> usize {
    6
}
fn patch() -> f64 {
    0.003
}
fn frames() -> usize {
    2
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TurningRotor {
    /// Closed surfaces, metres in the domain, as they stand at the start. They may overlap.
    pub bodies: Vec<SurfaceBody>,
    /// Where its axis, along z, crosses the x-y plane, m.
    pub axis_m: [f64; 2],
    /// Counter-clockwise seen from +z when positive.
    pub rpm: f64,
    /// Blades, for the blade-passing frequency.
    pub blades: usize,
    /// Turns in which it comes up to speed.
    #[serde(default = "whole")]
    pub ramp_revolutions: f64,
    /// How hard a cell the blades fill in part pulls its air along: the half-filled cell's rate,
    /// in tip speeds per cell. 0 takes the filled share at every step, whatever its length.
    #[serde(default)]
    pub grip: f64,
}

/// A box whose air resists the flow as fins or a mesh do: `Δp = K ½ ρ v²` over `length` metres
/// is `inertial_per_m = K / length`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Resistance {
    pub name: String,
    pub min_m: [f64; 3],
    pub max_m: [f64; 3],
    pub inertial_per_m: f64,
}

/// A rectangle, one cell thick, through which the flow is measured.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FlowPlane {
    pub name: String,
    pub min_m: [f64; 3],
    pub max_m: [f64; 3],
    /// 0, 1 or 2 for x, y or z.
    pub axis: usize,
    /// Count flow toward the lower end of the axis as positive.
    #[serde(default)]
    pub toward_low: bool,
}

/// For checking the solver: a round pulse of pressure in still air at the start.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Pulse {
    pub centre_m: [f64; 3],
    pub radius_m: f64,
    pub pressure_pa: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FanAeroacoustic3dCase {
    /// Cells along x, y and z.
    pub dimensions: [usize; 3],
    pub cell_m: f64,
    #[serde(default = "sound")]
    pub sound_speed_m_per_s: f64,
    #[serde(default = "density")]
    pub density_kg_per_m3: f64,
    #[serde(default = "viscosity")]
    pub kinematic_viscosity_m2_per_s: f64,
    /// 1 for sound at its true speed; less for a faster run of the flow alone.
    #[serde(default = "whole")]
    pub sound_speed_factor: f64,
    #[serde(default = "smagorinsky")]
    pub smagorinsky: f64,
    #[serde(default)]
    pub rotor: Option<TurningRotor>,
    #[serde(default)]
    pub bodies: Vec<SurfaceBody>,
    #[serde(default)]
    pub resistances: Vec<Resistance>,
    #[serde(default)]
    pub flow_planes: Vec<FlowPlane>,
    /// Outside the surface (in the domain's coordinates) by the integral over it, inside directly.
    #[serde(default)]
    pub microphones: Vec<Microphone>,
    pub duration_s: f64,
    /// From when on flow, sound and mean fields are measured, s.
    pub settle_s: f64,
    #[serde(default = "sample_rate")]
    pub sample_rate_hz: f64,
    /// Cells between the domain's edge and the surface.
    #[serde(default = "inset")]
    pub surface_inset_cells: usize,
    /// Cells at the domain's edge over which eddies are damped, less than the inset.
    #[serde(default = "sponge")]
    pub sponge_cells: usize,
    #[serde(default = "patch")]
    pub patch_m: f64,
    /// The field files hold the mean of cubes of so many cells a side; 0 writes none.
    #[serde(default = "frames")]
    pub field_block: usize,
    #[serde(default)]
    pub pulse: Option<Pulse>,
    /// Part of a card's name, or `#` and its number.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub device: Option<String>,
}

/// A patch of the surface, or a piece of a plane.
#[cfg_attr(not(feature = "gpu"), allow(dead_code))]
#[derive(Clone, Copy, Debug)]
struct Piece {
    centre: [f64; 3],
    axis: usize,
    /// The sign of its outward normal along the axis.
    out: f64,
    lo: [usize; 3],
    size: [usize; 3],
    open: usize,
}

impl FanAeroacoustic3dCase {
    /// The time step: the one in which sound crosses a cell in the lattice's own way.
    pub fn time_step(&self) -> f64 {
        self.cell_m / (3f64.sqrt() * self.sound_speed_m_per_s * self.sound_speed_factor)
    }

    fn every(&self) -> usize {
        ((1.0 / (self.sample_rate_hz * self.time_step())).floor() as usize).max(1)
    }

    /// Speed of the blades' tips, m/s.
    fn tip_speed(&self) -> Option<f64> {
        self.rotor.as_ref().map(|r| {
            let reach = r.bodies.iter().flat_map(|b| &b.vertices).map(|v| (v[0] - r.axis_m[0]).hypot(v[1] - r.axis_m[1])).fold(0.0, f64::max);
            r.rpm.abs() / 60.0 * std::f64::consts::TAU * reach
        })
    }

    /// Up to which frequency the run says something about the noise: what grid, patches and samples
    /// carry of sound, and with a rotor also what the grid carries of the eddies that make it. Those
    /// under [`CELLS_PER_EDDY`] cells, swept along at the tips' speed, are the grid's own noise.
    pub fn limit_hz(&self) -> f64 {
        self.sound_limit_hz().min(self.tip_speed().map_or(f64::MAX, |u| u / (CELLS_PER_EDDY * self.cell_m)))
    }

    fn sound_limit_hz(&self) -> f64 {
        let c = self.sound_speed_m_per_s * self.sound_speed_factor;
        let fs = 1.0 / (self.every() as f64 * self.time_step());
        (c / (CELLS_PER_WAVELENGTH * self.cell_m)).min(c / (4.0 * self.patch_m)).min(0.4 * fs).min(20_000.0)
    }

    fn lengths(&self) -> [f64; 3] {
        self.dimensions.map(|n| n as f64 * self.cell_m)
    }

    fn check(&self) -> Result<()> {
        let positive = |v: f64| v.is_finite() && v > 0.0;
        require(positive(self.cell_m) && self.cell_m < 0.1, "cell_m must be more than 0 and under 0.1 m")?;
        let cells = self.dimensions.iter().try_fold(1usize, |a, n| a.checked_mul(*n)).unwrap_or(usize::MAX);
        require(cells <= MAX_CELLS, format!("the grid has {cells} cells; at most {MAX_CELLS}"))?;
        require(self.surface_inset_cells >= 3 && self.sponge_cells < self.surface_inset_cells, "the surface needs 3 cells of room or more, and the sponge must end before it")?;
        require(self.dimensions.iter().all(|n| *n >= 2 * self.surface_inset_cells + 8), "the grid needs at least 8 cells inside its surface along each axis")?;
        require(
            positive(self.sound_speed_m_per_s) && positive(self.density_kg_per_m3) && positive(self.kinematic_viscosity_m2_per_s),
            "the air's speed of sound, density and viscosity must be positive",
        )?;
        require(self.sound_speed_factor > 0.0 && self.sound_speed_factor <= 1.0, "sound_speed_factor must be more than 0 and at most 1")?;
        require((0.0..=0.3).contains(&self.smagorinsky), "smagorinsky must be 0 to 0.3")?;
        require(positive(self.duration_s) && self.settle_s >= 0.0 && self.settle_s < self.duration_s, "settle_s must be at least 0 and before the end")?;
        require(self.duration_s / self.time_step() <= MAX_STEPS, format!("the run takes more than {MAX_STEPS} steps; shorten it"))?;
        require(positive(self.sample_rate_hz) && positive(self.patch_m) && self.field_block <= 16, "sample_rate_hz and patch_m must be positive, field_block at most 16")?;
        require(self.microphones.len() <= MAX_MICROPHONES && self.flow_planes.len() <= MAX_PLANES, "too many microphones or flow planes")?;
        let mut names = std::collections::BTreeSet::new();
        for name in self.microphones.iter().map(|m| &m.name).chain(self.flow_planes.iter().map(|p| &p.name)) {
            require(!name.is_empty() && name.len() <= 80 && names.insert(name), "microphones and flow planes need unique names of 1 to 80 characters")?;
        }
        let size = self.lengths();
        for p in &self.flow_planes {
            require(p.axis < 3, format!("{}: axis must be 0, 1 or 2", p.name))?;
            require((0..3).all(|a| p.min_m[a] <= p.max_m[a] && p.min_m[a] >= 0.0 && p.max_m[a] <= size[a]), format!("{} leaves the domain", p.name))?;
        }
        for r in &self.resistances {
            require(r.inertial_per_m.is_finite() && r.inertial_per_m >= 0.0 && (0..3).all(|a| r.min_m[a] < r.max_m[a]), format!("{}: give a box and a resistance of 0 or more", r.name))?;
        }
        if let Some(r) = &self.rotor {
            require(!r.bodies.is_empty() && r.blades > 0 && r.rpm.is_finite() && r.rpm != 0.0 && r.ramp_revolutions >= 0.0 && r.grip >= 0.0, "the rotor needs bodies, blades and a speed")?;
            let reach = r.bodies.iter().flat_map(|b| &b.vertices).map(|v| (v[0] - r.axis_m[0]).hypot(v[1] - r.axis_m[1])).fold(0.0, f64::max);
            let room = self.surface_inset_cells as f64 * self.cell_m;
            require((0..2).all(|a| r.axis_m[a] - reach > room && r.axis_m[a] + reach < size[a] - room), "the rotor must turn inside the surface")?;
            let mach = r.rpm.abs() / 60.0 * std::f64::consts::TAU * reach / (self.sound_speed_m_per_s * self.sound_speed_factor);
            require(mach < 0.3, format!("the blades reach {mach:.2} times the speed of sound of the run; at most 0.3 (raise sound_speed_factor)"))?;
        }
        if let Some(p) = &self.pulse {
            require(positive(p.radius_m) && p.pressure_pa.is_finite(), "the pulse needs a radius and a pressure")?;
        }
        Ok(())
    }

    fn cell_at(&self, v: f64, axis: usize) -> usize {
        ((v / self.cell_m).floor().max(0.0) as usize).min(self.dimensions[axis] - 1)
    }

    /// Split the box of cells `lo..hi`, one thick along `axis`, into pieces of at most `side` a side.
    fn pieces(&self, lo: [usize; 3], hi: [usize; 3], axis: usize, out: f64, side: usize, solid: &[bool]) -> Vec<Piece> {
        let (a, b) = ((axis + 1) % 3, (axis + 2) % 3);
        let [nx, ny, _] = self.dimensions;
        let parts = |axis: usize| -> Vec<(usize, usize)> {
            let n = hi[axis] - lo[axis];
            let count = n.div_ceil(side).max(1);
            (0..count).map(|k| (lo[axis] + k * n / count, lo[axis] + (k + 1) * n / count)).collect()
        };
        let mut all = Vec::new();
        for (a0, a1) in parts(a) {
            for (b0, b1) in parts(b) {
                let mut from = lo;
                let mut size = [1usize; 3];
                (from[a], size[a]) = (a0, a1 - a0);
                (from[b], size[b]) = (b0, b1 - b0);
                let mut open = 0;
                for k in from[2]..from[2] + size[2] {
                    for j in from[1]..from[1] + size[1] {
                        open += (from[0]..from[0] + size[0]).filter(|i| !solid[(k * ny + j) * nx + i]).count();
                    }
                }
                let centre = [0, 1, 2].map(|i| (from[i] as f64 + 0.5 * size[i] as f64) * self.cell_m);
                all.push(Piece { centre, axis, out, lo: from, size, open });
            }
        }
        all
    }

    #[cfg(not(feature = "gpu"))]
    pub(crate) fn run(&self, _out: &Path, _m: &mut RunManifest) -> Result<()> {
        self.check()?;
        Err(crate::SolverError::NumericalFailure("a fan's noise is computed on the graphics card; this solver was built without the `gpu` feature".into()))
    }

    #[cfg(feature = "gpu")]
    pub(crate) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        use crate::gpu::aero::{self, Aero, ProbeBox, Rotor, Setup};
        self.check()?;
        let begun = std::time::Instant::now();
        let [nx, ny, nz] = self.dimensions;
        let cells = nx * ny * nz;
        let h = self.cell_m;
        let dt = self.time_step();
        let c = self.sound_speed_m_per_s * self.sound_speed_factor;
        let rho = self.density_kg_per_m3;
        let to_velocity = h / dt;
        let to_pressure = rho * c * c;
        let at = |i: usize, j: usize, k: usize| (k * ny + j) * nx + i;
        let mut notes: Vec<String> = Vec::new();

        // What stands still.
        let spec = PolyMeshSpec { dimensions: self.dimensions, lengths: Vec3::new(nx as f64 * h, ny as f64 * h, nz as f64 * h), ..Default::default() };
        let mut solid = vec![false; cells];
        for body in &self.bodies {
            let mut any = false;
            for (s, b) in solid.iter_mut().zip(body.voxelize(&spec)?) {
                any |= b;
                *s |= b;
            }
            if !any {
                notes.push(format!("{} holds no cell centre and is left out; use smaller cells to include it", body.name));
            }
        }
        // The rotor, as the share of each cell it fills.
        let rotor = match &self.rotor {
            None => Rotor::default(),
            Some(r) => self.rotor_shares(r, dt)?,
        };

        let mut words = vec![0u32; cells];
        let edge = |i: usize, n: usize| i == 0 || i == n - 1;
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let cell = at(i, j, k);
                    if edge(i, nx) || edge(j, ny) || edge(k, nz) {
                        let inward = |i: usize, n: usize| if i == 0 { 2 } else if i == n - 1 { 0 } else { 1u32 };
                        require(!solid[cell], "a body reaches the edge of the domain; leave air around it")?;
                        words[cell] = aero::EDGE | (inward(i, nx) | inward(j, ny) << 2 | inward(k, nz) << 4) << aero::INWARD_SHIFT;
                        continue;
                    }
                    if solid[cell] {
                        words[cell] = aero::SOLID;
                        continue;
                    }
                    let mut word = 0;
                    'near: for dk in [k - 1, k, k + 1] {
                        for dj in [j - 1, j, j + 1] {
                            if solid[at(i - 1, dj, dk)] || solid[at(i, dj, dk)] || solid[at(i + 1, dj, dk)] {
                                word |= aero::NEAR;
                                break 'near;
                            }
                        }
                    }
                    let depth = [i.min(nx - 1 - i), j.min(ny - 1 - j), k.min(nz - 1 - k)].into_iter().min().unwrap_or(0);
                    if depth < self.sponge_cells {
                        let s = 1.0 - depth as f64 / self.sponge_cells as f64;
                        word |= ((255.0 * s * s) as u32) << aero::SPONGE_SHIFT;
                    }
                    let inside = |i: usize, a: usize| (i as u32) >= rotor.lo[a] && (i as u32) < rotor.lo[a] + rotor.size[a];
                    if inside(i, 0) && inside(j, 1) && inside(k, 2) {
                        word |= aero::ROTOR;
                    }
                    let centre = [i, j, k].map(|v| (v as f64 + 0.5) * h);
                    if let Some(b) = self.resistances.iter().position(|r| (0..3).all(|a| centre[a] >= r.min_m[a] && centre[a] < r.max_m[a])) {
                        word |= ((b + 1) as u32) << aero::RESISTANCE_SHIFT;
                    }
                    words[cell] = word;
                }
            }
        }
        require(self.resistances.len() <= aero::MAX_RESISTANCES, format!("at most {} resistances", aero::MAX_RESISTANCES))?;

        // The surface, the planes, and the microphones inside.
        let inset = self.surface_inset_cells;
        let side = ((self.patch_m / h).round() as usize).clamp(1, 16);
        let mut pieces = Vec::new();
        for axis in 0..3 {
            for (place, sign) in [(inset, -1.0), (self.dimensions[axis] - 1 - inset, 1.0)] {
                let mut lo = [inset; 3];
                let mut hi = self.dimensions.map(|n| n - inset);
                lo[axis] = place;
                hi[axis] = place + 1;
                pieces.extend(self.pieces(lo, hi, axis, sign, side, &solid));
            }
        }
        let around = pieces.len();
        require(pieces.iter().all(|p| p.open == p.size.iter().product::<usize>()), "a body reaches the surface; leave air around it")?;
        let mut planes = Vec::new();
        for p in &self.flow_planes {
            let mut lo = [0, 1, 2].map(|a| self.cell_at(p.min_m[a], a));
            let mut hi = [0, 1, 2].map(|a| self.cell_at(p.max_m[a] - 1e-9, a).max(lo[a]) + 1);
            lo[p.axis] = self.cell_at(0.5 * (p.min_m[p.axis] + p.max_m[p.axis]), p.axis);
            hi[p.axis] = lo[p.axis] + 1;
            let from = pieces.len();
            pieces.extend(self.pieces(lo, hi, p.axis, if p.toward_low { -1.0 } else { 1.0 }, 16, &solid));
            require(pieces[from..].iter().any(|p| p.open > 0), format!("{} lies wholly in a body", p.name))?;
            planes.push(from..pieces.len());
        }
        let low = inset as f64 * h;
        let inside = |p: &[f64; 3]| (0..3).all(|a| p[a] > low && p[a] < self.lengths()[a] - low);
        let mut heard = Vec::new();
        for mic in &self.microphones {
            heard.push(if inside(&mic.position_m) {
                let lo = [0, 1, 2].map(|a| self.cell_at(mic.position_m[a], a));
                require(!solid[at(lo[0], lo[1], lo[2])], format!("microphone {} is inside a body", mic.name))?;
                pieces.push(Piece { centre: mic.position_m, axis: 2, out: 1.0, lo, size: [1; 3], open: 1 });
                Some(pieces.len() - 1)
            } else {
                let gap = (0..3).map(|a| (low - mic.position_m[a]).max(mic.position_m[a] - self.lengths()[a] + low)).fold(f64::MIN, f64::max);
                require(gap > 2.0 * self.patch_m, format!("microphone {} is too near the surface; move it inside or further out", mic.name))?;
                None
            });
        }

        let start = match &self.pulse {
            None => Vec::new(),
            Some(p) => (0..cells)
                .map(|cell| {
                    let centre = [cell % nx, (cell / nx) % ny, cell / (nx * ny)].map(|v| (v as f64 + 0.5) * h);
                    let r2: f64 = (0..3).map(|a| (centre[a] - p.centre_m[a]).powi(2)).sum();
                    [0.0, 0.0, 0.0, (p.pressure_pa / to_pressure * (-r2 / (p.radius_m * p.radius_m)).exp()) as f32]
                })
                .collect(),
        };
        let gpu = crate::gpu::open(self.device.as_deref())?;
        m.backend = format!("gpu:{}", gpu.name);
        let setup = Setup {
            size: self.dimensions,
            cells: words,
            tau: (3.0 * self.kinematic_viscosity_m2_per_s * dt / (h * h) + 0.5) as f32,
            smagorinsky: self.smagorinsky as f32,
            sponge: 0.1,
            resistances: self.resistances.iter().map(|r| (0.5 * r.inertial_per_m * h) as f32).collect(),
            probes: pieces
                .iter()
                .map(|p| ProbeBox { lo: p.lo.map(|v| v as u32), axis: p.axis as u32, size: p.size.map(|v| v as u32), spare: 0 })
                .collect(),
            rotor,
            start,
        };
        let mut lattice = Aero::new(&gpu, &setup)?;
        drop(setup);

        let every = self.every();
        let fs = 1.0 / (every as f64 * dt);
        let steps = (self.duration_s / dt).ceil() as usize;
        let settle = ((self.settle_s / dt).ceil() as usize).min(steps - every.min(steps - 1));
        let samples = steps.div_ceil(every);
        require(pieces.len() * samples <= MAX_RECORD, "the record in time is too long; use larger patches, a lower sample rate or a shorter run")?;
        // Per piece in time: pressure (Pa) and velocity along its outward normal (m/s), means over
        // its open cells.
        let mut record: Vec<[f32; 2]> = Vec::with_capacity(pieces.len() * samples);
        let mut torque = Vec::with_capacity(samples);
        let to_torque = rho * h.powi(5) / (dt * dt);
        let mut wrong = false;
        let scales: Vec<(f64, f64)> = pieces
            .iter()
            .map(|p| {
                let k = 1.0 / p.open.max(1) as f64;
                (k * to_pressure, k * to_velocity * p.out)
            })
            .collect();
        let mut take = |_: u64, s: aero::Sample| {
            for (v, (p, u)) in s.probes.iter().zip(&scales) {
                wrong |= !(v[0].is_finite() && v[1].is_finite());
                record.push([(f64::from(v[0]) * p) as f32, (f64::from(v[1]) * u) as f32]);
            }
            torque.push(s.torque * to_torque);
        };
        // In stretches, so that a run that went wrong ends there.
        let mut progress = super::poly::Progress::new(out, steps);
        let no_goals = Default::default();
        let mut done = 0;
        let stretch = 8192;
        while done < steps {
            let next = if done < settle { settle.min(done + stretch) } else { steps.min(done + stretch) };
            lattice.advance(next - done, every, done >= settle && self.field_block > 0, &mut take)?;
            done = next;
            progress.step(done, done as f64 * dt, &no_goals);
        }
        progress.finish();
        require(!wrong, "the flow stopped being finite; the run diverged (use smaller cells or a larger smagorinsky)")?;
        let seconds = begun.elapsed().as_secs_f64();
        let count = pieces.len();
        let samples = torque.len();
        let first = settle.div_ceil(every).min(samples - 1);
        let value = |sample: usize, piece: usize| record[sample * count + piece];
        let mean = |f: &dyn Fn(usize) -> f64, from: usize, to: usize| (from..to).map(f).sum::<f64>() / (to - from).max(1) as f64;
        let middle = first + (samples - first) / 2;

        // Flow and pressure through the planes.
        let area = |p: &Piece| p.open as f64 * h * h;
        let flow = |s: usize, plane: &std::ops::Range<usize>| plane.clone().map(|i| f64::from(value(s, i)[1]) * area(&pieces[i])).sum::<f64>();
        let level = |s: usize, plane: &std::ops::Range<usize>| {
            let whole: f64 = plane.clone().map(|i| area(&pieces[i])).sum();
            plane.clone().map(|i| f64::from(value(s, i)[0]) * area(&pieces[i])).sum::<f64>() / whole
        };
        let surface = 0..around;
        // The room's pressure is that round the fan; the domain's own mean may wander a little.
        let above = |s: usize, plane: &std::ops::Range<usize>| level(s, plane) - level(s, &surface);
        let plane_reports: Vec<_> = self
            .flow_planes
            .iter()
            .zip(&planes)
            .map(|(p, range)| {
                let q = |a, b| mean(&|s| flow(s, range), a, b);
                let dp = |a, b| mean(&|s| above(s, range), a, b);
                json!({
                    "name": p.name,
                    "open_area_m2": range.clone().map(|i| area(&pieces[i])).sum::<f64>(),
                    "flow_m3_per_s": q(first, samples),
                    "flow_first_half_m3_per_s": q(first, middle),
                    "flow_second_half_m3_per_s": q(middle, samples),
                    "static_pressure_pa": dp(first, samples),
                    "static_pressure_first_half_pa": dp(first, middle),
                    "static_pressure_second_half_pa": dp(middle, samples),
                })
            })
            .collect();
        let leaving = mean(&|s| flow(s, &surface), first, samples);
        let passing = mean(&|s| surface.clone().map(|i| f64::from(value(s, i)[1]).max(0.0) * area(&pieces[i])).sum(), first, samples);

        // The microphones.
        let limit = self.limit_hz();
        let quiet = self.sound_speed_factor < 1.0;
        if quiet {
            notes.push("sound_speed_factor is under 1: the noise is not that of the fan, only flow, pressure and power count".into());
        }
        let mut reports: Vec<MicrophoneReport> = Vec::new();
        let (mut halves, mut unlimited) = (Vec::new(), Vec::new());
        let mut signals = Vec::new();
        for (mic, direct) in self.microphones.iter().zip(&heard) {
            let signal: Vec<f64> = match direct {
                Some(piece) => (first..samples).map(|s| f64::from(value(s, *piece)[0])).collect(),
                None => {
                    let read = |s: usize, i: usize| value(s, i).map(f64::from);
                    far_field(&pieces[..around], &read, first, samples, h * h, rho, c, fs, mic.position_m)
                }
            };
            let mut report = analyse(&mic.name, mic.position_m, &signal, fs, limit)?;
            // Above the limit the eddies are the grid's and not the fan's: their noise counts in no level.
            unlimited.push(report.a_weighted_db);
            (report.spl_db, report.a_weighted_db) = levels_up_to(&signal, fs, limit)?;
            let half = signal.len() / 2;
            let a = |x: &[f64]| levels_up_to(x, fs, limit).map(|(_, weighted)| weighted);
            halves.push([a(&signal[..half])?, a(&signal[half..])?]);
            reports.push(report);
            signals.push(signal);
        }
        if !signals.is_empty() {
            let mut text = String::from("time_s");
            for mic in &self.microphones {
                text.push(',');
                text.push_str(&mic.name.replace([',', '"', '\n', '\r'], "_"));
            }
            text.push('\n');
            for s in 0..signals.iter().map(Vec::len).min().unwrap_or(0) {
                _ = write!(text, "{:.7e}", s as f64 / fs);
                for signal in &signals {
                    _ = write!(text, ",{:.5e}", signal[s]);
                }
                text.push('\n');
            }
            std::fs::write(out.join("microphones.csv"), text)?;
            m.files.push("microphones.csv".into());
        }
        // Flow, pressure and torque in time, from the start.
        let mut text = String::from("time_s,torque_n_m");
        for p in &self.flow_planes {
            let name = p.name.replace([',', '"', '\n', '\r'], "_");
            _ = write!(text, ",{name} flow_m3_per_s,{name} pressure_pa");
        }
        text.push('\n');
        for (s, t) in torque.iter().enumerate().step_by((samples / 4000).max(1)) {
            _ = write!(text, "{:.6e},{t:.5e}", s as f64 / fs);
            for range in &planes {
                _ = write!(text, ",{:.5e},{:.5e}", flow(s, range), above(s, range));
            }
            text.push('\n');
        }
        std::fs::write(out.join("fan_history.csv"), text)?;
        m.files.push("fan_history.csv".into());

        // The tones of the blades.
        let shaft = self.rotor.as_ref().map(|r| {
            let mean_torque = mean(&|s| torque[s], first, samples);
            let omega = r.rpm / 60.0 * std::f64::consts::TAU;
            let passing_hz = r.rpm.abs() / 60.0 * r.blades as f64;
            let tones: Vec<_> = signals
                .iter()
                .zip(&self.microphones)
                .map(|(x, mic)| {
                    let levels: Vec<_> = (1..=6)
                        .map(|k| k as f64 * passing_hz)
                        .take_while(|f| *f < limit)
                        .map(|f| {
                            let tone = tone_db(x, fs, f);
                            json!({"frequency_hz": f, "level_db": tone, "a_weighted_db": tone + a_weighting_db(f)})
                        })
                        .collect();
                    json!({"microphone": mic.name, "harmonics": levels})
                })
                .collect();
            json!({
                "rpm": r.rpm,
                "blades": r.blades,
                "blade_passing_hz": passing_hz,
                "revolutions": self.duration_s * r.rpm.abs() / 60.0,
                "revolutions_measured": (samples - first) as f64 / fs * r.rpm.abs() / 60.0,
                "torque_n_m": mean_torque,
                "torque_first_half_n_m": mean(&|s| torque[s], first, middle),
                "torque_second_half_n_m": mean(&|s| torque[s], middle, samples),
                "shaft_power_w": mean_torque * omega,
                "blade_tones": tones,
            })
        });

        if self.field_block > 0 {
            let (mean, variance) = lattice.means()?;
            let now = lattice.snapshot()?;
            self.write_fields(out, m, &solid, &mean, &variance, &now, to_velocity, to_pressure)?;
        }
        let updates = cells as f64 * steps as f64;
        let report = json!({
            "cells": cells,
            "dimensions": self.dimensions,
            "cell_m": h,
            "time_step_s": dt,
            "steps": steps,
            "sample_rate_hz": fs,
            "samples_measured": samples - first,
            "valid_up_to_hz": limit,
            "sound_resolved_up_to_hz": self.sound_limit_hz(),
            "room_pressure_pa": [mean(&|s| level(s, &surface), first, middle), mean(&|s| level(s, &surface), middle, samples)],
            "frequency_resolution_hz": fs / (samples - first).max(1) as f64,
            "true_sound_speed": !quiet,
            "relaxation_time": 3.0 * self.kinematic_viscosity_m2_per_s * dt / (h * h) + 0.5,
            "surface_patches": around,
            "planes": plane_reports,
            "rotor": shaft,
            "mass_balance": {"through_surface_m3_per_s": passing, "imbalance_m3_per_s": leaving, "relative": if passing > 0.0 { leaving / passing } else { 0.0 }},
            "microphones": reports,
            "a_weighted_halves_db": halves,
            "a_weighted_beyond_limit_too_db": unlimited,
            "wall_seconds": seconds,
            "million_cell_updates_per_second": updates / seconds / 1e6,
            "notes": notes,
        });
        super::domains::json(out, m, "fan_report.json", &report)?;
        for (p, range) in self.flow_planes.iter().zip(&planes) {
            super::domains::metric(m, &format!("flow_{}_m3_per_s", p.name), mean(&|s| flow(s, range), first, samples));
        }
        for r in &reports {
            super::domains::metric(m, &format!("noise_{}_dba", r.name), r.a_weighted_db);
        }
        if self.rotor.is_some() {
            super::domains::metric(m, "torque_n_m", mean(&|s| torque[s], first, samples));
        }
        super::domains::metric(m, "million_cell_updates_per_second", updates / seconds / 1e6);
        Ok(())
    }

    #[cfg(feature = "gpu")]
    fn rotor_shares(&self, r: &TurningRotor, dt: f64) -> Result<crate::gpu::aero::Rotor> {
        let h = self.cell_m;
        let points = || r.bodies.iter().flat_map(|b| &b.vertices);
        let reach = points().map(|v| (v[0] - r.axis_m[0]).hypot(v[1] - r.axis_m[1])).fold(0.0, f64::max);
        let (bottom, top) = points().fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(v[2]), b.max(v[2])));
        let lo = [
            ((r.axis_m[0] - reach) / h).floor() as usize - 2,
            ((r.axis_m[1] - reach) / h).floor() as usize - 2,
            (bottom / h).floor().max(1.0) as usize,
        ];
        let hi = [((r.axis_m[0] + reach) / h).ceil() as usize + 2, ((r.axis_m[1] + reach) / h).ceil() as usize + 2, (top / h).ceil() as usize];
        require(bottom > 0.0 && (0..3).all(|a| hi[a] < self.dimensions[a]), "the rotor leaves the domain")?;
        let size = [0, 1, 2].map(|a| hi[a] - lo[a]);
        // The box in finer cells, whose centres say what share of each cell is filled.
        let fine = [0, 1, 2].map(|a| size[a] * FINE[a]);
        let spec = PolyMeshSpec { dimensions: fine, lengths: Vec3::new(size[0] as f64 * h, size[1] as f64 * h, size[2] as f64 * h), ..Default::default() };
        let mut filled = vec![false; fine.iter().product()];
        for body in &r.bodies {
            let mut moved = body.clone();
            for v in &mut moved.vertices {
                for a in 0..3 {
                    v[a] -= lo[a] as f64 * h;
                }
            }
            for (f, b) in filled.iter_mut().zip(moved.voxelize(&spec)?) {
                *f |= b;
            }
        }
        // How far the middle of each cell is from the rotor's surface, layer by layer (the rotor
        // turns in the layers' plane), up to two cells: 0 is two cells outside, 255 two inside.
        const FAR: f64 = 2.0;
        let around = FAR as i64 * FINE[0] as i64;
        let half = 0.5 / FINE[0] as f64;
        let mut near: Vec<(i64, i64, f64)> = (-around..around)
            .flat_map(|y| (-around..around).map(move |x| (x, y)))
            .map(|(x, y)| (x, y, ((x as f64 + 0.5) / FINE[0] as f64).hypot((y as f64 + 0.5) / FINE[1] as f64)))
            .filter(|n| n.2 - half < FAR)
            .collect();
        near.sort_by(|a, b| a.2.total_cmp(&b.2));
        let depth = |x: usize, y: usize, layer: usize| {
            let (cx, cy) = ((x * FINE[0] + FINE[0] / 2) as i64, (y * FINE[1] + FINE[1] / 2) as i64);
            let to = |want: bool| {
                near.iter()
                    .find(|(dx, dy, _)| {
                        let (u, v) = (cx + dx, cy + dy);
                        let there = u >= 0 && v >= 0 && u < fine[0] as i64 && v < fine[1] as i64 && filled[(layer * fine[1] + v as usize) * fine[0] + u as usize];
                        there == want
                    })
                    .map_or(FAR, |n| n.2 - half)
            };
            (to(false) - to(true)).clamp(-FAR, FAR)
        };
        let mut share = Vec::with_capacity(size.iter().product());
        for z in 0..size[2] {
            for y in 0..size[1] {
                for x in 0..size[0] {
                    let mean = (0..FINE[2]).map(|k| depth(x, y, z * FINE[2] + k)).sum::<f64>() / FINE[2] as f64;
                    share.push(((0.5 + 0.25 * mean) * 255.0).round() as u8);
                }
            }
        }
        let omega = r.rpm / 60.0 * std::f64::consts::TAU * dt;
        Ok(crate::gpu::aero::Rotor {
            lo: lo.map(|v| v as u32),
            size: size.map(|v| v as u32),
            share,
            axis: r.axis_m.map(|v| v / h),
            omega,
            ramp: (r.ramp_revolutions * std::f64::consts::TAU / omega.abs()) as u64,
            grip: r.grip * omega.abs() * reach / h,
        })
    }

    /// The mean fields and the last moment's vortices, as VTK image data.
    #[cfg(feature = "gpu")]
    #[allow(clippy::too_many_arguments)]
    fn write_fields(&self, out: &Path, m: &mut RunManifest, solid: &[bool], mean: &[[f32; 4]], variance: &[[f32; 4]], now: &[[f32; 4]], to_velocity: f64, to_pressure: f64) -> Result<()> {
        let [nx, ny, nz] = self.dimensions;
        let b = self.field_block;
        let coarse = [nx / b, ny / b, nz / b];
        let at = |i: usize, j: usize, k: usize| (k * ny + j) * nx + i;
        let n: usize = coarse.iter().product();
        // velocity x y z, pressure, sound level, turbulent energy, turbulence share, vorticity, Q
        let mut fields = vec![[0f32; 9]; n];
        let mut ghost = vec![0u8; n];
        let tip = self.tip_speed().unwrap_or(1.0);
        let gradient = |i: usize, j: usize, k: usize| -> [[f64; 3]; 3] {
            let mut g = [[0.0; 3]; 3];
            for (a, (low, high)) in [
                ((i > 0).then(|| at(i - 1, j, k)), (i + 1 < nx).then(|| at(i + 1, j, k))),
                ((j > 0).then(|| at(i, j - 1, k)), (j + 1 < ny).then(|| at(i, j + 1, k))),
                ((k > 0).then(|| at(i, j, k - 1)), (k + 1 < nz).then(|| at(i, j, k + 1))),
            ]
            .into_iter()
            .enumerate()
            {
                if let (Some(low), Some(high)) = (low, high) {
                    for v in 0..3 {
                        g[v][a] = f64::from(now[high][v] - now[low][v]) * 0.5 * to_velocity / self.cell_m;
                    }
                }
            }
            g
        };
        for (cell, (f, ghost)) in fields.iter_mut().zip(&mut ghost).enumerate() {
            let c = [cell % coarse[0], (cell / coarse[0]) % coarse[1], cell / (coarse[0] * coarse[1])];
            let mut sum = [0f64; 9];
            let mut air = 0;
            for k in c[2] * b..(c[2] + 1) * b {
                for j in c[1] * b..(c[1] + 1) * b {
                    for i in c[0] * b..(c[0] + 1) * b {
                        let n = at(i, j, k);
                        if solid[n] {
                            continue;
                        }
                        air += 1;
                        for a in 0..3 {
                            sum[a] += f64::from(mean[n][a]) * to_velocity;
                        }
                        sum[3] += f64::from(mean[n][3]) * to_pressure;
                        sum[4] += f64::from(variance[n][3]) * to_pressure * to_pressure;
                        sum[5] += 0.5 * variance[n][..3].iter().map(|v| f64::from(*v)).sum::<f64>() * to_velocity * to_velocity;
                        let g = gradient(i, j, k);
                        let w = [g[2][1] - g[1][2], g[0][2] - g[2][0], g[1][0] - g[0][1]];
                        let spin: f64 = w.iter().map(|v| v * v).sum();
                        let strain: f64 = (0..3).flat_map(|p| (0..3).map(move |q| (p, q))).map(|(p, q)| (0.5 * (g[p][q] + g[q][p])).powi(2)).sum();
                        sum[7] += spin.sqrt();
                        sum[8] += 0.5 * (0.5 * spin - strain);
                    }
                }
            }
            if 2 * air < b * b * b {
                *ghost = 32;
                continue;
            }
            for v in &mut sum {
                *v /= air as f64;
            }
            sum[4] = 10.0 * (sum[4].max(1e-14) / 4e-10).log10();
            sum[6] = 100.0 * (2.0 / 3.0 * sum[5]).sqrt() / tip;
            *f = sum.map(|v| v as f32);
        }
        let h = self.cell_m * b as f64;
        let [cx, cy, cz] = coarse;
        let mut x = String::with_capacity(n * 80);
        _ = writeln!(x, "<?xml version=\"1.0\"?>\n<VTKFile type=\"ImageData\" version=\"0.1\" byte_order=\"LittleEndian\">");
        _ = writeln!(x, "<ImageData WholeExtent=\"0 {cx} 0 {cy} 0 {cz}\" Origin=\"0 0 0\" Spacing=\"{h:e} {h:e} {h:e}\">\n<Piece Extent=\"0 {cx} 0 {cy} 0 {cz}\">\n<CellData>");
        _ = writeln!(x, "<DataArray type=\"Float32\" Name=\"velocity\" NumberOfComponents=\"3\" format=\"ascii\">");
        for f in &fields {
            _ = writeln!(x, "{:.4} {:.4} {:.4}", f[0], f[1], f[2]);
        }
        _ = writeln!(x, "</DataArray>");
        for (i, name) in [(3, "pressure_pa"), (4, "fluctuation_db"), (5, "turbulent_energy"), (6, "turbulence_percent_of_tip_speed"), (7, "vorticity_per_s"), (8, "q_criterion_per_s2")] {
            _ = writeln!(x, "<DataArray type=\"Float32\" Name=\"{name}\" format=\"ascii\">");
            for (n, f) in fields.iter().enumerate() {
                _ = write!(x, "{:.4e}{}", f[i], if n % 12 == 11 { '\n' } else { ' ' });
            }
            _ = writeln!(x, "\n</DataArray>");
        }
        _ = writeln!(x, "<DataArray type=\"UInt8\" Name=\"vtkGhostType\" format=\"ascii\">");
        for (n, g) in ghost.iter().enumerate() {
            _ = write!(x, "{g}{}", if n % 32 == 31 { '\n' } else { ' ' });
        }
        _ = writeln!(x, "\n</DataArray>\n</CellData>\n</Piece>\n</ImageData>\n</VTKFile>");
        std::fs::write(out.join("fan_fields.vti"), x)?;
        m.files.push("fan_fields.vti".into());
        Ok(())
    }
}

/// The pressure at `ear` in time, from the surface's pieces (`read(sample, piece)` gives pressure
/// and outward velocity), over the time in which sound of every piece has arrived. A record from
/// the start of the run (`first` = 0) had still air before it, so the ear's time then starts there
/// too.
#[cfg_attr(not(feature = "gpu"), allow(dead_code))]
#[allow(clippy::too_many_arguments)]
fn far_field(pieces: &[Piece], read: &dyn Fn(usize, usize) -> [f64; 2], first: usize, samples: usize, cell_area: f64, rho: f64, c: f64, fs: f64, ear: [f64; 3]) -> Vec<f64> {
    let reach = |p: &Piece| (0..3).map(|a| (ear[a] - p.centre[a]).powi(2)).sum::<f64>().sqrt();
    let nearest = pieces.iter().map(reach).fold(f64::MAX, f64::min);
    let farthest = pieces.iter().map(reach).fold(0.0, f64::max);
    let spread = ((farthest - nearest) / c * fs).ceil() as usize + 3;
    let lead = if first == 0 { (farthest / c * fs).floor() } else { 0.0 };
    let length = (samples - first + lead as usize).saturating_sub((spread + 3).max(lead as usize));
    if length == 0 {
        return Vec::new();
    }
    // What is differentiated in time, and what is not.
    let mut moving = vec![0.0; length];
    let mut near = vec![0.0; length];
    for (i, p) in pieces.iter().enumerate() {
        let r = reach(p);
        let cosine = (ear[p.axis] - p.centre[p.axis]) * p.out / r;
        let area = p.open as f64 * cell_area;
        // Sample n of the ear hears this piece as it was at n + shift.
        let shift = (farthest - r) / c * fs + 1.0 - lead;
        let whole = shift.floor();
        let t = shift - whole;
        let from = first as i64 + whole as i64;
        // Lagrange's cubic between the samples.
        let w = [-t * (t - 1.0) * (t - 2.0) / 6.0, (t + 1.0) * (t - 1.0) * (t - 2.0) / 2.0, -(t + 1.0) * t * (t - 2.0) / 2.0, (t + 1.0) * t * (t - 1.0) / 6.0];
        let mean = if first == 0 { 0.0 } else { (first..samples).map(|s| read(s, i)[0]).sum::<f64>() / (samples - first) as f64 };
        for n in 0..length {
            let (mut pressure, mut velocity) = (0.0, 0.0);
            for (k, w) in w.iter().enumerate() {
                let at = from + (n + k) as i64 - 1;
                let v = if at < 0 { [0.0; 2] } else { read(at as usize, i) };
                pressure += w * (v[0] - mean);
                velocity += w * v[1];
            }
            moving[n] += area * (rho * velocity / r + pressure * cosine / (c * r));
            near[n] += area * pressure * cosine / (r * r);
        }
    }
    let k = 1.0 / (4.0 * std::f64::consts::PI);
    (3..length.saturating_sub(3))
        .map(|n| {
            let d = |a: usize| moving[n + a] - moving[n - a];
            k * ((45.0 * d(1) - 9.0 * d(2) + d(3)) / 60.0 * fs + near[n])
        })
        .collect()
}

/// The level of the sine at `f` in `x` (dB), over a Hann window of the whole record.
#[cfg_attr(not(feature = "gpu"), allow(dead_code))]
fn tone_db(x: &[f64], fs: f64, f: f64) -> f64 {
    let n = x.len();
    let mean = x.iter().sum::<f64>() / n.max(1) as f64;
    let (mut re, mut im, mut total) = (0.0, 0.0, 0.0);
    for (i, v) in x.iter().enumerate() {
        let w = 0.5 - 0.5 * (std::f64::consts::TAU * i as f64 / n as f64).cos();
        let (s, c) = (std::f64::consts::TAU * f * i as f64 / fs).sin_cos();
        re += w * (v - mean) * c;
        im += w * (v - mean) * s;
        total += w;
    }
    let amplitude = 2.0 * re.hypot(im) / total.max(1e-30);
    10.0 * ((0.5 * amplitude * amplitude).max(1e-30) / 4e-10).log10()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A point source inside a box of patches is heard outside as it would be directly.
    #[test]
    fn the_surface_passes_a_monopole_on() {
        let (c, rho, fs, f) = (343.0, 1.204, 80_000.0, 2_000.0);
        let omega = std::f64::consts::TAU * f;
        let half = 0.04;
        let side = 0.004;
        let source = [0.011, -0.007, 0.004];
        let mut pieces = Vec::new();
        for axis in 0..3 {
            for out in [-1.0, 1.0] {
                for i in 0..20 {
                    for j in 0..20 {
                        let mut centre = [0.0; 3];
                        centre[axis] = out * half;
                        centre[(axis + 1) % 3] = -half + (i as f64 + 0.5) * side;
                        centre[(axis + 2) % 3] = -half + (j as f64 + 0.5) * side;
                        pieces.push(Piece { centre, axis, out, lo: [0; 3], size: [1; 3], open: 1 });
                    }
                }
            }
        }
        // p = A/r sin(ω(t − r/c)), u_r = p/(ρc) − A cos(…)/(ρ ω r²)
        let read = |s: usize, i: usize| {
            let p = &pieces[i];
            let d = [0, 1, 2].map(|a| p.centre[a] - source[a]);
            let r = d.iter().map(|v| v * v).sum::<f64>().sqrt();
            let phase = omega * (s as f64 / fs - r / c);
            let pressure = phase.sin() / r;
            let radial = pressure / (rho * c) - phase.cos() / (rho * omega * r * r);
            [pressure, radial * d[p.axis] * p.out / r]
        };
        let ear = [0.5, 0.3, -0.2];
        let x = far_field(&pieces, &read, 0, 4000, side * side, rho, c, fs, ear);
        let r = (0..3).map(|a| (ear[a] - source[a]).powi(2)).sum::<f64>().sqrt();
        let expected = 20.0 * (1.0 / r / 2f64.sqrt() / 20e-6).log10();
        let heard = tone_db(&x, fs, f);
        assert!((heard - expected).abs() < 0.1, "{heard} dB instead of {expected} dB");
    }
}
