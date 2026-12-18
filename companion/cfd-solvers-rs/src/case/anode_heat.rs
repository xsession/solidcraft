//! Heat in an X-ray tube's anode (`xray_anode_heat_v1`): how hot the focal spot, the anode and the
//! housing get over a list of exposures, how much heat the anode holds, and what power the tube
//! takes for how long.
//!
//! Almost all of the electrons' power turns into heat where they land: X-rays take
//! `1.1e-9 Z U` of it (about 1 % for tungsten at 120 kV). Three scales carry it away:
//!
//! - under the beam, a place of a turning anode's track is heated for the time the spot takes to
//!   pass it, some microseconds. Its rise is that of a surface heated by a steady flux,
//!   `2 q sqrt(t / (pi k rho c))`, the flux being the spot's less the track's mean;
//! - the track's mean flux spreads into the disc. The disc is solved in its cross-section (radius
//!   and depth, the same all the way round) by finite volumes and implicit steps, with layers of
//!   different metals, a fine mesh under the track, and radiation `e sigma (T^4 - Th^4)` from its
//!   faces to the housing. A fixed anode is the same disc with the spot at its centre, which the
//!   solution then holds itself;
//! - the housing with its oil is one temperature: it takes what the anode radiates and what the
//!   bearing conducts, and gives it to the room through its cooler.
//!
//! The rating chart is the power the cold tube takes for each time before the focal spot or the
//! anode passes its limit. It leaves radiation out, which matters little within 100 s and errs on
//! the safe side.
//!
//! Assumptions to know: the metals' conductivity and heat capacity are fixed, taken near 1000 °C
//! (copper near 300 °C); the disc is flat, without its bevel; the limits are defaults to replace
//! with the tube's own; electrons scattered back from the spot take `backscatter_part` of the
//! power with them and are not followed to where they land.
use super::RunManifest;
use crate::{require, Result};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::{f64::consts::PI, path::Path};

/// Stefan-Boltzmann, W/(m² K⁴).
pub const SIGMA: f64 = 5.670_374_419e-8;
const KELVIN: f64 = 273.15;
pub const MAX_LAYERS: usize = 8;
pub const MAX_EXPOSURES: usize = 32;
/// Exposures and pauses of all repeats together.
pub const MAX_PHASES: usize = 2000;
pub const MAX_CELLS: usize = 160;
const MAX_SERIES: usize = 1200;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Material {
    Tungsten,
    Molybdenum,
    Graphite,
    Copper,
}

impl Material {
    /// Conductivity W/(m K), density kg/m³, specific heat J/(kg K) and atomic number. Tungsten,
    /// molybdenum (TZM) and graphite near 1000 °C, copper near 300 °C.
    pub fn properties(self) -> (f64, f64, f64, f64) {
        match self {
            Material::Tungsten => (118.0, 19_300.0, 150.0, 74.0),
            Material::Molybdenum => (105.0, 10_200.0, 300.0, 42.0),
            Material::Graphite => (80.0, 1_800.0, 1_700.0, 6.0),
            Material::Copper => (380.0, 8_960.0, 410.0, 29.0),
        }
    }
}

/// A layer of the anode, from the side the electrons hit.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Layer {
    pub material: Material,
    pub thickness_m: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub conductivity_w_per_m_k: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub density_kg_per_m3: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub specific_heat_j_per_kg_k: Option<f64>,
}

impl Layer {
    /// Conductivity and heat capacity of a cubic metre.
    fn thermal(&self) -> (f64, f64) {
        let (k, rho, c, _) = self.material.properties();
        (self.conductivity_w_per_m_k.unwrap_or(k), self.density_kg_per_m3.unwrap_or(rho) * self.specific_heat_j_per_kg_k.unwrap_or(c))
    }
}

fn emissivity() -> f64 {
    0.3
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Anode {
    pub diameter_m: f64,
    /// The hole of the shaft; 0: none.
    #[serde(default)]
    pub bore_diameter_m: f64,
    /// The circle the focal spot runs on; 0 with `rotation_hz` 0: a fixed anode, the spot at its
    /// centre.
    #[serde(default)]
    pub track_diameter_m: f64,
    /// Turns a second (9000 rpm is 150).
    #[serde(default)]
    pub rotation_hz: f64,
    /// Between the anode's face and the X-ray beam's middle.
    pub angle_deg: f64,
    pub layers: Vec<Layer>,
    #[serde(default = "emissivity")]
    pub emissivity_top: f64,
    #[serde(default = "emissivity")]
    pub emissivity_bottom: f64,
    #[serde(default = "emissivity")]
    pub emissivity_rim: f64,
    /// Absent: the room's temperature.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start_c: Option<f64>,
}

/// The tube's housing with its oil, as one temperature.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Housing {
    pub heat_capacity_j_per_k: f64,
    /// What its cooler gives the room for each kelvin above it.
    pub cooling_w_per_k: f64,
    /// What the bearing conducts from the anode for each kelvin between them.
    #[serde(default)]
    pub bearing_w_per_k: f64,
    /// Absent: the room's temperature.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start_c: Option<f64>,
}

fn track_limit() -> f64 {
    2600.0
}
fn anode_limit() -> f64 {
    1300.0
}
fn housing_limit() -> f64 {
    80.0
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Limits {
    /// The focal spot's.
    #[serde(default = "track_limit")]
    pub track_c: f64,
    /// The anode's mean.
    #[serde(default = "anode_limit")]
    pub anode_c: f64,
    #[serde(default = "housing_limit")]
    pub housing_c: f64,
}

impl Default for Limits {
    fn default() -> Self {
        Self { track_c: track_limit(), anode_c: anode_limit(), housing_c: housing_limit() }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Exposure {
    pub name: String,
    pub kv: f64,
    pub ma: f64,
    pub seconds: f64,
    /// The time after it without the beam.
    #[serde(default)]
    pub pause_s: f64,
}

fn room() -> f64 {
    25.0
}
fn once() -> usize {
    1
}
fn cells() -> [usize; 2] {
    [48, 28]
}
fn rating() -> Vec<f64> {
    vec![0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0]
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AnodeHeat {
    pub anode: Anode,
    /// The focal spot as the beam shows it: its width along the track and its length.
    pub focal_spot_m: [f64; 2],
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub housing: Option<Housing>,
    #[serde(default = "room")]
    pub ambient_c: f64,
    #[serde(default)]
    pub limits: Limits,
    pub exposures: Vec<Exposure>,
    /// How often the list of exposures is gone through.
    #[serde(default = "once")]
    pub repeats: usize,
    /// Time followed after the last exposure.
    #[serde(default)]
    pub cooldown_s: f64,
    /// The part of the power that electrons scattered back take from the spot.
    #[serde(default)]
    pub backscatter_part: f64,
    /// Cells along the radius and through the thickness.
    #[serde(default = "cells")]
    pub cells: [usize; 2],
    /// The times of the rating chart; empty: none.
    #[serde(default = "rating")]
    pub rating_s: Vec<f64>,
}

/// The rise of a place of the track while the spot passes it, K, and the time that takes, s.
/// `length_m` is the spot's on the anode's face.
pub fn flash_rise(heat_w: f64, width_m: f64, length_m: f64, track_diameter_m: f64, rotation_hz: f64, k: f64, rho_c: f64) -> (f64, f64) {
    let round = PI * track_diameter_m;
    let dwell = width_m / (round * rotation_hz);
    let flux = heat_w / (width_m * length_m) - heat_w / (round * length_m);
    (2.0 * flux * (dwell / (PI * k * rho_c)).sqrt(), dwell)
}

/// The part of the electrons' power that leaves as X-rays.
pub fn xray_part(atomic_number: f64, kv: f64) -> f64 {
    1.1e-9 * atomic_number * kv * 1000.0
}

/// Faces from `from` to `to` in `n` cells, the first `first` wide and the rest growing evenly;
/// even cells where those are no wider than `first`.
fn graded(from: f64, to: f64, n: usize, first: f64) -> Vec<f64> {
    let length = (to - from).abs();
    let n = n.max(1);
    let sign = if to >= from { 1.0 } else { -1.0 };
    if length / n as f64 <= first || n == 1 {
        return (0..=n).map(|i| from + sign * length * i as f64 / n as f64).collect();
    }
    let sum = |q: f64| first * (q.powi(n as i32) - 1.0) / (q - 1.0);
    let (mut low, mut high) = (1.0 + 1e-9, 2.0);
    while sum(high) < length {
        high *= 2.0;
    }
    for _ in 0..80 {
        let mid = 0.5 * (low + high);
        if sum(mid) < length {
            low = mid;
        } else {
            high = mid;
        }
    }
    let q = 0.5 * (low + high);
    let mut faces = vec![from];
    let mut step = first;
    for _ in 0..n {
        faces.push(faces[faces.len() - 1] + sign * step);
        step *= q;
    }
    faces[n] = to;
    faces
}

/// The disc's cross-section in cells, kelvin inside.
struct Disc {
    nr: usize,
    nz: usize,
    r: Vec<f64>,
    z: Vec<f64>,
    /// Conductivity of each depth's cells.
    k: Vec<f64>,
    cap: Vec<f64>,
    /// Conductance to the next cell outwards, and to the next one down.
    gr: Vec<f64>,
    gz: Vec<f64>,
    /// For each cell the area that radiates, times its emissivity and sigma.
    radiates: Vec<f64>,
    /// For each cell its share of the bearing's conductance.
    bearing: Vec<f64>,
    /// For each top cell its share of the heat.
    source: Vec<f64>,
    top_area: Vec<f64>,
    t: Vec<f64>,
}

impl Disc {
    fn new(case: &AnodeHeat, start_k: f64) -> Self {
        let a = &case.anode;
        let (inner, outer) = (0.5 * a.bore_diameter_m, 0.5 * a.diameter_m);
        let (from, to) = case.heated();
        let [cells_r, cells_z] = case.cells;
        // Radius: even cells under the beam, growing away from it.
        let under = (cells_r / 4).max(4);
        let rest = cells_r.saturating_sub(under).max(2);
        let size = (to - from) / under as f64;
        let (left, right) = (from - inner, outer - to);
        let share = |part: f64| if part <= 1e-12 { 0 } else { ((rest as f64 * part / (left + right)).round() as usize).max(2) };
        let mut r = Vec::new();
        if share(left) > 0 {
            let mut faces = graded(from, inner, share(left), size);
            faces.reverse();
            r.extend(faces);
            r.pop();
        }
        r.extend((0..=under).map(|i| from + size * i as f64));
        if share(right) > 0 {
            r.pop();
            r.extend(graded(to, outer, share(right), size));
        }
        // Depth: each layer its share of the cells, the first one fine at the heated face.
        let thick: f64 = a.layers.iter().map(|l| l.thickness_m).sum();
        let (mut z, mut k, mut rho_c) = (vec![0.0], Vec::new(), Vec::new());
        for (at, layer) in a.layers.iter().enumerate() {
            let n = ((cells_z as f64 * layer.thickness_m / thick).round() as usize).max(3);
            let top = z[z.len() - 1];
            let faces = if at == 0 {
                graded(top, top + layer.thickness_m, n.max(8), 2e-5)
            } else {
                let before = z[z.len() - 1] - z[z.len() - 2];
                graded(top, top + layer.thickness_m, n, before)
            };
            let (conductivity, heat) = layer.thermal();
            k.extend(std::iter::repeat_n(conductivity, faces.len() - 1));
            rho_c.extend(std::iter::repeat_n(heat, faces.len() - 1));
            z.extend(&faces[1..]);
        }
        let (nr, nz) = (r.len() - 1, z.len() - 1);
        let area: Vec<f64> = (0..nr).map(|i| PI * (r[i + 1] * r[i + 1] - r[i] * r[i])).collect();
        let ring = |i: usize| area[i];
        let mut d = Disc {
            nr,
            nz,
            cap: vec![0.0; nr * nz],
            gr: vec![0.0; nr * nz],
            gz: vec![0.0; nr * nz],
            radiates: vec![0.0; nr * nz],
            bearing: vec![0.0; nr * nz],
            source: vec![0.0; nr],
            top_area: area.clone(),
            t: vec![start_k; nr * nz],
            r,
            z,
            k,
        };
        for i in 0..nr {
            for j in 0..nz {
                let dz = d.z[j + 1] - d.z[j];
                let at = i * nz + j;
                d.cap[at] = rho_c[j] * ring(i) * dz;
                if i + 1 < nr {
                    let apart = 0.5 * (d.r[i + 2] - d.r[i]);
                    d.gr[at] = d.k[j] * 2.0 * PI * d.r[i + 1] * dz / apart;
                }
                if j + 1 < nz {
                    let below = d.z[j + 2] - d.z[j + 1];
                    d.gz[at] = ring(i) / (0.5 * dz / d.k[j] + 0.5 * below / d.k[j + 1]);
                }
                if j == 0 {
                    d.radiates[at] += SIGMA * a.emissivity_top * ring(i);
                }
                if j + 1 == nz {
                    d.radiates[at] += SIGMA * a.emissivity_bottom * ring(i);
                }
                if i + 1 == nr {
                    d.radiates[at] += SIGMA * a.emissivity_rim * 2.0 * PI * outer * dz;
                }
            }
            let overlap = (d.r[i + 1].min(to) - d.r[i].max(from)).max(0.0);
            let lies = overlap / (d.r[i + 1] - d.r[i]);
            d.source[i] = lies * ring(i);
        }
        let heated: f64 = d.source.iter().sum();
        d.source.iter_mut().for_each(|s| *s /= heated);
        // The bearing holds the bore, or without one the inner fifth of the back.
        if let Some(h) = case.housing.as_ref().filter(|h| h.bearing_w_per_k > 0.0) {
            if inner > 0.0 {
                for j in 0..nz {
                    d.bearing[j] = h.bearing_w_per_k * (d.z[j + 1] - d.z[j]) / thick;
                }
            } else {
                let held: Vec<usize> = (0..nr).filter(|i| d.r[i + 1] <= 0.2 * outer || *i == 0).collect();
                let area: f64 = held.iter().map(|i| d.top_area[*i]).sum();
                for i in held {
                    d.bearing[i * nz + nz - 1] = h.bearing_w_per_k * d.top_area[i] / area;
                }
            }
        }
        d
    }

    /// One implicit step with `heat_w` on the track; gives the power that went to the housing.
    fn step(&mut self, dt: f64, heat_w: f64, housing_k: f64, radiation: bool) -> Result<f64> {
        let n = self.nr * self.nz;
        let (mut diag, mut rhs) = (vec![0.0; n], vec![0.0; n]);
        // Radiation as its tangent at the old temperature: `given` is its part that does not
        // depend on the new one.
        let mut given = vec![0.0; n];
        let mut slope = vec![0.0; n];
        for at in 0..n {
            let (i, j) = (at / self.nz, at % self.nz);
            let mut d = self.cap[at] / dt + self.gr[at] + self.gz[at];
            if i > 0 {
                d += self.gr[at - self.nz];
            }
            if j > 0 {
                d += self.gz[at - 1];
            }
            let old = self.t[at];
            let mut b = self.cap[at] / dt * old;
            if j == 0 {
                b += heat_w * self.source[i];
            }
            if radiation && self.radiates[at] > 0.0 {
                slope[at] = 4.0 * self.radiates[at] * old.powi(3);
                given[at] = self.radiates[at] * (old.powi(4) - housing_k.powi(4)) - slope[at] * old;
            }
            d += slope[at] + self.bearing[at];
            b += self.bearing[at] * housing_k - given[at];
            diag[at] = d;
            rhs[at] = b;
        }
        self.solve(&diag, &rhs)?;
        Ok((0..n).map(|at| given[at] + slope[at] * self.t[at] + self.bearing[at] * (self.t[at] - housing_k)).sum())
    }

    fn apply(&self, diag: &[f64], x: &[f64], y: &mut [f64]) {
        let nz = self.nz;
        for at in 0..x.len() {
            let (i, j) = (at / nz, at % nz);
            let mut v = diag[at] * x[at];
            if i + 1 < self.nr {
                v -= self.gr[at] * x[at + nz];
            }
            if i > 0 {
                v -= self.gr[at - nz] * x[at - nz];
            }
            if j + 1 < nz {
                v -= self.gz[at] * x[at + 1];
            }
            if j > 0 {
                v -= self.gz[at - 1] * x[at - 1];
            }
            y[at] = v;
        }
    }

    /// Conjugate gradients from the old temperatures, each row scaled by its diagonal.
    fn solve(&mut self, diag: &[f64], rhs: &[f64]) -> Result<()> {
        let n = rhs.len();
        let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
        let mut x = self.t.clone();
        let mut work = vec![0.0; n];
        self.apply(diag, &x, &mut work);
        let mut res: Vec<f64> = rhs.iter().zip(&work).map(|(b, a)| b - a).collect();
        let size = dot(rhs, rhs).sqrt().max(f64::MIN_POSITIVE);
        let mut z: Vec<f64> = res.iter().zip(diag).map(|(r, d)| r / d).collect();
        let mut p = z.clone();
        let mut rz = dot(&res, &z);
        let mut left = 20 * n + 200;
        while dot(&res, &res).sqrt() > 1e-11 * size {
            require(left > 0, "the anode's temperatures did not settle in a step")?;
            left -= 1;
            self.apply(diag, &p, &mut work);
            let alpha = rz / dot(&p, &work);
            for at in 0..n {
                x[at] += alpha * p[at];
                res[at] -= alpha * work[at];
                z[at] = res[at] / diag[at];
            }
            let next = dot(&res, &z);
            let beta = next / rz;
            rz = next;
            for at in 0..n {
                p[at] = z[at] + beta * p[at];
            }
        }
        require(x.iter().all(|v| v.is_finite()), "the anode's temperatures left the numbers")?;
        self.t = x;
        Ok(())
    }

    /// The hottest of the heated face while `heat_w` lands on it, K.
    fn track(&self, heat_w: f64) -> f64 {
        let half = 0.5 * (self.z[1] - self.z[0]);
        (0..self.nr)
            .filter(|i| self.source[*i] > 0.0)
            .map(|i| self.t[i * self.nz] + heat_w * self.source[i] / self.top_area[i] * half / self.k[0])
            .fold(f64::MIN, f64::max)
    }

    fn heat_capacity(&self) -> f64 {
        self.cap.iter().sum()
    }

    fn mean(&self) -> f64 {
        self.cap.iter().zip(&self.t).map(|(c, t)| c * t).sum::<f64>() / self.heat_capacity()
    }
}

/// A stretch of the run with one power.
struct Phase {
    heat_w: f64,
    seconds: f64,
    /// The exposure and the repeat it belongs to; none: the cooldown.
    of: Option<(usize, usize)>,
    beam: bool,
}

impl AnodeHeat {
    /// The spot's length on the anode's face.
    fn length(&self) -> f64 {
        self.focal_spot_m[1] / self.anode.angle_deg.to_radians().sin()
    }

    fn turns(&self) -> bool {
        self.anode.rotation_hz > 0.0
    }

    /// The radii between which the heat lands: the track, or a fixed spot's circle of the same area.
    fn heated(&self) -> (f64, f64) {
        if self.turns() {
            let middle = 0.5 * self.anode.track_diameter_m;
            (middle - 0.5 * self.length(), middle + 0.5 * self.length())
        } else {
            (0.0, (self.focal_spot_m[0] * self.length() / PI).sqrt())
        }
    }

    /// The part of an exposure's electrical power that heats the anode.
    fn heat_part(&self, kv: f64) -> f64 {
        let z = self.anode.layers.first().map_or(74.0, |l| l.material.properties().3);
        1.0 - xray_part(z, kv) - self.backscatter_part
    }

    pub fn validate(&self) -> Result<()> {
        let within = |v: f64, low: f64, high: f64| v.is_finite() && (low..=high).contains(&v);
        let a = &self.anode;
        require(within(a.diameter_m, 1e-3, 1.0), "an anode of 1 mm to 1 m across")?;
        require(within(a.angle_deg, 1.0, 89.0), "an anode angle of 1 to 89 degrees")?;
        require((1..=MAX_LAYERS).contains(&a.layers.len()), format!("1 to {MAX_LAYERS} layers"))?;
        for l in &a.layers {
            require(within(l.thickness_m, 1e-5, 0.5), "layers of 10 µm to 0.5 m")?;
            let (k, heat) = l.thermal();
            require(within(k, 0.01, 1e4) && within(heat, 1e3, 1e8), "a layer's conductivity, density and specific heat are above 0")?;
        }
        require(a.layers[0].thickness_m >= 1e-4, "the layer the electrons hit is at least 0.1 mm thick")?;
        for e in [a.emissivity_top, a.emissivity_bottom, a.emissivity_rim] {
            require(within(e, 0.0, 1.0), "emissivities of 0 to 1")?;
        }
        require(within(self.focal_spot_m[0], 1e-5, 0.05) && within(self.focal_spot_m[1], 1e-5, 0.05), "a focal spot of 10 µm to 50 mm")?;
        require(
            within(a.rotation_hz, 0.0, 1000.0) && within(a.bore_diameter_m, 0.0, 0.9 * a.diameter_m),
            "a rotation of 0 to 1000 turns a second and a bore inside the anode",
        )?;
        require((a.rotation_hz > 0.0) == (a.track_diameter_m > 0.0), "a turning anode has a track and a rotation, a fixed one neither")?;
        let (from, to) = self.heated();
        if self.turns() {
            require(
                from >= 0.5 * a.bore_diameter_m - 1e-9 && to <= 0.5 * a.diameter_m + 1e-9 && from > 0.0,
                "the track with the spot's length lies on the anode, between its bore and its rim",
            )?;
            require(self.focal_spot_m[0] < 0.5 * PI * a.track_diameter_m, "the spot is narrower than half the track's round")?;
        } else {
            require(a.bore_diameter_m == 0.0 && to <= 0.5 * a.diameter_m, "a fixed anode has no bore and holds the spot")?;
        }
        require(within(self.ambient_c, -100.0, 200.0), "a room of -100 to 200 °C")?;
        let start = |v: Option<f64>| v.is_none_or(|v| within(v, -100.0, 3000.0));
        require(start(a.start_c) && start(self.housing.as_ref().and_then(|h| h.start_c)), "starting temperatures of -100 to 3000 °C")?;
        if let Some(h) = &self.housing {
            require(
                within(h.heat_capacity_j_per_k, 1.0, 1e9) && within(h.cooling_w_per_k, 0.0, 1e6) && within(h.bearing_w_per_k, 0.0, 1e5),
                "a housing's heat capacity above 0, its cooling and bearing at least 0",
            )?;
        }
        let l = &self.limits;
        require(
            within(l.track_c, 100.0, 4000.0) && within(l.anode_c, 50.0, 4000.0) && within(l.housing_c, 30.0, 1000.0),
            "limits within 30 to 4000 °C",
        )?;
        require((1..=MAX_EXPOSURES).contains(&self.exposures.len()), format!("1 to {MAX_EXPOSURES} exposures"))?;
        for e in &self.exposures {
            let n = &e.name;
            require(within(e.kv, 5.0, 600.0) && within(e.ma, 1e-3, 5000.0), format!("exposure {n}: 5 to 600 kV and 0.001 to 5000 mA"))?;
            require(
                within(e.seconds, 1e-4, 36_000.0) && within(e.pause_s, 0.0, 86_400.0),
                format!("exposure {n}: 0.0001 s to 10 h, a pause up to a day"),
            )?;
            require(self.heat_part(e.kv) > 0.1, format!("exposure {n}: X-rays and scattered electrons take nearly all its power"))?;
        }
        require(
            self.repeats >= 1 && self.repeats * self.exposures.len() * 2 <= MAX_PHASES,
            format!("at most {MAX_PHASES} exposures and pauses in all"),
        )?;
        require(within(self.cooldown_s, 0.0, 86_400.0), "a cooldown of at most a day")?;
        require(within(self.backscatter_part, 0.0, 0.6), "scattered electrons take 0 to 0.6 of the power")?;
        require(self.cells.iter().all(|c| (8..=MAX_CELLS).contains(c)), format!("8 to {MAX_CELLS} cells each way"))?;
        require(self.rating_s.len() <= 32 && self.rating_s.iter().all(|t| within(*t, 1e-3, 3600.0)), "up to 32 rating times of 0.001 s to an hour")
    }

    fn phases(&self) -> Vec<Phase> {
        let mut out = Vec::new();
        for repeat in 0..self.repeats {
            for (at, e) in self.exposures.iter().enumerate() {
                let heat_w = e.kv * e.ma * self.heat_part(e.kv);
                out.push(Phase { heat_w, seconds: e.seconds, of: Some((at, repeat)), beam: true });
                if e.pause_s > 0.0 {
                    out.push(Phase { heat_w: 0.0, seconds: e.pause_s, of: Some((at, repeat)), beam: false });
                }
            }
        }
        if self.cooldown_s > 0.0 {
            out.push(Phase { heat_w: 0.0, seconds: self.cooldown_s, of: None, beam: false });
        }
        out
    }

    /// A place's rise while the spot passes, for each watt of heat; 0 for a fixed anode.
    fn flash_per_watt(&self) -> (f64, f64) {
        if !self.turns() {
            return (0.0, 0.0);
        }
        let (k, rho_c) = self.anode.layers[0].thermal();
        flash_rise(1.0, self.focal_spot_m[0], self.length(), self.anode.track_diameter_m, self.anode.rotation_hz, k, rho_c)
    }

    /// The power the cold tube takes for each of the chart's times.
    fn rating(&self, start_k: f64) -> Result<Vec<Value>> {
        let mut times = self.rating_s.clone();
        times.sort_by(f64::total_cmp);
        times.dedup();
        let mut disc = Disc::new(self, start_k);
        let flash = self.flash_per_watt().0;
        let kv = self.exposures.iter().map(|e| e.kv).fold(0.0, f64::max);
        let (mut now, mut out) = (0.0, Vec::new());
        // A watt would drown in rounding beside the start's hundreds of kelvin.
        let probe = 1e4;
        for t in times {
            march(t - now, true, |dt| disc.step(dt, probe, start_k, false).map(|_| 0.0))?;
            now = t;
            let track = (disc.track(probe) - start_k) / probe + flash;
            let mean = (disc.mean() - start_k) / probe;
            let by_track = (self.limits.track_c + KELVIN - start_k) / track;
            let by_anode = (self.limits.anode_c + KELVIN - start_k) / mean;
            let heat = by_track.min(by_anode).max(0.0);
            out.push(json!({
                "seconds": t,
                "power_w": heat / self.heat_part(kv),
                "limited_by": if by_track <= by_anode { "track" } else { "anode" },
            }));
        }
        Ok(out)
    }

    pub fn solve(&self) -> Result<Value> {
        self.validate()?;
        let room = self.ambient_c + KELVIN;
        let start = self.anode.start_c.map_or(room, |c| c + KELVIN);
        let mut disc = Disc::new(self, start);
        let mut housing = self.housing.as_ref().and_then(|h| h.start_c).map_or(room, |c| c + KELVIN);
        let (flash, dwell) = self.flash_per_watt();
        let limits = [("track", self.limits.track_c), ("anode", self.limits.anode_c), ("housing", self.limits.housing_c)];
        let mut passed: [Option<Value>; 3] = [None, None, None];
        // Each step: time, focal spot, track, anode's mean, housing, heat held.
        let mut series: Vec<[f64; 6]> = Vec::new();
        let capacity = disc.heat_capacity();
        let held = |d: &Disc| capacity * (d.mean() - room);
        series.push([0.0, start - KELVIN, start - KELVIN, start - KELVIN, housing - KELVIN, held(&disc)]);
        let mut peaks = vec![(f64::MIN, f64::MIN); self.exposures.len()];
        let mut hottest = (f64::MIN, 0.0, disc.t.clone());
        let mut now = 0.0;
        let mut cooling: Option<(f64, f64)> = None;
        let mut half = None;
        for phase in self.phases() {
            if phase.of.is_none() {
                cooling = Some((now, held(&disc)));
            }
            let begun = now;
            march(phase.seconds, phase.beam, |dt| {
                let before_k = disc.mean();
                let to_housing = disc.step(dt, phase.heat_w, housing, true)?;
                if let Some(h) = &self.housing {
                    housing = (h.heat_capacity_j_per_k / dt * housing + to_housing + h.cooling_w_per_k * room)
                        / (h.heat_capacity_j_per_k / dt + h.cooling_w_per_k);
                }
                now += dt;
                let track = if phase.beam { disc.track(phase.heat_w) } else { disc.track(0.0) };
                let focal = track + flash * phase.heat_w;
                let row = [now, focal - KELVIN, track - KELVIN, disc.mean() - KELVIN, housing - KELVIN, held(&disc)];
                if let Some((at, repeat)) = phase.of {
                    if phase.beam {
                        peaks[at] = (peaks[at].0.max(row[1]), peaks[at].1.max(row[2]));
                    }
                    for (slot, (what, limit)) in passed.iter_mut().zip(limits) {
                        let value = match what {
                            "track" => row[1],
                            "anode" => row[3],
                            _ => row[4],
                        };
                        if slot.is_none() && value > limit {
                            *slot = Some(json!({"limit": what, "at_s": now, "exposure": self.exposures[at].name, "repeat": repeat + 1}));
                        }
                    }
                }
                if row[1] > hottest.0 {
                    hottest = (row[1], now, disc.t.clone());
                }
                if let Some((from, heat)) = cooling.filter(|_| half.is_none()) {
                    // Between two steps the heat is taken to fall evenly.
                    let before = series[series.len() - 1];
                    if row[5] <= 0.5 * heat && before[5] > row[5] {
                        let part = ((before[5] - 0.5 * heat) / (before[5] - row[5])).clamp(0.0, 1.0);
                        half = Some(before[0] + part * (now - before[0]) - from);
                    }
                }
                series.push(row);
                Ok((disc.mean() - before_k).abs())
            })?;
            now = begun + phase.seconds;
        }
        // Long runs keep, of each stretch of steps, the one with the hottest spot.
        let every = series.len().div_ceil(MAX_SERIES);
        let mut kept: Vec<[f64; 6]> = series.chunks(every).filter_map(|c| c.iter().copied().max_by(|a, b| a[1].total_cmp(&b[1]))).collect();
        if let Some(last) = series.last().filter(|last| kept.last().is_some_and(|k| k[0] < last[0])) {
            kept.push(*last);
        }
        let column = |at: usize| kept.iter().map(|row| row[at]).collect::<Vec<_>>();
        let peak = |at: usize| series.iter().map(|row| row[at]).fold(f64::MIN, f64::max);
        let exposures: Vec<Value> = self
            .exposures
            .iter()
            .zip(&peaks)
            .map(|(e, (focal, track))| {
                let heat = e.kv * e.ma * self.heat_part(e.kv);
                json!({
                    "name": e.name,
                    "power_w": e.kv * e.ma,
                    "heat_w": heat,
                    "x_ray_part": 1.0 - self.heat_part(e.kv) - self.backscatter_part,
                    "flash_rise_k": flash * heat,
                    "focal_peak_c": focal,
                    "track_peak_c": track,
                })
            })
            .collect();
        let to_limit = capacity * (self.limits.anode_c - self.ambient_c);
        let stored = peak(5);
        let section: Vec<Vec<f64>> = (0..disc.nz).map(|j| (0..disc.nr).map(|i| hottest.2[i * disc.nz + j] - KELVIN).collect()).collect();
        Ok(json!({
            "times_s": column(0),
            "focal_c": column(1),
            "track_c": column(2),
            "anode_c": column(3),
            "housing_c": column(4),
            "stored_j": column(5),
            "exposures": exposures,
            "hottest_focal_c": peak(1),
            "hottest_focal_s": hottest.1,
            "hottest_anode_c": peak(3),
            "hottest_housing_c": peak(4),
            "limits": {"track_c": self.limits.track_c, "anode_c": self.limits.anode_c, "housing_c": self.limits.housing_c},
            "passed": passed.into_iter().flatten().collect::<Vec<_>>(),
            "heat_capacity_j_per_k": capacity,
            "heat_to_limit_j": to_limit,
            "heat_to_limit_hu": to_limit * 1.35,
            "stored_peak_j": stored,
            "stored_peak_part": stored / to_limit,
            "dwell_s": dwell,
            "cooldown_half_s": half,
            "rating": self.rating(start)?,
            "section": {"at_s": hottest.1, "r_m": disc.r, "z_m": disc.z, "temperature_c": section},
            "notes": self.notes(),
        }))
    }

    fn notes(&self) -> Vec<String> {
        let mut notes = vec![
            "The metals' conductivity and heat capacity are fixed, near 1000 °C (copper near 300 °C); the disc is flat, without its bevel."
                .to_string(),
            "The limits are defaults unless you set them: take the focal spot's, the anode's and the housing's from the tube's data sheet."
                .to_string(),
        ];
        if self.turns() {
            notes.push("The focal spot is the track's temperature and the rise of a place while the spot passes it; what is left of that rise a turn later is in the track's.".into());
        }
        if !self.rating_s.is_empty() {
            notes.push("The rating chart starts from the anode's starting temperature and leaves radiation out, which errs on the safe side.".into());
        }
        if self.backscatter_part > 0.0 {
            notes.push("Electrons scattered back take their part of the power from the spot and are not followed to where they land.".into());
        }
        if self.housing.is_none() {
            notes.push("No housing is given: the anode radiates to walls at the room's temperature.".into());
        }
        notes
    }

    pub(super) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        let report = self.solve()?;
        std::fs::write(out.join("anode_report.json"), serde_json::to_vec_pretty(&report)?)?;
        m.files.push("anode_report.json".into());
        for (name, key) in [("focal_peak_c", "hottest_focal_c"), ("anode_peak_c", "hottest_anode_c"), ("stored_peak_j", "stored_peak_j")] {
            if let Some(v) = report.get(key).and_then(Value::as_f64) {
                m.metrics.insert(name.into(), v);
            }
        }
        Ok(())
    }
}

/// Goes through `seconds` in steps that start short and grow, calling `step` with each. `step`
/// gives how far the anode's mean temperature moved, in kelvin: steps stay short while it moves
/// fast, as a white-hot disc does by radiation.
fn march(seconds: f64, beam: bool, mut step: impl FnMut(f64) -> Result<f64>) -> Result<()> {
    if seconds <= 0.0 {
        return Ok(());
    }
    let (first, most) = if beam { ((seconds / 50.0).min(1e-3), seconds / 25.0) } else { ((seconds / 200.0).min(0.05), seconds / 40.0) };
    let (mut left, mut dt) = (seconds, first);
    while left > 1e-12 * seconds {
        // A sliver left over is taken with the last step.
        let now = if left - dt < 0.01 * dt { left } else { dt };
        let moved = step(now)?;
        left -= now;
        let grow = if moved > 0.0 { (4.0 / moved).clamp(0.5, 1.25) } else { 1.25 };
        dt = (now * grow).min(most);
    }
    Ok(())
}
