//! Antennas, microstrip and radiated emissions around solid bodies (`antenna_fdtd3d_v1`).
//!
//! Maxwell's equations on a staggered (Yee) grid whose lines follow the bodies: planes at flat
//! faces, finer cells at the edges of thin metal and across thin dielectric layers, coarser ones
//! in the open. Bodies are closed triangle surfaces (see `bodies`), each a conductor (no field
//! inside) or a dielectric with loss. A conductor thinner than `sheet_m` along one axis, such as
//! a board's copper, is a sheet without thickness on the nearest grid plane; one thin along two
//! axes, such as a via, is a wire along the third. The open space ends in absorbing layers
//! (convolutional perfectly matched layers).
//!
//! A port is a voltage source with a resistance in a gap between two points on one grid axis.
//! Each excited port sends one pulse; the voltages it makes at every port give the scattering
//! parameters, referred to the ports' resistances. The fields on a closed surface around the
//! bodies, carried to infinity, give gain, directivity, efficiency and the field strength at a
//! distance; the fields in the bodies give the heat made in each. Losses of the metal are found
//! from the field along its surface afterwards and do not act back on the field.
//!
//! What it is not: a curved or tilted surface is a staircase, metal has no thickness as a sheet,
//! and materials do not change with frequency (loss is set at the middle of the band).
use super::{bodies::SurfaceBody, RunManifest};
use crate::{require, Complex64, Result};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::{collections::BTreeMap, fmt::Write as _, path::Path};

/// The most cells, absorbing layers included.
pub const MAX_CELLS: usize = 4_000_000;
pub const MAX_STEPS: usize = 400_000;
/// The most cell updates of a run (cells times steps times excited ports).
pub const MAX_CELL_STEPS: f64 = 1.0e11;
pub const MAX_PORTS: usize = 8;
pub const MAX_PROBES: usize = 32;
pub const MAX_FIELD_FREQUENCIES: usize = 4;
pub const MAX_EMISSION_POINTS: usize = 61;
/// Cells of each absorbing layer.
const LAYER: usize = 8;
/// Growth of the cell size per unit of length away from a fine place.
const GROWTH: f64 = 0.3;
const C0: f64 = 299_792_458.0;
const MU0: f64 = 1.256_637_062_12e-6;
const EPS0: f64 = 8.854_187_812_8e-12;
const ETA0: f64 = 376.730_313_668;
const NONE: usize = usize::MAX;

fn copper() -> f64 {
    5.8e7
}
fn one() -> f64 {
    1.0
}
fn fifty() -> f64 {
    50.0
}
fn yes() -> bool {
    true
}
fn default_points() -> usize {
    201
}
fn default_cells() -> f64 {
    18.0
}
fn default_settle() -> f64 {
    40.0
}
fn default_emission() -> usize {
    21
}
fn default_distance() -> f64 {
    3.0
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum EmMaterial {
    Conductor {
        #[serde(default = "copper")]
        conductivity_s_per_m: f64,
    },
    Dielectric {
        relative_permittivity: f64,
        #[serde(default)]
        loss_tangent: f64,
        #[serde(default)]
        conductivity_s_per_m: f64,
    },
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AntennaPort {
    pub name: String,
    /// The gap's two ends, on two conductors, metres; they differ along one axis.
    pub from_m: [f64; 3],
    pub to_m: [f64; 3],
    /// The source's resistance and the port's reference impedance.
    #[serde(default = "fifty")]
    pub resistance_ohm: f64,
    /// How far the port reaches across, centred on its points: along one other axis, m. A port
    /// at the end of a strip is as wide as the strip.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub across_m: Option<[f64; 3]>,
    /// Sends a pulse in a run of its own; the others only end in their resistance.
    #[serde(default = "yes")]
    pub excited: bool,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FieldProbe {
    pub name: String,
    pub position_m: [f64; 3],
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AntennaFdtd3dCase {
    pub bodies: Vec<SurfaceBody>,
    /// What each body is made of, by name.
    pub materials: BTreeMap<String, EmMaterial>,
    pub ports: Vec<AntennaPort>,
    pub start_hz: f64,
    pub stop_hz: f64,
    #[serde(default = "default_points")]
    pub points: usize,
    /// Cells to the shortest wavelength, in each material.
    #[serde(default = "default_cells")]
    pub cells_per_wavelength: f64,
    /// Air around the bodies, m; by default a quarter of the wavelength at mid-band.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub margin_m: Option<f64>,
    /// Conductors thinner than this along an axis are sheets, m; by default a 25th of the
    /// largest cell.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sheet_m: Option<f64>,
    /// The run ends when the energy left is this many dB under its highest.
    #[serde(default = "default_settle")]
    pub settle_db: f64,
    /// The most steps of one excitation; by default what the limits allow.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_steps: Option<usize>,
    /// Frequencies of the full pattern, the field maps and the heat in the bodies; mid-band
    /// when none is given.
    #[serde(default)]
    pub field_hz: Vec<f64>,
    /// Frequencies over the band at which radiated power and field strength are found.
    #[serde(default = "default_emission")]
    pub emission_points: usize,
    /// Where the field strength is stated, m.
    #[serde(default = "default_distance")]
    pub distance_m: f64,
    /// Power the source could deliver to a matched load; fields and heat are for it, W.
    #[serde(default = "one")]
    pub power_w: f64,
    #[serde(default)]
    pub probes: Vec<FieldProbe>,
}

fn c(re: f64, im: f64) -> Complex64 {
    Complex64::new(re, im)
}

/// Where lines along `axis` at every `(us[i], vs[j])` cross the body: position and winding.
/// `u` and `v` are the two other axes in cyclic order. A shared edge counts once.
fn crossings(body: &SurfaceBody, axis: usize, us: &[f64], vs: &[f64]) -> Vec<Vec<(f64, i32)>> {
    let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
    let mut out = vec![Vec::new(); us.len() * vs.len()];
    let span = |a: &[f64], lo: f64, hi: f64| (a.partition_point(|x| *x < lo), a.partition_point(|x| *x <= hi));
    for t in &body.triangles {
        let [a, b, d] = t.map(|i| body.vertices[i]);
        let area = (b[u] - a[u]) * (d[v] - a[v]) - (b[v] - a[v]) * (d[u] - a[u]);
        if area == 0.0 {
            continue;
        }
        let sign = area.signum();
        let (i0, i1) = span(us, a[u].min(b[u]).min(d[u]), a[u].max(b[u]).max(d[u]));
        let (j0, j1) = span(vs, a[v].min(b[v]).min(d[v]), a[v].max(b[v]).max(d[v]));
        for j in j0..j1 {
            for i in i0..i1 {
                let (pu, pv) = (us[i], vs[j]);
                let covered = [(a, b), (b, d), (d, a)].iter().all(|(p, q)| {
                    let swap = (q[u], q[v]) < (p[u], p[v]);
                    let (r, s) = if swap { (q, p) } else { (p, q) };
                    let w = (s[u] - r[u]) * (pv - r[v]) - (s[v] - r[v]) * (pu - r[u]);
                    let w = sign * if swap { -w } else { w };
                    let (eu, ev) = (sign * (q[u] - p[u]), sign * (q[v] - p[v]));
                    w > 0.0 || (w == 0.0 && (ev > 0.0 || (ev == 0.0 && eu < 0.0)))
                });
                if covered {
                    let w0 = (b[u] - pu) * (d[v] - pv) - (b[v] - pv) * (d[u] - pu);
                    let w1 = (d[u] - pu) * (a[v] - pv) - (d[v] - pv) * (a[u] - pu);
                    let x = (w0 * a[axis] + w1 * b[axis] + (area - w0 - w1) * d[axis]) / area;
                    out[j * us.len() + i].push((x, if area > 0.0 { -1 } else { 1 }));
                }
            }
        }
    }
    for line in &mut out {
        line.sort_by(|p, q| p.0.total_cmp(&q.0));
    }
    out
}

fn inside(line: &[(f64, i32)], x: f64) -> bool {
    line.iter().take_while(|(at, _)| *at <= x).map(|(_, w)| w).sum::<i32>() != 0
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Shape {
    Solid,
    /// Thin along this axis.
    Sheet(usize),
    /// Long along this axis.
    Wire(usize),
}

struct Part {
    low: [f64; 3],
    high: [f64; 3],
    shape: Shape,
    conductor: Option<f64>,
    epsilon: f64,
    sigma: f64,
}

/// A place on an axis the grid must follow.
#[derive(Clone, Copy)]
struct Mark {
    at: f64,
    /// Cell size wanted here; before the marks are known, the most it may be.
    size: f64,
    /// The edge of a sheet: the metal lies towards -1 or +1, and lines go a third inside and
    /// two thirds outside instead of on it.
    edge: i32,
}

/// Lines along one axis through `marks`, cells no larger than `largest(x)` and growing slowly.
fn lines(low: f64, high: f64, marks: &[Mark], largest: &dyn Fn(f64) -> f64) -> Vec<f64> {
    let size = |x: f64| marks.iter().fold(largest(x), |s, m| s.min(m.size + GROWTH * (x - m.at).abs()));
    let mut fixed = vec![low, high];
    for m in marks {
        if m.edge == 0 {
            fixed.push(m.at);
        } else {
            let toward = f64::from(m.edge);
            fixed.push(m.at + toward * m.size / 3.0);
            fixed.push(m.at - toward * m.size * 2.0 / 3.0);
        }
    }
    fixed.retain(|x| *x >= low && *x <= high);
    fixed.sort_by(f64::total_cmp);
    fixed.dedup_by(|a, b| (*a - *b).abs() < 1e-9 * (high - low).max(1e-6));
    let mut out = vec![fixed[0]];
    for w in fixed.windows(2) {
        let (a, b) = (w[0], w[1]);
        const SAMPLES: usize = 400;
        let h = (b - a) / SAMPLES as f64;
        let mut sum = vec![0.0; SAMPLES + 1];
        for s in 0..SAMPLES {
            sum[s + 1] = sum[s] + h / size(a + (s as f64 + 0.5) * h);
        }
        let n = ((sum[SAMPLES] - 0.05).ceil() as usize).max(1);
        let mut s = 0;
        for cell in 1..n {
            let want = sum[SAMPLES] * cell as f64 / n as f64;
            while s < SAMPLES && sum[s + 1] < want {
                s += 1;
            }
            let part = (want - sum[s]) / (sum[s + 1] - sum[s]).max(1e-300);
            out.push(a + (s as f64 + part) * h);
        }
        out.push(b);
    }
    out
}

/// One axis of the grid with its absorbing layers' coefficients.
struct Axis {
    n: usize,
    x: Vec<f64>,
    /// 1 / spacing between cell centres, at the nodes (for E).
    dual: Vec<f32>,
    /// 1 / cell size (for H).
    cell: Vec<f32>,
    /// Slot in the layer's memory and its two coefficients, at nodes and at cell centres.
    e: Vec<(usize, f32, f32)>,
    h: Vec<(usize, f32, f32)>,
}

impl Axis {
    fn new(x: Vec<f64>, dt: f64, low_hz: f64) -> Self {
        let n = x.len() - 1;
        let d = |i: usize| x[i + 1] - x[i];
        let dual = (0..=n).map(|i| if i == 0 || i == n { 0.0 } else { (2.0 / (d(i) + d(i - 1))) as f32 }).collect();
        let cell = (0..=n).map(|i| if i == n { 0.0 } else { (1.0 / d(i)) as f32 }).collect();
        let coefficients = |depth: f64, size: f64| -> (f32, f32) {
            let sigma = 0.8 * 4.0 / (ETA0 * size) * depth.powi(3);
            let alpha = std::f64::consts::PI * low_hz * EPS0 * (1.0 - depth);
            let b = (-(sigma + alpha) * dt / EPS0).exp();
            (b as f32, (sigma / (sigma + alpha).max(1e-300) * (b - 1.0)) as f32)
        };
        let l = LAYER as f64;
        let e = (0..=n)
            .map(|i| {
                if i == 0 || i == n {
                    (NONE, 0.0, 0.0)
                } else if i < LAYER {
                    let (b, g) = coefficients((LAYER - i) as f64 / l, d(0));
                    (i, b, g)
                } else if i > n - LAYER {
                    let (b, g) = coefficients((i + LAYER - n) as f64 / l, d(n - 1));
                    (LAYER + i + LAYER - n, b, g)
                } else {
                    (NONE, 0.0, 0.0)
                }
            })
            .collect();
        let h = (0..=n)
            .map(|i| {
                if i == n {
                    (NONE, 0.0, 0.0)
                } else if i < LAYER {
                    let (b, g) = coefficients((l - i as f64 - 0.5) / l, d(0));
                    (i, b, g)
                } else if i >= n - LAYER {
                    let (b, g) = coefficients((i + LAYER - n) as f64 / l + 0.5 / l, d(n - 1));
                    (LAYER + i + LAYER - n, b, g)
                } else {
                    (NONE, 0.0, 0.0)
                }
            })
            .collect();
        Self { n, x, dual, cell, e, h }
    }
    fn size(&self, i: usize) -> f64 {
        self.x[i + 1] - self.x[i]
    }
    fn centre(&self, i: usize) -> f64 {
        0.5 * (self.x[i] + self.x[i + 1])
    }
    fn dual_size(&self, i: usize) -> f64 {
        0.5 * (self.x[(i + 1).min(self.n)] - self.x[i.saturating_sub(1)])
    }
    fn nearest(&self, at: f64) -> usize {
        let i = self.x.partition_point(|v| *v < at).min(self.n);
        if i > 0 && at - self.x[i - 1] < self.x[i] - at {
            i - 1
        } else {
            i
        }
    }
}

type Field = [Vec<f32>; 3];

/// One plane (fixed k) of a field being stepped, with its share of the absorbing layers' memory.
struct Plane<'a> {
    k: usize,
    f: [&'a mut [f32]; 3],
    px: [&'a mut [f32]; 2],
    py: [&'a mut [f32]; 2],
    pz: Option<[&'a mut [f32]; 2]>,
}

/// The absorbing layers' memory of one field: for each axis its derivative of two components.
struct Memory {
    x: [Vec<f32>; 2],
    y: [Vec<f32>; 2],
    z: [Vec<f32>; 2],
}

struct Grid {
    a: [Axis; 3],
    /// Nodes along x, nodes in a plane, all nodes.
    row: usize,
    plane: usize,
    all: usize,
    threads: usize,
}

impl Grid {
    fn at(&self, i: usize, j: usize, k: usize) -> usize {
        i + self.row * j + self.plane * k
    }
    fn step(&self, axis: usize) -> usize {
        [1, self.row, self.plane][axis]
    }
    fn memory(&self) -> Memory {
        let (y, z) = (self.a[1].n + 1, self.a[2].n + 1);
        let slab = 2 * LAYER;
        Memory {
            x: [vec![0.0; slab * y * z], vec![0.0; slab * y * z]],
            y: [vec![0.0; slab * self.row * z], vec![0.0; slab * self.row * z]],
            z: [vec![0.0; slab * self.plane], vec![0.0; slab * self.plane]],
        }
    }
    fn planes<'a>(&self, f: &'a mut Field, m: &'a mut Memory, layers: &[(usize, f32, f32)]) -> Vec<Plane<'a>> {
        let slab = 2 * LAYER;
        let [fx, fy, fz] = f;
        let [x0, x1] = &mut m.x;
        let [y0, y1] = &mut m.y;
        let [z0, z1] = &mut m.z;
        let mut deep = z0.chunks_mut(self.plane).zip(z1.chunks_mut(self.plane)).enumerate();
        let across = slab * (self.a[1].n + 1);
        let along = slab * self.row;
        fx.chunks_mut(self.plane)
            .zip(fy.chunks_mut(self.plane))
            .zip(fz.chunks_mut(self.plane))
            .zip(x0.chunks_mut(across).zip(x1.chunks_mut(across)))
            .zip(y0.chunks_mut(along).zip(y1.chunks_mut(along)))
            .enumerate()
            .map(|(k, ((((a, b), c), (p, q)), (r, s)))| {
                // Slots rise with k, so the memory's planes are handed out in order.
                let slot = layers[k].0;
                let pz = if slot == NONE { None } else { deep.find(|(at, _)| *at == slot).map(|(_, (t, u))| [t, u]) };
                Plane { k, f: [a, b, c], px: [p, q], py: [r, s], pz }
            })
            .collect()
    }
    /// Run `work` over the planes, shared between threads.
    fn share(&self, mut planes: Vec<Plane>, work: &(dyn Fn(&mut Plane) + Sync)) {
        let size = planes.len().div_ceil(self.threads).max(1);
        std::thread::scope(|scope| {
            let mut parts = planes.chunks_mut(size);
            let first = parts.next();
            for part in parts {
                scope.spawn(move || part.iter_mut().for_each(work));
            }
            if let Some(part) = first {
                part.iter_mut().for_each(work);
            }
        });
    }

    fn step_e(&self, p: &mut Plane, h: &Field, ca: &Field, cb: &Field) {
        let (k, row, plane) = (p.k, self.row, self.plane);
        let [ax, ay, az] = &self.a;
        let o = k * plane;
        let slab = 2 * LAYER;
        let (hx, hy, hz) = (&h[0], &h[1], &h[2]);
        let inner = k > 0 && k < az.n;
        for j in 0..=ay.n {
            let r = j * row;
            let g = o + r;
            let (sy, by, cy) = ay.e[j];
            if inner && j > 0 && j < ay.n {
                // Ex: dHz/dy - dHy/dz
                let (iy, iz) = (ay.dual[j], az.dual[k]);
                let n = ax.n;
                let e = &mut p.f[0][r..r + n];
                let (a, b) = (&ca[0][g..g + n], &cb[0][g..g + n]);
                let (z1, z0) = (&hz[g..g + n], &hz[g - row..g - row + n]);
                let (y1, y0) = (&hy[g..g + n], &hy[g - plane..g - plane + n]);
                for i in 0..n {
                    e[i] = a[i] * e[i] + b[i] * ((z1[i] - z0[i]) * iy - (y1[i] - y0[i]) * iz);
                }
                if sy != NONE {
                    let m = &mut p.py[0][sy * row..sy * row + n];
                    for i in 0..n {
                        m[i] = by * m[i] + cy * (z1[i] - z0[i]) * iy;
                        e[i] += b[i] * m[i];
                    }
                }
                if let Some(z) = &mut p.pz {
                    let (_, bz, cz) = az.e[k];
                    let m = &mut z[0][r..r + n];
                    for i in 0..n {
                        m[i] = bz * m[i] + cz * (y1[i] - y0[i]) * iz;
                        e[i] -= b[i] * m[i];
                    }
                }
            }
            if inner && j < ay.n {
                // Ey: dHx/dz - dHz/dx
                let iz = az.dual[k];
                let n = ax.n;
                let e = &mut p.f[1][r..r + n];
                let (a, b) = (&ca[1][g..g + n], &cb[1][g..g + n]);
                let (x1, x0) = (&hx[g..g + n], &hx[g - plane..g - plane + n]);
                let z = &hz[g..g + n];
                let ix = &ax.dual[..n];
                for i in 1..n {
                    e[i] = a[i] * e[i] + b[i] * ((x1[i] - x0[i]) * iz - (z[i] - z[i - 1]) * ix[i]);
                }
                for i in (1..LAYER).chain(n + 1 - LAYER..n) {
                    let (s, bx, cx) = ax.e[i];
                    let m = &mut p.px[0][j * slab + s];
                    *m = bx * *m + cx * (z[i] - z[i - 1]) * ix[i];
                    e[i] -= b[i] * *m;
                }
                if let Some(q) = &mut p.pz {
                    let (_, bz, cz) = az.e[k];
                    let m = &mut q[1][r..r + n];
                    for i in 1..n {
                        m[i] = bz * m[i] + cz * (x1[i] - x0[i]) * iz;
                        e[i] += b[i] * m[i];
                    }
                }
            }
            if k < az.n && j > 0 && j < ay.n {
                // Ez: dHy/dx - dHx/dy
                let iy = ay.dual[j];
                let n = ax.n;
                let e = &mut p.f[2][r..r + n];
                let (a, b) = (&ca[2][g..g + n], &cb[2][g..g + n]);
                let y = &hy[g..g + n];
                let (x1, x0) = (&hx[g..g + n], &hx[g - row..g - row + n]);
                let ix = &ax.dual[..n];
                for i in 1..n {
                    e[i] = a[i] * e[i] + b[i] * ((y[i] - y[i - 1]) * ix[i] - (x1[i] - x0[i]) * iy);
                }
                for i in (1..LAYER).chain(n + 1 - LAYER..n) {
                    let (s, bx, cx) = ax.e[i];
                    let m = &mut p.px[1][j * slab + s];
                    *m = bx * *m + cx * (y[i] - y[i - 1]) * ix[i];
                    e[i] += b[i] * *m;
                }
                if sy != NONE {
                    let m = &mut p.py[1][sy * row..sy * row + n];
                    for i in 1..n {
                        m[i] = by * m[i] + cy * (x1[i] - x0[i]) * iy;
                        e[i] -= b[i] * m[i];
                    }
                }
            }
        }
    }

    fn step_h(&self, p: &mut Plane, e: &Field, dt: f32) {
        let (k, row, plane) = (p.k, self.row, self.plane);
        let [ax, ay, az] = &self.a;
        let o = k * plane;
        let slab = 2 * LAYER;
        let (ex, ey, ez) = (&e[0], &e[1], &e[2]);
        let q = dt / MU0 as f32;
        for j in 0..=ay.n {
            let r = j * row;
            let g = o + r;
            let (sy, by, cy) = ay.h[j];
            let n = ax.n;
            if j < ay.n && k < az.n {
                // Hx: dEy/dz - dEz/dy
                let (iy, iz) = (ay.cell[j], az.cell[k]);
                let h = &mut p.f[0][r..r + n + 1];
                let (y1, y0) = (&ey[g + plane..g + plane + n + 1], &ey[g..g + n + 1]);
                let (z1, z0) = (&ez[g + row..g + row + n + 1], &ez[g..g + n + 1]);
                for i in 0..=n {
                    h[i] += q * ((y1[i] - y0[i]) * iz - (z1[i] - z0[i]) * iy);
                }
                if sy != NONE {
                    let m = &mut p.py[0][sy * row..sy * row + n + 1];
                    for i in 0..=n {
                        m[i] = by * m[i] + cy * (z1[i] - z0[i]) * iy;
                        h[i] -= q * m[i];
                    }
                }
                if let Some(z) = &mut p.pz {
                    let (_, bz, cz) = az.h[k];
                    let m = &mut z[0][r..r + n + 1];
                    for i in 0..=n {
                        m[i] = bz * m[i] + cz * (y1[i] - y0[i]) * iz;
                        h[i] += q * m[i];
                    }
                }
            }
            if k < az.n {
                // Hy: dEz/dx - dEx/dz
                let iz = az.cell[k];
                let h = &mut p.f[1][r..r + n];
                let z = &ez[g..g + n + 1];
                let (x1, x0) = (&ex[g + plane..g + plane + n], &ex[g..g + n]);
                let ix = &ax.cell[..n];
                for i in 0..n {
                    h[i] += q * ((z[i + 1] - z[i]) * ix[i] - (x1[i] - x0[i]) * iz);
                }
                for i in (0..LAYER).chain(n - LAYER..n) {
                    let (s, bx, cx) = ax.h[i];
                    let m = &mut p.px[0][j * slab + s];
                    *m = bx * *m + cx * (z[i + 1] - z[i]) * ix[i];
                    h[i] += q * *m;
                }
                if let Some(w) = &mut p.pz {
                    let (_, bz, cz) = az.h[k];
                    let m = &mut w[1][r..r + n];
                    for i in 0..n {
                        m[i] = bz * m[i] + cz * (x1[i] - x0[i]) * iz;
                        h[i] -= q * m[i];
                    }
                }
            }
            if j < ay.n {
                // Hz: dEx/dy - dEy/dx
                let iy = ay.cell[j];
                let h = &mut p.f[2][r..r + n];
                let y = &ey[g..g + n + 1];
                let (x1, x0) = (&ex[g + row..g + row + n], &ex[g..g + n]);
                let ix = &ax.cell[..n];
                for i in 0..n {
                    h[i] += q * ((x1[i] - x0[i]) * iy - (y[i + 1] - y[i]) * ix[i]);
                }
                for i in (0..LAYER).chain(n - LAYER..n) {
                    let (s, bx, cx) = ax.h[i];
                    let m = &mut p.px[1][j * slab + s];
                    *m = bx * *m + cx * (y[i + 1] - y[i]) * ix[i];
                    h[i] -= q * *m;
                }
                if sy != NONE {
                    let m = &mut p.py[1][sy * row..sy * row + n];
                    for i in 0..n {
                        m[i] = by * m[i] + cy * (x1[i] - x0[i]) * iy;
                        h[i] += q * m[i];
                    }
                }
            }
        }
    }
}

/// A port on the grid: its edges along one axis.
struct Gap {
    axis: usize,
    /// +1 when `to` is at the higher coordinate.
    sign: f64,
    /// Node index of each edge, its length times its column's share of the port, and what one
    /// volt of the source adds to its field.
    edges: Vec<(usize, f64, f32)>,
}

/// A cell-sized piece of the closed surface the far field is found from.
struct Tile {
    /// Position along the two tangential axes and the area.
    u: usize,
    v: usize,
    area: f64,
    e: [[u32; 2]; 2],
    h: [[u32; 4]; 2],
}

struct Side {
    axis: usize,
    outward: f64,
    at: f64,
    us: Vec<f64>,
    vs: Vec<f64>,
    tiles: Vec<Tile>,
}

/// The transform of the tangential fields of one side: per tile and frequency E_u, E_v, H_u, H_v.
type SideField = Vec<[[f32; 2]; 4]>;

/// Radiation at one frequency for the source's voltage spectrum.
struct Far {
    theta: Vec<f64>,
    phi: Vec<f64>,
    /// Radiation intensity (W/sr) by theta, then phi, and its two polarisations.
    intensity: Vec<f64>,
    e_theta: Vec<f64>,
    e_phi: Vec<f64>,
}

struct Run {
    v: Vec<Vec<Complex64>>,
    source: Vec<Complex64>,
    probes: Vec<Vec<Complex64>>,
    sides: Vec<SideField>,
    side_source: Vec<Complex64>,
    /// Per field frequency, the six components' transforms at every node.
    volume: Vec<[Vec<[f32; 2]>; 6]>,
    volume_source: Vec<Complex64>,
    steps: usize,
    left_db: f64,
}

impl AntennaFdtd3dCase {
    fn validate(&self) -> Result<()> {
        let ok = |v: f64| v.is_finite() && v > 0.0;
        require(ok(self.start_hz) && ok(self.stop_hz) && self.stop_hz > self.start_hz && self.stop_hz <= 1e12, "the band runs from more than 0 Hz up to at most 1 THz")?;
        require((2..=2001).contains(&self.points), "2 to 2001 frequency points")?;
        require(self.cells_per_wavelength.is_finite() && (8.0..=60.0).contains(&self.cells_per_wavelength), "8 to 60 cells to the wavelength")?;
        require((10.0..=80.0).contains(&self.settle_db), "the run settles to 10 to 80 dB under its highest energy")?;
        require(self.margin_m.is_none_or(ok) && self.sheet_m.is_none_or(ok), "the margin and the sheet thickness are more than 0 m")?;
        require(ok(self.power_w) && ok(self.distance_m), "the power and the distance are more than 0")?;
        require(self.max_steps.is_none_or(|n| (100..=MAX_STEPS).contains(&n)), format!("100 to {MAX_STEPS} steps"))?;
        require(self.emission_points <= MAX_EMISSION_POINTS && self.emission_points != 1, format!("0 or 2 to {MAX_EMISSION_POINTS} emission points"))?;
        require(self.field_hz.len() <= MAX_FIELD_FREQUENCIES, format!("at most {MAX_FIELD_FREQUENCIES} field frequencies"))?;
        require(self.field_hz.iter().all(|f| (self.start_hz..=self.stop_hz).contains(f)), "the field frequencies lie in the band")?;
        require(!self.bodies.is_empty() && self.bodies.len() <= 2000, "1 to 2000 bodies")?;
        require((1..=MAX_PORTS).contains(&self.ports.len()), format!("1 to {MAX_PORTS} ports"))?;
        require(self.ports.iter().any(|p| p.excited), "one port at least sends a pulse")?;
        require(self.probes.len() <= MAX_PROBES, format!("at most {MAX_PROBES} probes"))?;
        let mut names = std::collections::BTreeSet::new();
        for b in &self.bodies {
            require(names.insert(b.name.as_str()), format!("two bodies are called {}", b.name))?;
            require(self.materials.contains_key(&b.name), format!("{} has no material", b.name))?;
        }
        for (name, m) in &self.materials {
            require(names.contains(name.as_str()), format!("a material is given for {name}, which is not a body"))?;
            require(
                match m {
                    EmMaterial::Conductor { conductivity_s_per_m: s } => ok(*s),
                    EmMaterial::Dielectric { relative_permittivity: e, loss_tangent: t, conductivity_s_per_m: s } => {
                        e.is_finite() && (1.0..=200.0).contains(e) && t.is_finite() && (0.0..=2.0).contains(t) && s.is_finite() && *s >= 0.0
                    }
                },
                format!("{name}: permittivity 1 to 200, loss tangent 0 to 2, conductivity not negative (a conductor's more than 0)"),
            )?;
        }
        names.clear();
        for p in &self.ports {
            require(names.insert(p.name.as_str()), format!("two ports are called {}", p.name))?;
            require((0.1..=1e5).contains(&p.resistance_ohm), format!("port {}: 0.1 ohm to 100 kohm", p.name))?;
            require(p.from_m.iter().chain(&p.to_m).all(|v| v.is_finite()), "port points must be finite")?;
            let apart = (0..3).filter(|a| (p.from_m[*a] - p.to_m[*a]).abs() > 1e-9).count();
            require(apart == 1, format!("port {}: its two points differ along exactly one axis", p.name))?;
            if let Some(w) = p.across_m {
                let wide = (0..3).filter(|a| w[*a] != 0.0).count();
                require(
                    wide <= 1 && (0..3).all(|a| w[a].is_finite() && w[a] >= 0.0 && (w[a] == 0.0 || (p.from_m[a] - p.to_m[a]).abs() <= 1e-9)),
                    format!("port {}: it reaches across along one axis other than its own", p.name),
                )?;
            }
        }
        require(self.probes.iter().all(|p| p.position_m.iter().all(|v| v.is_finite())), "probe points must be finite")
    }

    fn mid_hz(&self) -> f64 {
        0.5 * (self.start_hz + self.stop_hz)
    }

    fn parts(&self, largest: f64) -> Vec<Part> {
        let sheet = self.sheet_m.unwrap_or(largest / 25.0);
        self.bodies
            .iter()
            .map(|b| {
                let mut low = [f64::INFINITY; 3];
                let mut high = [f64::NEG_INFINITY; 3];
                for v in &b.vertices {
                    for a in 0..3 {
                        low[a] = low[a].min(v[a]);
                        high[a] = high[a].max(v[a]);
                    }
                }
                let (conductor, epsilon, sigma) = match self.materials.get(&b.name) {
                    Some(EmMaterial::Dielectric { relative_permittivity: e, loss_tangent: t, conductivity_s_per_m: s }) => {
                        (None, *e, s + std::f64::consts::TAU * self.mid_hz() * EPS0 * e * t)
                    }
                    Some(EmMaterial::Conductor { conductivity_s_per_m: s }) => (Some(*s), 1.0, 0.0),
                    None => (None, 1.0, 0.0),
                };
                let size = [0, 1, 2].map(|a| high[a] - low[a]);
                let mut order = [0, 1, 2];
                order.sort_by(|a, b| size[*a].total_cmp(&size[*b]));
                let [s, t, l] = order;
                let shape = if conductor.is_none() {
                    Shape::Solid
                } else if size[t] < largest / 5.0 && size[t] < 3.0 * size[s] && size[l] > 2.0 * size[t] {
                    Shape::Wire(l)
                } else if size[s] < sheet {
                    Shape::Sheet(s)
                } else {
                    Shape::Solid
                };
                Part { low, high, shape, conductor, epsilon, sigma }
            })
            .collect()
    }

    /// The grid's lines along each axis, without the absorbing layers.
    fn mesh(&self, parts: &[Part], largest: f64) -> Result<[Vec<f64>; 3]> {
        let closest = largest / 100.0;
        let margin = self.margin_m.unwrap_or(C0 / self.mid_hz() / 4.0).max(6.0 * largest);
        let mut all = Vec::new();
        for axis in 0..3 {
            // Flat faces across the axis, each a mark; a sheet's own plane is one line.
            let mut planes: Vec<Mark> = Vec::new();
            let dielectric: Vec<&Part> = parts.iter().filter(|p| p.conductor.is_none()).collect();
            let snap = |p: &Part| {
                let mid = 0.5 * (p.low[axis] + p.high[axis]);
                let reach = (p.high[axis] - p.low[axis]) * 0.51 + 1e-9;
                let faces = dielectric.iter().flat_map(|d| [d.low[axis], d.high[axis]]);
                faces.filter(|f| (f - mid).abs() <= reach).min_by(|a, b| (a - mid).abs().total_cmp(&(b - mid).abs())).unwrap_or(mid)
            };
            for (body, p) in self.bodies.iter().zip(parts) {
                let hard = |at: f64| Mark { at, size: largest, edge: 0 };
                match p.shape {
                    Shape::Sheet(a) if a == axis => planes.push(hard(snap(p))),
                    // The field around a line of edges is that of a wire a fifth of a cell in radius.
                    Shape::Wire(a) if a != axis => {
                        planes.push(Mark { at: 0.5 * (p.low[axis] + p.high[axis]), size: largest.min(2.5 * (p.high[axis] - p.low[axis])), edge: 0 });
                    }
                    Shape::Wire(_) => planes.extend([p.low[axis], p.high[axis]].map(|at| {
                        let thick = (0..3).map(|a| p.high[a] - p.low[a]).fold(f64::INFINITY, f64::min);
                        Mark { at, size: largest.min(2.5 * thick), edge: 0 }
                    })),
                    _ => {
                        for t in &body.triangles {
                            let v = t.map(|i| body.vertices[i]);
                            let x = v[0][axis];
                            if (v[1][axis] - x).abs() < 1e-9 && (v[2][axis] - x).abs() < 1e-9 {
                                // Which side the body lies on: its outward normal points away.
                                let (u, w) = ((axis + 1) % 3, (axis + 2) % 3);
                                let normal = (v[1][u] - v[0][u]) * (v[2][w] - v[0][w]) - (v[1][w] - v[0][w]) * (v[2][u] - v[0][u]);
                                let edge = if matches!(p.shape, Shape::Sheet(_)) { -(normal.signum() as i32) } else { 0 };
                                planes.push(Mark { at: x, size: largest, edge });
                            }
                        }
                        planes.push(Mark { at: p.low[axis], size: largest, edge: if matches!(p.shape, Shape::Sheet(_)) { 1 } else { 0 } });
                        planes.push(Mark { at: p.high[axis], size: largest, edge: if matches!(p.shape, Shape::Sheet(_)) { -1 } else { 0 } });
                    }
                }
            }
            for p in &self.ports {
                if (p.from_m[axis] - p.to_m[axis]).abs() > 1e-9 {
                    planes.extend([p.from_m[axis], p.to_m[axis]].map(|at| Mark { at, size: largest, edge: 0 }));
                }
            }
            planes.sort_by(|a, b| a.at.total_cmp(&b.at));
            // Planes closer than the closest spacing become one; a sheet's edge gives way to a face.
            let mut marks: Vec<Mark> = Vec::new();
            for m in planes {
                match marks.last_mut() {
                    Some(last) if m.at - last.at < closest => {
                        if last.edge != m.edge {
                            last.edge = 0;
                        }
                        last.size = last.size.min(m.size);
                    }
                    _ => marks.push(m),
                }
            }
            // A port's place across the axis, unless a line is there already or an edge is near.
            for p in &self.ports {
                if (p.from_m[axis] - p.to_m[axis]).abs() <= 1e-9 && !marks.iter().any(|m| (m.at - p.from_m[axis]).abs() < largest / 8.0) {
                    let gap = (0..3).map(|a| (p.from_m[a] - p.to_m[a]).abs()).fold(0.0, f64::max);
                    marks.push(Mark { at: p.from_m[axis], size: largest.min(2.0 * gap), edge: 0 });
                }
            }
            marks.sort_by(|a, b| a.at.total_cmp(&b.at));
            require(marks.len() <= 1000, "the bodies have too many different faces across one axis; simplify them")?;
            // The size wanted at each: an edge gets cells that resolve what is next to it.
            let at: Vec<f64> = marks.iter().map(|m| m.at).collect();
            for (i, m) in marks.iter_mut().enumerate() {
                let left = if i > 0 { m.at - at[i - 1] } else { f64::INFINITY };
                let right = if i + 1 < at.len() { at[i + 1] - m.at } else { f64::INFINITY };
                let near = left.min(right);
                m.size = if m.edge != 0 { (near / 3.0).min(largest / 4.0) } else { near.min(m.size) }.max(closest);
            }
            // Thin dielectric layers get three cells across.
            let mut layers = Vec::new();
            for d in &dielectric {
                let size = [0, 1, 2].map(|a| d.high[a] - d.low[a]);
                let thin = size[axis] <= size[(axis + 1) % 3] && size[axis] <= size[(axis + 2) % 3];
                let cell = largest / d.epsilon.sqrt();
                layers.push((d.low[axis], d.high[axis], if thin { cell.min(size[axis] / 3.0) } else { cell }));
            }
            for (low, high, cell) in &layers {
                for x in [*low, *high] {
                    if let Some(m) = marks.iter_mut().filter(|m| (m.at - x).abs() < closest).min_by(|a, b| (a.at - x).abs().total_cmp(&(b.at - x).abs())) {
                        if m.edge == 0 {
                            m.size = m.size.min(*cell);
                        }
                    }
                }
            }
            let low = parts.iter().map(|p| p.low[axis]).fold(f64::INFINITY, f64::min) - margin;
            let high = parts.iter().map(|p| p.high[axis]).fold(f64::NEG_INFINITY, f64::max) + margin;
            let size_at = |x: f64| layers.iter().filter(|(a, b, _)| x > *a && x < *b).fold(largest, |s, (_, _, cell)| s.min(*cell));
            all.push(lines(low, high, &marks, &size_at));
        }
        let mut each = all.into_iter();
        let mut next = || each.next().unwrap_or_default();
        let (x, y, z) = (next(), next(), next());
        Ok([x, y, z])
    }

    pub fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        self.validate()?;
        for b in &self.bodies {
            b.validate()?;
        }
        let largest = C0 / self.stop_hz / self.cells_per_wavelength;
        let parts = self.parts(largest);
        let mut notes: Vec<String> = Vec::new();
        let mut lines = self.mesh(&parts, largest)?;
        for x in &mut lines {
            let (a, b) = (x[1] - x[0], x[x.len() - 1] - x[x.len() - 2]);
            let mut wide: Vec<f64> = (1..=LAYER).rev().map(|i| x[0] - a * i as f64).collect();
            wide.append(x);
            let end = wide[wide.len() - 1];
            wide.extend((1..=LAYER).map(|i| end + b * i as f64));
            *x = wide;
        }
        let smallest = lines.clone().map(|x| x.windows(2).map(|w| w[1] - w[0]).fold(f64::INFINITY, f64::min));
        let dt = 0.98 / (C0 * smallest.iter().map(|d| d.powi(-2)).sum::<f64>().sqrt());
        let counts = [lines[0].len() - 1, lines[1].len() - 1, lines[2].len() - 1];
        let cells: usize = counts.iter().product();
        let excited: Vec<usize> = (0..self.ports.len()).filter(|p| self.ports[*p].excited).collect();
        require(
            cells <= MAX_CELLS,
            format!("the grid needs {cells} cells, {MAX_CELLS} is the limit: narrow the band, lower its top, use fewer cells to the wavelength, or leave small parts out"),
        )?;
        let most = ((MAX_CELL_STEPS / (cells * excited.len()) as f64) as usize).min(MAX_STEPS).min(self.max_steps.unwrap_or(MAX_STEPS));
        let [x, y, z] = lines;
        let a = [x, y, z].map(|x| Axis::new(x, dt, self.start_hz));
        let row = a[0].n + 1;
        let plane = row * (a[1].n + 1);
        let all = plane * (a[2].n + 1);
        let threads = std::thread::available_parallelism().map_or(1, |n| n.get()).min(8).min(1 + cells / 20_000);
        let g = Grid { a, row, plane, all, threads };

        // -- the bodies on the grid -------------------------------------------------------------
        let n = [g.a[0].n, g.a[1].n, g.a[2].n];
        let centres = [0, 1, 2].map(|axis: usize| (0..n[axis]).map(|i| g.a[axis].centre(i)).collect::<Vec<f64>>());
        // Per cell: the body (0 none) and whether it conducts. Per edge: the conductor it lies in.
        let mut owner = vec![0u16; all];
        let mut metal = vec![0u16; all];
        let mut pec: [Vec<u16>; 3] = [vec![0; all], vec![0; all], vec![0; all]];
        let mut represented = vec![0usize; parts.len()];
        for pass in [false, true] {
            for (index, (body, p)) in self.bodies.iter().zip(&parts).enumerate() {
                if p.conductor.is_some() != pass {
                    continue;
                }
                let id = (index + 1) as u16;
                match p.shape {
                    Shape::Solid => {
                        // Along z, at the cells' centres in x and y.
                        let hits = crossings(body, 2, &centres[0], &centres[1]);
                        for j in 0..n[1] {
                            for i in 0..n[0] {
                                let line = &hits[j * n[0] + i];
                                if line.is_empty() {
                                    continue;
                                }
                                for k in 0..n[2] {
                                    if inside(line, centres[2][k]) {
                                        let at = g.at(i, j, k);
                                        represented[index] += 1;
                                        if pass {
                                            metal[at] = id;
                                        } else {
                                            owner[at] = id;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    Shape::Sheet(axis) => {
                        let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
                        let mid = 0.5 * (p.low[axis] + p.high[axis]);
                        let k = g.a[axis].nearest(mid);
                        // Both families of edges in the plane, each at its own mid-points.
                        for (along, us, vs) in [(u, &centres[u], &g.a[v].x), (v, &g.a[u].x, &centres[v])] {
                            let hits = crossings(body, axis, us, vs);
                            for j in 0..vs.len() {
                                for i in 0..us.len() {
                                    if inside(&hits[j * us.len() + i], mid) {
                                        let mut at = [0; 3];
                                        at[axis] = k;
                                        at[u] = i;
                                        at[v] = j;
                                        pec[along][g.at(at[0], at[1], at[2])] = id;
                                        represented[index] += 1;
                                    }
                                }
                            }
                        }
                    }
                    Shape::Wire(axis) => {
                        let mut at = [0, 1, 2].map(|b| g.a[b].nearest(0.5 * (p.low[b] + p.high[b])));
                        for (k, x) in centres[axis].iter().enumerate() {
                            if *x > p.low[axis] && *x < p.high[axis] {
                                at[axis] = k;
                                pec[axis][g.at(at[0], at[1], at[2])] = id;
                                represented[index] += 1;
                            }
                        }
                    }
                }
            }
        }
        for (b, count) in self.bodies.iter().zip(&represented) {
            if *count == 0 {
                notes.push(format!("{} is too small or too thin for the grid and is left out", b.name));
            }
        }
        // Edges: the mean of the four cells around each; inside or on a conductor no field.
        let mut ca: Field = [vec![1.0; all], vec![1.0; all], vec![1.0; all]];
        let mut cb: Field = [vec![(dt / EPS0) as f32; all], vec![(dt / EPS0) as f32; all], vec![(dt / EPS0) as f32; all]];
        let mut epsilon_at: BTreeMap<usize, f64> = BTreeMap::new();
        let gaps_axis: Vec<usize> = self.ports.iter().map(|p| (0..3).find(|a| (p.from_m[*a] - p.to_m[*a]).abs() > 1e-9).unwrap_or(2)).collect();
        for axis in 0..3 {
            let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
            let (su, sv) = (g.step(u), g.step(v));
            for k in 0..=n[2] {
                for j in 0..=n[1] {
                    for i in 0..=n[0] {
                        let place = [i, j, k];
                        if place[axis] == n[axis] || place[u] == 0 || place[v] == 0 || place[u] == n[u] || place[v] == n[v] {
                            continue;
                        }
                        let at = g.at(i, j, k);
                        let around = [at, at - su, at - sv, at - su - sv];
                        if let Some(id) = around.iter().map(|c| metal[*c]).find(|id| *id != 0) {
                            pec[axis][at] = id;
                        }
                        if pec[axis][at] != 0 {
                            ca[axis][at] = 0.0;
                            cb[axis][at] = 0.0;
                            continue;
                        }
                        if around.iter().all(|c| owner[*c] == 0) {
                            continue;
                        }
                        let (hu, lu) = (g.a[u].size(place[u]), g.a[u].size(place[u] - 1));
                        let (hv, lv) = (g.a[v].size(place[v]), g.a[v].size(place[v] - 1));
                        let weights = [hu * hv, lu * hv, hu * lv, lu * lv];
                        let total: f64 = weights.iter().sum();
                        let mean = |f: &dyn Fn(&Part) -> f64, none: f64| {
                            around.iter().zip(&weights).map(|(c, w)| w * if owner[*c] == 0 { none } else { f(&parts[owner[*c] as usize - 1]) }).sum::<f64>() / total
                        };
                        let e = mean(&|p| p.epsilon, 1.0) * EPS0;
                        let s = mean(&|p| p.sigma, 0.0) * dt / (2.0 * e);
                        ca[axis][at] = ((1.0 - s) / (1.0 + s)) as f32;
                        cb[axis][at] = (dt / e / (1.0 + s)) as f32;
                        if gaps_axis.contains(&axis) {
                            epsilon_at.insert(at * 3 + axis, e);
                        }
                    }
                }
            }
        }
        // -- ports ------------------------------------------------------------------------------
        let mut gaps = Vec::new();
        for (port, &axis) in self.ports.iter().zip(&gaps_axis) {
            let mut place = [0, 1, 2].map(|b| g.a[b].nearest(port.from_m[b]));
            let (from, to) = (place[axis], g.a[axis].nearest(port.to_m[axis]));
            require(from != to, format!("port {}: the grid has no cell between its two points", port.name))?;
            require((0..3).all(|b| (LAYER + 2..n[b] - LAYER - 2).contains(&place[b])), format!("port {} lies outside the bodies' surroundings", port.name))?;
            let touches = |mut at: [usize; 3], end: usize| {
                at[axis] = end;
                let here = g.at(at[0], at[1], at[2]);
                (0..3).any(|b| pec[b][here] != 0 || pec[b][here - g.step(b)] != 0)
            };
            for (end, which) in [(from, "from"), (to, "to")] {
                if !touches(place, end) {
                    notes.push(format!("port {}: no conductor at its '{which}' point; move the point onto the metal", port.name));
                }
            }
            let sign = if to > from { 1.0 } else { -1.0 };
            let range = from.min(to)..from.max(to);
            // Side by side across the port's width, columns share its current by their widths.
            let wide = port.across_m.and_then(|w| (0..3).find(|b| w[*b] > 0.0).map(|b| (b, w[b])));
            let columns: Vec<usize> = match wide {
                Some((b, w)) => {
                    let found: Vec<usize> = (0..=n[b]).filter(|i| (g.a[b].x[*i] - port.from_m[b]).abs() <= 0.5 * w + 1e-9).collect();
                    if found.is_empty() { vec![place[b]] } else { found }
                }
                None => vec![NONE],
            };
            let widths: Vec<f64> = columns.iter().map(|i| wide.map_or(1.0, |(b, _)| g.a[b].dual_size(*i))).collect();
            let whole: f64 = widths.iter().sum();
            let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
            let mut edges = Vec::new();
            for (column, width) in columns.iter().zip(&widths) {
                if let Some((b, _)) = wide {
                    place[b] = *column;
                }
                let share = width / whole;
                let each = port.resistance_ohm / share / range.len() as f64;
                let area = g.a[u].dual_size(place[u]) * g.a[v].dual_size(place[v]);
                for at in range.clone() {
                    place[axis] = at;
                    let here = g.at(place[0], place[1], place[2]);
                    require(pec[axis][here] == 0, format!("port {}: its gap is bridged by metal", port.name))?;
                    let e = epsilon_at.get(&(here * 3 + axis)).copied().unwrap_or(EPS0);
                    let length = g.a[axis].size(at);
                    // The resistance along the edge, with what loss the edge had already.
                    let loss = (1.0 - f64::from(ca[axis][here])) / (1.0 + f64::from(ca[axis][here]));
                    let s = loss + length / (each * area) * dt / (2.0 * e);
                    ca[axis][here] = ((1.0 - s) / (1.0 + s)) as f32;
                    let b = dt / e / (1.0 + s);
                    cb[axis][here] = b as f32;
                    edges.push((here, length * share, (-sign * b / range.len() as f64 / (each * area)) as f32));
                }
            }
            gaps.push(Gap { axis, sign, edges });
        }

        // -- what is recorded -------------------------------------------------------------------
        let span = |points: usize| -> Vec<f64> {
            (0..points).map(|i| self.start_hz + (self.stop_hz - self.start_hz) * i as f64 / (points - 1) as f64).collect()
        };
        let band = span(self.points);
        let field_hz = if self.field_hz.is_empty() { vec![self.mid_hz()] } else { self.field_hz.clone() };
        let mut surface_hz = field_hz.clone();
        if self.emission_points > 1 {
            surface_hz.extend(span(self.emission_points));
        }
        let sides = self.surface(&g, n);
        let probes: Vec<[usize; 3]> = self.probes.iter().map(|p| [0, 1, 2].map(|b| g.a[b].nearest(p.position_m[b]).clamp(1, n[b] - 1))).collect();
        let mut runs = Vec::new();
        let mut progress = super::poly::Progress::new(out, most * excited.len());
        for (order, &port) in excited.iter().enumerate() {
            let run = self.excite(&g, &ca, &cb, &gaps, port, dt, most, &band, &surface_hz, &field_hz, &sides, &probes, order == 0, &mut |step, left_db| {
                let goal = serde_json::json!([{"name": "Field energy left", "value": left_db, "unit": "dB", "converged": left_db <= -self.settle_db}]);
                progress.step(order * most + step, step as f64 * dt, &goal);
            })?;
            if run.left_db > -self.settle_db {
                notes.push(format!(
                    "the run for port {} stopped after {} steps with {:.0} dB of its energy left: resonances are not fully resolved",
                    self.ports[port].name, run.steps, run.left_db
                ));
            }
            runs.push(run);
        }
        progress.finish();

        // -- scattering parameters ----------------------------------------------------------------
        // s[i][j]: into port i, from excited port j.
        let s: Vec<Vec<Vec<Complex64>>> = (0..self.ports.len())
            .map(|i| {
                excited
                    .iter()
                    .zip(&runs)
                    .map(|(&j, run)| {
                        let scale = 2.0 * (self.ports[j].resistance_ohm / self.ports[i].resistance_ohm).sqrt();
                        (0..band.len()).map(|f| run.v[i][f] / run.source[f] * scale - if i == j { c(1.0, 0.0) } else { c(0.0, 0.0) }).collect()
                    })
                    .collect()
            })
            .collect();
        if excited.len() == self.ports.len() {
            let r = self.ports[0].resistance_ohm;
            if self.ports.iter().all(|p| (p.resistance_ohm - r).abs() < 1e-9) {
                let mut text = format!("! SolidCraft antenna study, field simulation (antenna_fdtd3d)\n# HZ S RI R {r}\n");
                let count = self.ports.len();
                for (f, hz) in band.iter().enumerate() {
                    let _ = write!(text, "{hz}");
                    for a in 0..count {
                        if count > 2 && a > 0 {
                            text.push('\n');
                        }
                        for b in 0..count {
                            // Two-port files list a column at a time, larger ones a row at a time.
                            let (i, j) = if count == 2 { (b, a) } else { (a, b) };
                            let v = s[i][j][f];
                            if count > 4 && b > 0 && b % 4 == 0 {
                                text.push('\n');
                            }
                            let _ = write!(text, " {:.8e} {:.8e}", v.re, v.im);
                        }
                    }
                    text.push('\n');
                }
                let file = format!("antenna.s{count}p");
                std::fs::write(out.join(&file), text)?;
                m.files.push(file);
            } else {
                notes.push("the ports have different resistances, so no Touchstone file was written".into());
            }
        }

        // -- radiation, heat, fields of the first excited port --------------------------------------
        let first = &runs[0];
        let source_port = excited[0];
        let r0 = self.ports[source_port].resistance_ohm;
        let coefficient = |hz: f64| -> f64 {
            // |S11|² between the band's points.
            let at = (hz - self.start_hz) / (self.stop_hz - self.start_hz) * (band.len() - 1) as f64;
            let i = (at.floor() as usize).min(band.len() - 2);
            let t = at - i as f64;
            (s[source_port][0][i] * (1.0 - t) + s[source_port][0][i + 1] * t).norm_sqr()
        };
        let mut radiation = Vec::new();
        for (f, hz) in surface_hz.iter().enumerate() {
            let full = f < field_hz.len();
            let far = self.far_field(&g, &sides, &first.sides, f, surface_hz.len(), *hz, if full { 5.0 } else { 10.0 });
            // Everything is scaled from the pulse to a source able to deliver `power_w`.
            let scale = self.power_w / (first.side_source[f].norm_sqr() / (8.0 * r0));
            let through = scale * self.flux(&sides, &first.sides, f, surface_hz.len());
            let accepted = self.power_w * (1.0 - coefficient(*hz));
            radiation.push((*hz, full, far, scale, through, accepted));
        }
        let mut fields_report = Vec::new();
        let mut maps: Vec<(String, Vec<f64>)> = Vec::new();
        let mut pattern_text = String::from("frequency_hz,theta_deg,phi_deg,gain_dbi,gain_theta_dbi,gain_phi_dbi\n");
        let mut best = (0.0, 0.0);
        let bounds = [0, 1, 2].map(|b| (g.a[b].x[LAYER], g.a[b].x[n[b] - LAYER]));
        // Few enough cubes for the maps of all frequencies to stay a small file.
        let side = (4.0e5 / (2 * field_hz.len()) as f64).cbrt().floor().min(64.0);
        let step_m = bounds.iter().map(|(a, b)| b - a).fold(0.0, f64::max) / side;
        let image = bounds.map(|(a, b)| (((b - a) / step_m).ceil() as usize).clamp(1, 64));
        for (index, (hz, full, far, scale, through, accepted)) in radiation.iter().enumerate() {
            if !full {
                continue;
            }
            let volume = &first.volume[index];
            let scale_volume = self.power_w / (first.volume_source[index].norm_sqr() / (8.0 * r0));
            let heat = self.heat(&g, volume, &owner, &metal, &pec, &parts, *hz, scale_volume);
            let in_metal: f64 = heat.iter().zip(&parts).filter(|(_, p)| p.conductor.is_some()).map(|(w, _)| w).sum();
            let in_dielectric: f64 = heat.iter().sum::<f64>() - in_metal;
            let peak = far.intensity.iter().cloned().fold(0.0, f64::max) * scale;
            let total = integrate(far) * scale;
            let at = far.intensity.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)).map_or(0, |(i, _)| i);
            let (theta, phi) = (far.theta[at / far.phi.len()], far.phi[at % far.phi.len()]);
            let directivity = 4.0 * std::f64::consts::PI * peak / total.max(1e-300);
            // The metal's loss comes out of what is radiated, in proportion.
            let efficiency = (through / (accepted + in_metal).max(1e-300)).clamp(0.0, 1.0);
            let gain = directivity * efficiency;
            let realised = gain * accepted / self.power_w;
            if index == 0 {
                best = (10.0 * gain.max(1e-12).log10(), efficiency);
            }
            let isotropic = self.power_w * accepted.max(1e-300) / self.power_w / (4.0 * std::f64::consts::PI);
            let share = efficiency / (through / accepted.max(1e-300)).max(1e-300);
            for (i, u) in far.intensity.iter().enumerate() {
                let dbi = |u: f64| 10.0 * (u * scale * share / isotropic).max(1e-6).log10();
                let _ = writeln!(
                    pattern_text,
                    "{hz},{},{},{:.2},{:.2},{:.2}",
                    far.theta[i / far.phi.len()].to_degrees().round(),
                    far.phi[i % far.phi.len()].to_degrees().round(),
                    dbi(*u),
                    dbi(far.e_theta[i]),
                    dbi(far.e_phi[i])
                );
            }
            fields_report.push(json!({
                "frequency_hz": hz, "accepted_w": accepted, "radiated_w": accepted * efficiency, "efficiency": efficiency,
                "directivity_dbi": 10.0 * directivity.max(1e-12).log10(), "gain_dbi": 10.0 * gain.max(1e-12).log10(),
                "realised_gain_dbi": 10.0 * realised.max(1e-12).log10(),
                "peak_theta_deg": theta.to_degrees(), "peak_phi_deg": phi.to_degrees(),
                "heat_w": self.bodies.iter().zip(&heat).map(|(b, w)| (b.name.clone(), json!(w))).collect::<serde_json::Map<_, _>>(),
                "heat_in_dielectric_w": in_dielectric, "heat_in_metal_w": in_metal,
                "balance": (through + in_dielectric) / accepted.max(1e-300),
            }));
            // Field maps on even cubes around the bodies.
            let values = |first: usize| -> Vec<f64> {
                let mut out = Vec::with_capacity(image.iter().product());
                for k in 0..image[2] {
                    for j in 0..image[1] {
                        for i in 0..image[0] {
                            let p = [i, j, k];
                            let cell = [0, 1, 2].map(|b| {
                                let x = bounds[b].0 + (p[b] as f64 + 0.5) * step_m;
                                (g.a[b].x.partition_point(|v| *v <= x).max(1) - 1).min(n[b] - 1)
                            });
                            let at = g.at(cell[0], cell[1], cell[2]);
                            let sum: f64 = (0..3).map(|c| { let v = volume[first + c][at]; f64::from(v[0]).powi(2) + f64::from(v[1]).powi(2) }).sum();
                            out.push((0.5 * sum * scale_volume).sqrt());
                        }
                    }
                }
                out
            };
            maps.push((format!("e_v_per_m_{:.0}mhz", hz / 1e6), values(0)));
            maps.push((format!("h_a_per_m_{:.0}mhz", hz / 1e6), values(3)));
        }
        std::fs::write(out.join("pattern.csv"), pattern_text)?;
        m.files.push("pattern.csv".into());
        let mut text = String::from("<?xml version=\"1.0\"?>\n<VTKFile type=\"ImageData\" version=\"0.1\" byte_order=\"LittleEndian\">\n");
        let [ix, iy, iz] = image;
        let _ = writeln!(text, "<ImageData WholeExtent=\"0 {ix} 0 {iy} 0 {iz}\" Origin=\"{:e} {:e} {:e}\" Spacing=\"{step_m:e} {step_m:e} {step_m:e}\">", bounds[0].0, bounds[1].0, bounds[2].0);
        let _ = writeln!(text, "<Piece Extent=\"0 {ix} 0 {iy} 0 {iz}\">\n<CellData>");
        for (name, values) in &maps {
            let _ = writeln!(text, "<DataArray type=\"Float32\" Name=\"{name}\" format=\"ascii\">");
            for (i, v) in values.iter().enumerate() {
                let _ = write!(text, "{v:.3e}{}", if i % 16 == 15 { '\n' } else { ' ' });
            }
            text.push_str("\n</DataArray>\n");
        }
        text.push_str("</CellData>\n</Piece>\n</ImageData>\n</VTKFile>\n");
        std::fs::write(out.join("antenna.vti"), text)?;
        m.files.push("antenna.vti".into());

        let emission: Vec<_> = radiation
            .iter()
            .filter(|(_, full, ..)| !full)
            .map(|(hz, _, far, scale, through, accepted)| {
                let peak = far.intensity.iter().cloned().fold(0.0, f64::max) * scale;
                json!({
                    "frequency_hz": hz, "radiated_w": through, "accepted_w": accepted,
                    "efficiency": (through / accepted.max(1e-300)).clamp(0.0, 1.0),
                    // The rms field in the strongest direction, free space.
                    "field_v_per_m": (peak * ETA0).sqrt() / self.distance_m,
                })
            })
            .collect();
        let probe_scale: Vec<f64> = (0..band.len()).map(|f| (self.power_w / (first.source[f].norm_sqr() / (8.0 * r0))).sqrt()).collect();
        let worst = (0..band.len()).min_by(|a, b| s[source_port][0][*a].norm().total_cmp(&s[source_port][0][*b].norm())).unwrap_or(0);
        let deepest = 20.0 * s[source_port][0][worst].norm().max(1e-9).log10();
        let split = |v: &[Complex64]| json!([v.iter().map(|z| z.re).collect::<Vec<_>>(), v.iter().map(|z| z.im).collect::<Vec<_>>()]);
        let mut table = serde_json::Map::new();
        for (i, row) in s.iter().enumerate() {
            for (j, column) in excited.iter().zip(row) {
                table.insert(format!("s{}{}", i + 1, j + 1), split(column));
            }
        }
        let report = json!({
            "frequency_hz": band,
            "s": table,
            "ports": self.ports.iter().map(|p| json!({"name": p.name, "resistance_ohm": p.resistance_ohm, "excited": p.excited, "from_m": p.from_m, "to_m": p.to_m})).collect::<Vec<_>>(),
            "best_match": {"frequency_hz": band[worst], "s11_db": deepest},
            "power_w": self.power_w,
            "fields": fields_report,
            "emission": {"distance_m": self.distance_m, "points": emission},
            "probes": self.probes.iter().zip(&first.probes).map(|(p, v)| json!({
                "name": p.name, "position_m": p.position_m,
                "e_v_per_m": v.iter().zip(&probe_scale).map(|(z, k)| z.re * k / std::f64::consts::SQRT_2).collect::<Vec<_>>(),
            })).collect::<Vec<_>>(),
            "grid": {
                "cells": counts, "smallest_m": smallest, "largest_m": largest, "time_step_s": dt,
                "steps": runs.iter().map(|r| r.steps).collect::<Vec<_>>(), "energy_left_db": runs.iter().map(|r| r.left_db).collect::<Vec<_>>(),
            },
            "notes": notes,
        });
        super::domains::json(out, m, "antenna_report.json", &report)?;
        super::domains::metric(m, "best_match_hz", band[worst]);
        super::domains::metric(m, "best_match_s11_db", deepest);
        super::domains::metric(m, "gain_dbi", best.0);
        super::domains::metric(m, "efficiency_percent", 100.0 * best.1);
        super::domains::metric(m, "cells", cells as f64);
        super::domains::metric(m, "band_width_hz", matched(&band, &s[source_port][0]));
        Ok(())
    }

    /// The closed surface, two cells inside the absorbing layers.
    fn surface(&self, g: &Grid, n: [usize; 3]) -> Vec<Side> {
        let low = LAYER + 2;
        let mut sides = Vec::new();
        for axis in 0..3 {
            let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
            let (sa, su, sv) = (g.step(axis), g.step(u), g.step(v));
            for (at, outward) in [(low, -1.0), (n[axis] - low, 1.0)] {
                let (ru, rv) = (low..n[u] - low, low..n[v] - low);
                let mut tiles = Vec::with_capacity(ru.len() * rv.len());
                for (jv, q) in rv.clone().enumerate() {
                    for (iu, p) in ru.clone().enumerate() {
                        let o = at * sa + p * su + q * sv;
                        let four = |cross: usize| [o, o - sa, o + cross, o + cross - sa].map(|i| i as u32);
                        tiles.push(Tile {
                            u: iu,
                            v: jv,
                            area: g.a[u].size(p) * g.a[v].size(q),
                            // E_u runs along u at the two v nodes; H_u sits at u nodes, half-way in v.
                            e: [[o as u32, (o + sv) as u32], [o as u32, (o + su) as u32]],
                            h: [four(su), four(sv)],
                        });
                    }
                }
                sides.push(Side { axis, outward, at: g.a[axis].x[at], us: ru.map(|i| g.a[u].centre(i)).collect(), vs: rv.map(|i| g.a[v].centre(i)).collect(), tiles });
            }
        }
        sides
    }

    #[allow(clippy::too_many_arguments)]
    fn excite(
        &self,
        g: &Grid,
        ca: &Field,
        cb: &Field,
        gaps: &[Gap],
        port: usize,
        dt: f64,
        most: usize,
        band: &[f64],
        surface_hz: &[f64],
        field_hz: &[f64],
        sides: &[Side],
        probes: &[[usize; 3]],
        fields: bool,
        report: &mut dyn FnMut(usize, f64),
    ) -> Result<Run> {
        let tau = std::f64::consts::TAU;
        let zero = || -> Field { [vec![0.0; g.all], vec![0.0; g.all], vec![0.0; g.all]] };
        let (mut e, mut h) = (zero(), zero());
        let (mut me, mut mh) = (g.memory(), g.memory());
        let mid = self.mid_hz();
        // A Gaussian pulse on the mid-band carrier, 8 dB down at the band's ends.
        let width = 0.5 * (self.stop_hz - self.start_hz) / 1.36;
        let sigma = 1.0 / (tau * width.max(0.05 * mid));
        let t0 = 5.0 * sigma;
        let signal = |t: f64| (-(t - t0).powi(2) / (2.0 * sigma * sigma)).exp() * (tau * mid * (t - t0)).sin();
        let over = (2.0 * t0 / dt).ceil() as usize;
        let z = |n: usize| vec![c(0.0, 0.0); n];
        let mut run = Run {
            v: vec![z(band.len()); gaps.len()],
            source: z(band.len()),
            probes: vec![z(band.len()); probes.len()],
            sides: if fields { sides.iter().map(|s| vec![[[0.0; 2]; 4]; s.tiles.len() * surface_hz.len()]).collect() } else { Vec::new() },
            side_source: z(surface_hz.len()),
            volume: if fields { field_hz.iter().map(|_| std::array::from_fn(|_| vec![[0.0f32; 2]; g.all])).collect() } else { Vec::new() },
            volume_source: z(field_hz.len()),
            steps: 0,
            left_db: 0.0,
        };
        // Transforms are sampled well above the pulse's highest content.
        let every = ((1.0 / (12.0 * (self.stop_hz + width) * dt)) as usize).max(1);
        let every_port = (every / 4).max(1);
        let mut top = 0.0f64;
        let axis_n = [g.a[0].n, g.a[1].n, g.a[2].n];
        for n in 0..most {
            let dt32 = dt as f32;
            {
                let planes = g.planes(&mut h, &mut mh, &g.a[2].h);
                g.share(planes, &|p| g.step_h(p, &e, dt32));
            }
            let vs = signal((n as f64 + 0.5) * dt);
            let drop = |e: &Field, gap: &Gap| -gap.sign * gap.edges.iter().map(|(at, l, _)| f64::from(e[gap.axis][*at]) * l).sum::<f64>();
            let before: Vec<f64> = gaps.iter().map(|gap| drop(&e, gap)).collect();
            {
                let planes = g.planes(&mut e, &mut me, &g.a[2].e);
                g.share(planes, &|p| g.step_e(p, &h, ca, cb));
            }
            let gap = &gaps[port];
            for (at, _, push) in &gap.edges {
                e[gap.axis][*at] += push * vs as f32;
            }
            if n % every_port == 0 {
                let t = (n as f64 + 0.5) * dt;
                let volts: Vec<f64> = gaps.iter().zip(&before).map(|(gap, b)| 0.5 * (b + drop(&e, gap))).collect();
                let at_probe: Vec<f64> = probes
                    .iter()
                    .map(|p| {
                        // The magnitude is not linear, so the strongest component is followed.
                        let o = g.at(p[0], p[1], p[2]);
                        (0..3).map(|a| 0.5 * f64::from(e[a][o] + e[a][o - g.step(a)])).fold(0.0, |m: f64, v| if v.abs() > m.abs() { v } else { m })
                    })
                    .collect();
                for (f, hz) in band.iter().enumerate() {
                    let phase = Complex64::from_polar(1.0, -tau * hz * t);
                    run.source[f] += phase * vs;
                    for (sum, v) in run.v.iter_mut().zip(&volts) {
                        sum[f] += phase * *v;
                    }
                    for (sum, v) in run.probes.iter_mut().zip(&at_probe) {
                        sum[f] += phase * *v;
                    }
                }
            }
            if fields && n % every == 0 {
                let phases = |list: &[f64], t: f64| -> Vec<[f32; 2]> { list.iter().map(|hz| { let (s, c) = (tau * hz * t).sin_cos(); [c as f32, -s as f32] }).collect() };
                let (te, th) = ((n + 1) as f64 * dt, (n as f64 + 0.5) * dt);
                let (pe, ph) = (phases(surface_hz, te), phases(surface_hz, th));
                for (f, hz) in surface_hz.iter().enumerate() {
                    run.side_source[f] += Complex64::from_polar(1.0, -tau * hz * th) * signal(th);
                }
                let nf = surface_hz.len();
                std::thread::scope(|scope| {
                    for (side, store) in sides.iter().zip(run.sides.iter_mut()) {
                        let (e, h, pe, ph) = (&e, &h, &pe, &ph);
                        scope.spawn(move || {
                            let (u, v) = ((side.axis + 1) % 3, (side.axis + 2) % 3);
                            for (tile, sums) in side.tiles.iter().zip(store.chunks_exact_mut(nf)) {
                                let two = |f: &[f32], i: &[u32; 2]| 0.5 * (f[i[0] as usize] + f[i[1] as usize]);
                                let four = |f: &[f32], i: &[u32; 4]| 0.25 * i.iter().map(|i| f[*i as usize]).sum::<f32>();
                                let value = [two(&e[u], &tile.e[0]), two(&e[v], &tile.e[1]), four(&h[u], &tile.h[0]), four(&h[v], &tile.h[1])];
                                for (sum, (a, b)) in sums.iter_mut().zip(pe.iter().zip(ph)) {
                                    for (k, x) in value.iter().enumerate() {
                                        let p = if k < 2 { a } else { b };
                                        sum[k][0] += x * p[0];
                                        sum[k][1] += x * p[1];
                                    }
                                }
                            }
                        });
                    }
                });
                let (pe, ph) = (phases(field_hz, te), phases(field_hz, th));
                for (f, hz) in field_hz.iter().enumerate() {
                    run.volume_source[f] += Complex64::from_polar(1.0, -tau * hz * th) * signal(th);
                }
                std::thread::scope(|scope| {
                    for (f, volume) in run.volume.iter_mut().enumerate() {
                        for (k, store) in volume.iter_mut().enumerate() {
                            let (from, p) = if k < 3 { (&e[k], pe[f]) } else { (&h[k - 3], ph[f]) };
                            scope.spawn(move || {
                                for (sum, x) in store.iter_mut().zip(from) {
                                    sum[0] += x * p[0];
                                    sum[1] += x * p[1];
                                }
                            });
                        }
                    }
                });
            }
            run.steps = n + 1;
            if n % 100 == 99 {
                // Sampled every other plane; only the ratio counts.
                let square = |f: &Field| -> f64 { (0..=axis_n[2]).step_by(2).map(|k| { let r = k * g.plane..(k + 1) * g.plane; f.iter().map(|v| v[r.clone()].iter().map(|x| x * x).sum::<f32>()).sum::<f32>() }).map(f64::from).sum() };
                let energy = EPS0 * square(&e) + MU0 * square(&h);
                require(energy.is_finite(), "the field stopped being finite; the run diverged")?;
                top = top.max(energy);
                run.left_db = 10.0 * (energy / top.max(1e-300)).max(1e-30).log10();
                report(n + 1, run.left_db);
                if n > over && run.left_db <= -self.settle_db {
                    break;
                }
            }
        }
        let k = every_port as f64 * dt;
        run.v.iter_mut().chain(run.probes.iter_mut()).chain(std::iter::once(&mut run.source)).flatten().for_each(|v| *v *= k);
        let k = every as f64 * dt;
        run.side_source.iter_mut().chain(run.volume_source.iter_mut()).for_each(|v| *v *= k);
        let k = k as f32;
        run.sides.iter_mut().flatten().flatten().flatten().for_each(|v| *v *= k);
        run.volume.iter_mut().flatten().flatten().flatten().for_each(|v| *v *= k);
        Ok(run)
    }

    /// Power through the closed surface, for the pulse's spectrum.
    fn flux(&self, sides: &[Side], store: &[SideField], f: usize, nf: usize) -> f64 {
        sides
            .iter()
            .zip(store)
            .map(|(side, sums)| {
                let through: f64 = side
                    .tiles
                    .iter()
                    .enumerate()
                    .map(|(i, tile)| {
                        let [eu, ev, hu, hv] = sums[i * nf + f].map(|v| c(f64::from(v[0]), f64::from(v[1])));
                        0.5 * (eu * hv.conj() - ev * hu.conj()).re * tile.area
                    })
                    .sum();
                through * side.outward
            })
            .sum()
    }

    #[allow(clippy::too_many_arguments)]
    fn far_field(&self, g: &Grid, sides: &[Side], store: &[SideField], f: usize, nf: usize, hz: f64, step_deg: f64) -> Far {
        let k = std::f64::consts::TAU * hz / C0;
        let rows = (180.0 / step_deg) as usize + 1;
        let columns = (360.0 / step_deg) as usize;
        let theta: Vec<f64> = (0..rows).map(|i| (i as f64 * step_deg).to_radians()).collect();
        let phi: Vec<f64> = (0..columns).map(|i| (i as f64 * step_deg).to_radians()).collect();
        let middle = [0, 1, 2].map(|a: usize| 0.5 * (g.a[a].x[0] + g.a[a].x[g.a[a].n]));
        let direction = |t: f64, p: f64| -> [f64; 3] {
            let r = [t.sin() * p.cos(), t.sin() * p.sin(), t.cos()];
            let mut big_n = [c(0.0, 0.0); 3];
            let mut big_l = [c(0.0, 0.0); 3];
            for (side, sums) in sides.iter().zip(store) {
                let (u, v) = ((side.axis + 1) % 3, (side.axis + 2) % 3);
                let table = |list: &[f64], a: usize| -> Vec<Complex64> { list.iter().map(|x| Complex64::from_polar(1.0, k * r[a] * (x - middle[a]))).collect() };
                let (pu, pv) = (table(&side.us, u), table(&side.vs, v));
                let depth = Complex64::from_polar(side.outward, k * r[side.axis] * (side.at - middle[side.axis]));
                let mut sum = [c(0.0, 0.0); 4];
                for (i, tile) in side.tiles.iter().enumerate() {
                    let phase = pu[tile.u] * pv[tile.v] * tile.area;
                    for (s, x) in sum.iter_mut().zip(&sums[i * nf + f]) {
                        *s += phase * c(f64::from(x[0]), f64::from(x[1]));
                    }
                }
                let [eu, ev, hu, hv] = sum.map(|s| s * depth);
                // J = n × H, M = -n × E, with n along the axis and (axis, u, v) right-handed.
                big_n[u] -= hv;
                big_n[v] += hu;
                big_l[u] += ev;
                big_l[v] -= eu;
            }
            let t_hat = [t.cos() * p.cos(), t.cos() * p.sin(), -t.sin()];
            let p_hat = [-p.sin(), p.cos(), 0.0];
            let dot = |a: &[Complex64; 3], b: &[f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            let q = k / (4.0 * std::f64::consts::PI);
            let along_theta = q * (dot(&big_l, &p_hat) + ETA0 * dot(&big_n, &t_hat)).norm();
            let along_phi = q * (dot(&big_l, &t_hat) - ETA0 * dot(&big_n, &p_hat)).norm();
            let (a, b) = (along_theta.powi(2) / (2.0 * ETA0), along_phi.powi(2) / (2.0 * ETA0));
            [a + b, a, b]
        };
        let mut all = vec![[0.0; 3]; rows * columns];
        let size = rows.div_ceil(g.threads) * columns;
        std::thread::scope(|scope| {
            for (part, chunk) in all.chunks_mut(size).enumerate() {
                let (theta, phi, direction) = (&theta, &phi, &direction);
                scope.spawn(move || {
                    for (i, out) in chunk.iter_mut().enumerate() {
                        let at = part * size + i;
                        *out = direction(theta[at / columns], phi[at % columns]);
                    }
                });
            }
        });
        Far { theta, phi, intensity: all.iter().map(|v| v[0]).collect(), e_theta: all.iter().map(|v| v[1]).collect(), e_phi: all.iter().map(|v| v[2]).collect() }
    }

    /// Power turned into heat in each body, W.
    #[allow(clippy::too_many_arguments)]
    fn heat(&self, g: &Grid, volume: &[Vec<[f32; 2]>; 6], owner: &[u16], metal: &[u16], pec: &[Vec<u16>; 3], parts: &[Part], hz: f64, scale: f64) -> Vec<f64> {
        let square = |component: usize, at: usize| { let v = volume[component][at]; f64::from(v[0]).powi(2) + f64::from(v[1]).powi(2) };
        let mut out = vec![0.0; parts.len()];
        let n = [g.a[0].n, g.a[1].n, g.a[2].n];
        for k in LAYER..n[2] - LAYER {
            for j in LAYER..n[1] - LAYER {
                for i in LAYER..n[0] - LAYER {
                    let at = g.at(i, j, k);
                    let place = [i, j, k];
                    if owner[at] != 0 && metal[at] == 0 {
                        let index = owner[at] as usize - 1;
                        let mut sum = 0.0;
                        for axis in 0..3 {
                            let (su, sv) = (g.step((axis + 1) % 3), g.step((axis + 2) % 3));
                            sum += 0.25 * [at, at + su, at + sv, at + su + sv].iter().map(|e| square(axis, *e)).sum::<f64>();
                        }
                        out[index] += 0.5 * parts[index].sigma * sum * g.a[0].size(i) * g.a[1].size(j) * g.a[2].size(k) * scale;
                    }
                    // The cell's three lower faces, where all four edges lie in metal.
                    for axis in 0..3 {
                        let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
                        let (sa, su, sv) = (g.step(axis), g.step(u), g.step(v));
                        let id = pec[u][at];
                        if id == 0 || pec[u][at + sv] == 0 || pec[v][at] == 0 || pec[v][at + su] == 0 {
                            continue;
                        }
                        let index = id as usize - 1;
                        let Some(sigma) = parts[index].conductor else { continue };
                        let resistance = (std::f64::consts::PI * hz * MU0 / sigma).sqrt();
                        let area = g.a[u].size(place[u]) * g.a[v].size(place[v]);
                        for side in [at, at - sa] {
                            if metal[side] != 0 {
                                continue;
                            }
                            let tangential = 0.5 * (square(3 + u, side) + square(3 + u, side + su)) + 0.5 * (square(3 + v, side) + square(3 + v, side + sv));
                            out[index] += 0.5 * resistance * tangential * area * scale;
                        }
                    }
                }
            }
        }
        out
    }
}

/// The far field's total power: the intensity over all directions.
fn integrate(far: &Far) -> f64 {
    let (rows, columns) = (far.theta.len(), far.phi.len());
    let d = std::f64::consts::PI / (rows - 1) as f64;
    (0..rows)
        .map(|i| {
            let (a, b) = ((far.theta[i] - 0.5 * d).max(0.0), (far.theta[i] + 0.5 * d).min(std::f64::consts::PI));
            let ring: f64 = far.intensity[i * columns..(i + 1) * columns].iter().sum();
            (a.cos() - b.cos()) * ring * std::f64::consts::TAU / columns as f64
        })
        .sum()
}

/// Width of the band around the best match in which S11 stays under -10 dB, Hz.
fn matched(band: &[f64], s: &[Complex64]) -> f64 {
    let db: Vec<f64> = s.iter().map(|v| 20.0 * v.norm().max(1e-9).log10()).collect();
    let Some(at) = (0..db.len()).min_by(|a, b| db[*a].total_cmp(&db[*b])) else { return 0.0 };
    if db[at] > -10.0 {
        return 0.0;
    }
    let cross = |i: usize, j: usize| band[i] + (band[j] - band[i]) * (-10.0 - db[i]) / (db[j] - db[i]);
    let (mut low, mut high) = (at, at);
    while low > 0 && db[low - 1] <= -10.0 {
        low -= 1;
    }
    while high + 1 < db.len() && db[high + 1] <= -10.0 {
        high += 1;
    }
    let a = if low > 0 { cross(low - 1, low) } else { band[0] };
    let b = if high + 1 < db.len() { cross(high, high + 1) } else { band[high] };
    b - a
}
