//! Natural frequencies and mode shapes of solid bodies (`structural_modal3d_v1`): the walls of a
//! casing, a bracket, a board on its standoffs.
//!
//! The bodies are rasterised on a cubic grid. Each solid cell is an eight-node hexahedral element
//! with incompatible (bubble) modes, so a wall only one cell thick still bends with nearly its
//! true stiffness. Bodies that touch share nodes, so they are bonded. Supports hold every node of
//! a named body or every node inside a box. The stiffness and the consistent mass are assembled
//! over the free nodes; the shifted stiffness is factored exactly (sparse Cholesky, nodes in
//! nested-dissection order along the grid), and subspace iteration with Rayleigh–Ritz finds the
//! lowest modes. Rigid-body modes (an unsupported model) are counted and left out.
//!
//! With forces and probes, the run also gives the frequency response by modal superposition with
//! modal damping: how much each probe point moves and accelerates per newton of force, and its
//! resonance peaks with their quality factor.
use super::{bodies::SurfaceBody, poly::PolyMeshSpec, RunManifest};
use crate::{core::Vec3, require, Result, SolverError};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::{collections::BTreeMap, f64::consts::PI, fmt::Write as _, path::Path};

pub const MAX_BODIES: usize = 64;
pub const MAX_GRID_CELLS: usize = 4_000_000;
pub const MAX_CELLS_PER_AXIS: usize = 1024;
pub const MAX_FREE_NODES: usize = 150_000;
pub const MAX_FACTOR_ENTRIES: usize = 150_000_000;
pub const MAX_MODES: usize = 50;
pub const MAX_SUPPORTS: usize = 64;
pub const MAX_FORCES: usize = 16;
pub const MAX_PROBES: usize = 64;
pub const MAX_FRF_POINTS: usize = 4000;
pub const MAX_ITERATIONS: usize = 300;
/// Rigid-body modes looked for besides the requested ones.
const RIGID_ALLOWANCE: usize = 6;
/// The shift of the factored matrix, K + (2π · 10 Hz)² M, positive definite without supports.
const SHIFT_HZ: f64 = 10.0;
const TOLERANCE: f64 = 1e-6;
const NONE: usize = usize::MAX;

/// An isotropic, linear elastic material.
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Material {
    pub young_modulus_pa: f64,
    pub poisson_ratio: f64,
    pub density_kg_per_m3: f64,
}
impl Default for Material {
    /// Structural steel.
    fn default() -> Self {
        Self { young_modulus_pa: 200e9, poisson_ratio: 0.3, density_kg_per_m3: 7850.0 }
    }
}
impl Material {
    fn check(&self, what: &str) -> Result<()> {
        require(
            self.young_modulus_pa.is_finite() && self.young_modulus_pa > 0.0 && self.young_modulus_pa <= 1e13,
            format!("{what}: Young's modulus must be above 0 and at most 1e13 Pa"),
        )?;
        require(self.poisson_ratio.is_finite() && (0.0..=0.49).contains(&self.poisson_ratio), format!("{what}: Poisson's ratio must be 0 to 0.49"))?;
        require(
            self.density_kg_per_m3.is_finite() && self.density_kg_per_m3 > 0.0 && self.density_kg_per_m3 <= 1e5,
            format!("{what}: density must be above 0 and at most 1e5 kg/m³"),
        )
    }
}

/// What holds the model still: every node of a body, or every node inside a box.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Support {
    Body { name: String, body: String },
    Box { name: String, min_m: [f64; 3], max_m: [f64; 3] },
}
impl Support {
    pub fn name(&self) -> &str {
        match self {
            Self::Body { name, .. } | Self::Box { name, .. } => name,
        }
    }
}

/// A harmonic force at a point (on the nearest free node), all forces in phase.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Force {
    pub name: String,
    pub position_m: [f64; 3],
    pub direction: [f64; 3],
    #[serde(default = "one")]
    pub amplitude_n: f64,
}

/// A point whose motion is reported (an accelerometer): along a direction, or its full motion.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Probe {
    pub name: String,
    pub position_m: [f64; 3],
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub direction: Option<[f64; 3]>,
}

/// The frequencies of the response: evenly spaced, with every mode's own frequency added.
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
#[serde(default, deny_unknown_fields)]
pub struct FrfSettings {
    pub start_hz: f64,
    /// By default 1.2 times the highest mode found.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stop_hz: Option<f64>,
    pub points: usize,
}
impl Default for FrfSettings {
    fn default() -> Self {
        Self { start_hz: 0.0, stop_hz: None, points: 1000 }
    }
}

fn one() -> f64 {
    1.0
}
fn ten() -> usize {
    10
}
fn one_hz() -> f64 {
    1.0
}
fn damping() -> f64 {
    0.02
}
fn twelve() -> usize {
    12
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct StructuralModal3dCase {
    /// The side of a grid cell, m. Walls should be at least one cell thick.
    pub cell_m: f64,
    /// Closed surfaces in metres; the grid covers their bounding box.
    pub bodies: Vec<SurfaceBody>,
    #[serde(default)]
    pub default_material: Material,
    /// Per-body materials, replacing `default_material` for the bodies named.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub materials: BTreeMap<String, Material>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub supports: Vec<Support>,
    /// How many elastic modes to find.
    #[serde(default = "ten")]
    pub modes: usize,
    /// Modes below this frequency are rigid-body motion and are left out.
    #[serde(default = "one_hz")]
    pub rigid_below_hz: f64,
    /// Modal damping ratio of every mode (0.02 is 2 % of critical).
    #[serde(default = "damping")]
    pub damping_ratio: f64,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub forces: Vec<Force>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub probes: Vec<Probe>,
    #[serde(default)]
    pub frf: FrfSettings,
    /// How many mode shapes go into `modes.vti`.
    #[serde(default = "twelve")]
    pub map_modes: usize,
}

/// The grid over the bodies: its origin (the bounding box's low corner) and cells per axis.
struct Grid {
    origin: [f64; 3],
    dims: [usize; 3],
    h: f64,
}
impl Grid {
    fn node(&self, i: usize, j: usize, k: usize) -> usize {
        (k * (self.dims[1] + 1) + j) * (self.dims[0] + 1) + i
    }
    fn node_ijk(&self, g: usize) -> [usize; 3] {
        let nx = self.dims[0] + 1;
        let ny = self.dims[1] + 1;
        [g % nx, (g / nx) % ny, g / (nx * ny)]
    }
    fn node_m(&self, g: usize) -> [f64; 3] {
        let ijk = self.node_ijk(g);
        [0, 1, 2].map(|a| self.origin[a] + ijk[a] as f64 * self.h)
    }
    fn cell_nodes(&self, cell: usize) -> [usize; 8] {
        let [nx, ny, _] = self.dims;
        let (i, j, k) = (cell % nx, (cell / nx) % ny, cell / (nx * ny));
        let mut out = [0; 8];
        for (l, o) in out.iter_mut().enumerate() {
            *o = self.node(i + (l & 1), j + ((l >> 1) & 1), k + ((l >> 2) & 1));
        }
        out
    }
}

fn unit(v: [f64; 3], what: &str) -> Result<[f64; 3]> {
    let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    require(v.iter().all(|x| x.is_finite()) && n > 1e-12, format!("{what} needs a non-zero direction"))?;
    Ok(v.map(|x| x / n))
}

fn finite_point(p: &[f64; 3], what: &str) -> Result<()> {
    require(p.iter().all(|x| x.is_finite() && x.abs() < 1e6), format!("{what} needs a finite position in metres"))
}

/// Most cells, and most values over all fields, of the mode shapes' image.
const MAX_MAP_CELLS: usize = 200_000;
const MAX_MAP_VALUES: usize = 900_000;

/// The fewest cells each way per block of the mode shapes' image that keep it within bounds.
fn map_step(dims: [usize; 3], fields: usize) -> usize {
    let fits = |step: usize| {
        let blocks: usize = dims.iter().map(|n| n.div_ceil(step)).product();
        blocks <= MAX_MAP_CELLS && blocks.saturating_mul(fields) <= MAX_MAP_VALUES
    };
    let mut step = 1;
    while !fits(step) && step < 1024 {
        step += 1;
    }
    step
}

impl StructuralModal3dCase {
    fn grid(&self) -> Result<Grid> {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for b in &self.bodies {
            for v in &b.vertices {
                for a in 0..3 {
                    lo[a] = lo[a].min(v[a]);
                    hi[a] = hi[a].max(v[a]);
                }
            }
        }
        require(lo.iter().chain(&hi).all(|v| v.is_finite()), "the bodies need finite vertices")?;
        let h = self.cell_m;
        let mut dims = [1usize; 3];
        for a in 0..3 {
            let n = ((hi[a] - lo[a]) / h - 1e-9).ceil().max(1.0);
            require(
                n <= MAX_CELLS_PER_AXIS as f64,
                format!("the bodies span {n:.0} cells along an axis; at most {MAX_CELLS_PER_AXIS} (use larger cells)"),
            )?;
            dims[a] = n as usize;
        }
        let cells = dims[0] * dims[1] * dims[2];
        require(cells <= MAX_GRID_CELLS, format!("the grid has {cells} cells; at most {MAX_GRID_CELLS} (use larger cells)"))?;
        Ok(Grid { origin: lo, dims, h })
    }

    pub fn check(&self) -> Result<()> {
        require(self.cell_m.is_finite() && self.cell_m > 0.0 && self.cell_m <= 10.0, "cell_m must be above 0 and at most 10 m")?;
        require(!self.bodies.is_empty() && self.bodies.len() <= MAX_BODIES, format!("a modal study needs 1 to {MAX_BODIES} bodies"))?;
        let mut names = std::collections::BTreeSet::new();
        for b in &self.bodies {
            require(!b.name.trim().is_empty() && names.insert(b.name.as_str()), "every body needs its own non-empty name")?;
            b.validate()?;
        }
        self.default_material.check("the default material")?;
        for (body, m) in &self.materials {
            require(names.contains(body.as_str()), format!("the material for {body} names no body"))?;
            m.check(body)?;
        }
        require(self.supports.len() <= MAX_SUPPORTS, format!("at most {MAX_SUPPORTS} supports"))?;
        let mut support_names = std::collections::BTreeSet::new();
        for s in &self.supports {
            require(!s.name().trim().is_empty() && support_names.insert(s.name()), "every support needs its own non-empty name")?;
            match s {
                Support::Body { body, name } => require(names.contains(body.as_str()), format!("support {name} names no body ({body})"))?,
                Support::Box { min_m, max_m, name } => {
                    finite_point(min_m, name)?;
                    finite_point(max_m, name)?;
                    require((0..3).all(|a| min_m[a] <= max_m[a]), format!("support {name}: each min_m must be at most its max_m"))?;
                }
            }
        }
        require((1..=MAX_MODES).contains(&self.modes), format!("modes must be 1 to {MAX_MODES}"))?;
        require(self.map_modes <= MAX_MODES, format!("map_modes must be at most {MAX_MODES}"))?;
        require(self.rigid_below_hz.is_finite() && (0.0..=1e5).contains(&self.rigid_below_hz), "rigid_below_hz must be 0 to 1e5")?;
        require(self.damping_ratio.is_finite() && (1e-5..=0.5).contains(&self.damping_ratio), "damping_ratio must be 1e-5 to 0.5")?;
        require(self.forces.len() <= MAX_FORCES && self.probes.len() <= MAX_PROBES, format!("at most {MAX_FORCES} forces and {MAX_PROBES} probes"))?;
        let mut point_names = std::collections::BTreeSet::new();
        for f in &self.forces {
            require(!f.name.trim().is_empty() && point_names.insert(f.name.as_str()), "every force and probe needs its own non-empty name")?;
            finite_point(&f.position_m, &f.name)?;
            unit(f.direction, &f.name)?;
            require(
                f.amplitude_n.is_finite() && f.amplitude_n != 0.0 && f.amplitude_n.abs() <= 1e9,
                format!("force {} needs a non-zero amplitude of at most 1e9 N", f.name),
            )?;
        }
        for p in &self.probes {
            require(!p.name.trim().is_empty() && point_names.insert(p.name.as_str()), "every force and probe needs its own non-empty name")?;
            finite_point(&p.position_m, &p.name)?;
            if let Some(d) = p.direction {
                unit(d, &p.name)?;
            }
        }
        let frf = &self.frf;
        require((2..=MAX_FRF_POINTS).contains(&frf.points), format!("frf.points must be 2 to {MAX_FRF_POINTS}"))?;
        require(frf.start_hz.is_finite() && (0.0..1e7).contains(&frf.start_hz), "frf.start_hz must be 0 to 1e7")?;
        if let Some(stop) = frf.stop_hz {
            require(stop.is_finite() && stop > frf.start_hz && stop <= 1e7, "frf.stop_hz must be above start_hz and at most 1e7")?;
        }
        self.grid().map(|_| ())
    }
}

// ---------------------------------------------------------------------------------------------
// The element: an eight-node cube of side h with nine incompatible modes, condensed.

/// Stiffness of a cube element (24 × 24, row-major; dof 3·node + component, node = i + 2j + 4k).
fn hex_stiffness(h: f64, m: &Material) -> Result<Vec<f64>> {
    let (e, nu) = (m.young_modulus_pa, m.poisson_ratio);
    let lambda = e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let mu = e / (2.0 * (1.0 + nu));
    let mut d = [[0.0f64; 6]; 6];
    for a in 0..3 {
        for b in 0..3 {
            d[a][b] = if a == b { lambda + 2.0 * mu } else { lambda };
        }
        d[a + 3][a + 3] = mu;
    }
    const N: usize = 33;
    let mut k = vec![0.0f64; N * N];
    let g = 1.0 / 3.0f64.sqrt();
    let s = 2.0 / h;
    let det = (h / 2.0).powi(3);
    for gp in 0..8 {
        let x = [if gp & 1 == 0 { -g } else { g }, if gp & 2 == 0 { -g } else { g }, if gp & 4 == 0 { -g } else { g }];
        // Gradients of the 8 nodal and 3 bubble functions.
        let mut grads = [[0.0f64; 3]; 11];
        for (l, gr) in grads.iter_mut().enumerate().take(8) {
            let c = [if l & 1 == 0 { -1.0 } else { 1.0 }, if l & 2 == 0 { -1.0 } else { 1.0 }, if l & 4 == 0 { -1.0 } else { 1.0 }];
            let f = [0, 1, 2].map(|a| 1.0 + x[a] * c[a]);
            *gr = [s * c[0] * f[1] * f[2] / 8.0, s * c[1] * f[0] * f[2] / 8.0, s * c[2] * f[0] * f[1] / 8.0];
        }
        for a in 0..3 {
            grads[8 + a][a] = s * (-2.0 * x[a]);
        }
        // Strain-displacement columns: [exx, eyy, ezz, gxy, gyz, gzx].
        let mut b = vec![[0.0f64; 6]; N];
        for (f, gr) in grads.iter().enumerate() {
            for c in 0..3 {
                let col = if f < 8 { 3 * f + c } else { 24 + 3 * (f - 8) + c };
                let mut v = [0.0; 6];
                match c {
                    0 => {
                        v[0] = gr[0];
                        v[3] = gr[1];
                        v[5] = gr[2];
                    }
                    1 => {
                        v[1] = gr[1];
                        v[3] = gr[0];
                        v[4] = gr[2];
                    }
                    _ => {
                        v[2] = gr[2];
                        v[4] = gr[1];
                        v[5] = gr[0];
                    }
                }
                b[col] = v;
            }
        }
        let db: Vec<[f64; 6]> = b
            .iter()
            .map(|col| {
                let mut out = [0.0; 6];
                for (r, o) in out.iter_mut().enumerate() {
                    *o = (0..6).map(|q| d[r][q] * col[q]).sum();
                }
                out
            })
            .collect();
        for i in 0..N {
            for j in 0..N {
                k[i * N + j] += det * (0..6).map(|q| b[i][q] * db[j][q]).sum::<f64>();
            }
        }
    }
    // Static condensation of the bubbles: K = Kuu − Kua Kaa⁻¹ Kau.
    let kaa: Vec<f64> = (0..9).flat_map(|i| (0..9).map(move |j| (i, j))).map(|(i, j)| k[(24 + i) * N + 24 + j]).collect();
    let mut x = vec![0.0f64; 9 * 24];
    for col in 0..24 {
        let rhs: Vec<f64> = (0..9).map(|i| k[(24 + i) * N + col]).collect();
        let sol = crate::core::dense_solve(&kaa, &rhs)?;
        for i in 0..9 {
            x[i * 24 + col] = sol[i];
        }
    }
    let mut out = vec![0.0f64; 24 * 24];
    for i in 0..24 {
        for j in 0..24 {
            let corr: f64 = (0..9).map(|a| k[i * N + 24 + a] * x[a * 24 + j]).sum();
            out[i * 24 + j] = k[i * N + j] - corr;
        }
    }
    // Exactly symmetric.
    for i in 0..24 {
        for j in 0..i {
            let v = 0.5 * (out[i * 24 + j] + out[j * 24 + i]);
            out[i * 24 + j] = v;
            out[j * 24 + i] = v;
        }
    }
    Ok(out)
}

/// The consistent mass of a unit-density cube of side h between nodes (8 × 8); each displacement
/// component has the same.
fn hex_mass(h: f64) -> [[f64; 8]; 8] {
    let mut m = [[0.0; 8]; 8];
    for (a, row) in m.iter_mut().enumerate() {
        for (b, v) in row.iter_mut().enumerate() {
            let mut p = h * h * h;
            for bit in [1, 2, 4] {
                p *= if (a & bit) == (b & bit) { 2.0 / 6.0 } else { 1.0 / 6.0 };
            }
            *v = p;
        }
    }
    m
}

// ---------------------------------------------------------------------------------------------
// Matrices over the free nodes: 3 × 3 blocks between neighbouring nodes.

struct BlockMatrix {
    /// Per node, its neighbours (sorted, itself included) and one block per neighbour.
    offsets: Vec<usize>,
    columns: Vec<u32>,
    blocks: Vec<[f64; 9]>,
}
impl BlockMatrix {
    fn position(&self, a: usize, b: usize) -> Option<usize> {
        let row = &self.columns[self.offsets[a]..self.offsets[a + 1]];
        row.binary_search(&(b as u32)).ok().map(|p| self.offsets[a] + p)
    }
    /// y = A x for `p` vectors stored row-major (dof-major, p values per dof).
    fn apply(&self, x: &[f64], p: usize) -> Vec<f64> {
        let nodes = self.offsets.len() - 1;
        let mut y = vec![0.0f64; nodes * 3 * p];
        for a in 0..nodes {
            for q in self.offsets[a]..self.offsets[a + 1] {
                let b = self.columns[q] as usize;
                let blk = &self.blocks[q];
                for c in 0..3 {
                    let out = &mut y[(3 * a + c) * p..(3 * a + c + 1) * p];
                    for d in 0..3 {
                        let w = blk[3 * c + d];
                        if w == 0.0 {
                            continue;
                        }
                        let xin = &x[(3 * b + d) * p..(3 * b + d + 1) * p];
                        for (o, v) in out.iter_mut().zip(xin) {
                            *o += w * v;
                        }
                    }
                }
            }
        }
        y
    }
}

// ---------------------------------------------------------------------------------------------
// Sparse Cholesky, left-looking, columns in the order given.

struct Cholesky {
    starts: Vec<usize>,
    rows: Vec<u32>,
    values: Vec<f64>,
}
impl Cholesky {
    /// Factors a symmetric positive definite matrix given by its lower columns (each column's
    /// rows ascending, the diagonal first).
    fn factor(starts: &[usize], rows: &[u32], values: &[f64]) -> Result<Self> {
        let n = starts.len() - 1;
        // The structure: a column's rows are its own below the diagonal and its children's.
        let mut l_starts = vec![0usize; n + 1];
        let mut l_rows: Vec<u32> = Vec::new();
        let mut children: Vec<Vec<u32>> = vec![Vec::new(); n];
        let mut mark = vec![NONE; n];
        let mut s: Vec<u32> = Vec::new();
        for j in 0..n {
            l_starts[j] = l_rows.len();
            s.clear();
            mark[j] = j;
            for &i in &rows[starts[j]..starts[j + 1]] {
                let i = i as usize;
                if i > j && mark[i] != j {
                    mark[i] = j;
                    s.push(i as u32);
                }
            }
            for &c in &std::mem::take(&mut children[j]) {
                let c = c as usize;
                for p in l_starts[c] + 1..l_starts[c + 1] {
                    let i = l_rows[p] as usize;
                    if i != j && mark[i] != j {
                        mark[i] = j;
                        s.push(i as u32);
                    }
                }
            }
            s.sort_unstable();
            l_rows.push(j as u32);
            l_rows.extend_from_slice(&s);
            if l_rows.len() > MAX_FACTOR_ENTRIES {
                return Err(SolverError::InvalidInput(format!(
                    "the factor would hold more than {MAX_FACTOR_ENTRIES} values; use larger cells or fewer bodies"
                )));
            }
            if let Some(&parent) = s.first() {
                children[parent as usize].push(j as u32);
            }
        }
        l_starts[n] = l_rows.len();
        drop(children);
        drop(mark);
        // The values, column by column, each updated by the earlier columns reaching its row.
        let mut l_values = vec![0.0f64; l_rows.len()];
        let mut x = vec![0.0f64; n];
        let mut head = vec![NONE; n];
        let mut next = vec![NONE; n];
        let mut pointer = vec![0usize; n];
        for j in 0..n {
            for p in starts[j]..starts[j + 1] {
                x[rows[p] as usize] = values[p];
            }
            let diagonal = x[j];
            let mut k = std::mem::replace(&mut head[j], NONE);
            while k != NONE {
                let following = next[k];
                let p0 = pointer[k];
                let ljk = l_values[p0];
                for p in p0..l_starts[k + 1] {
                    x[l_rows[p] as usize] -= l_values[p] * ljk;
                }
                pointer[k] = p0 + 1;
                if p0 + 1 < l_starts[k + 1] {
                    let r = l_rows[p0 + 1] as usize;
                    next[k] = head[r];
                    head[r] = k;
                }
                k = following;
            }
            let d = x[j];
            if !(d.is_finite() && d > 1e-13 * diagonal.abs()) {
                return Err(SolverError::NumericalFailure("the stiffness matrix is not positive definite".into()));
            }
            let ljj = d.sqrt();
            l_values[l_starts[j]] = ljj;
            x[j] = 0.0;
            for p in l_starts[j] + 1..l_starts[j + 1] {
                let r = l_rows[p] as usize;
                l_values[p] = x[r] / ljj;
                x[r] = 0.0;
            }
            if l_starts[j] + 1 < l_starts[j + 1] {
                pointer[j] = l_starts[j] + 1;
                let r = l_rows[pointer[j]] as usize;
                next[j] = head[r];
                head[r] = j;
            }
        }
        Ok(Self { starts: l_starts, rows: l_rows, values: l_values })
    }

    fn entries(&self) -> usize {
        self.rows.len()
    }

    /// Solves L Lᵀ x = b in place for `p` right-hand sides stored row-major.
    fn solve(&self, b: &mut [f64], p: usize) {
        let n = self.starts.len() - 1;
        let mut y = vec![0.0f64; p];
        for j in 0..n {
            let s = self.starts[j];
            let d = self.values[s];
            for (q, yq) in y.iter_mut().enumerate() {
                *yq = b[j * p + q] / d;
                b[j * p + q] = *yq;
            }
            for e in s + 1..self.starts[j + 1] {
                let i = self.rows[e] as usize;
                let l = self.values[e];
                for (bq, yq) in b[i * p..(i + 1) * p].iter_mut().zip(&y) {
                    *bq -= l * yq;
                }
            }
        }
        for j in (0..n).rev() {
            let s = self.starts[j];
            y.copy_from_slice(&b[j * p..(j + 1) * p]);
            for e in s + 1..self.starts[j + 1] {
                let i = self.rows[e] as usize;
                let l = self.values[e];
                for (yq, bq) in y.iter_mut().zip(&b[i * p..(i + 1) * p]) {
                    *yq -= l * bq;
                }
            }
            let d = self.values[s];
            for (q, yq) in y.iter().enumerate() {
                b[j * p + q] = yq / d;
            }
        }
    }
}

/// Nested dissection along the grid: split the nodes at the median plane of their longest
/// extent; both halves first, then the plane. Neighbours are at most one grid step apart, so
/// the plane separates the halves.
fn dissect(nodes: &mut [[u32; 4]], out: &mut Vec<u32>) {
    // Iterative, by an explicit stack of (range, separator-emitted) entries.
    enum Task {
        Split(usize, usize),
        Emit(usize, usize),
    }
    let mut stack = vec![Task::Split(0, nodes.len())];
    while let Some(task) = stack.pop() {
        match task {
            Task::Emit(a, b) => out.extend(nodes[a..b].iter().map(|n| n[3])),
            Task::Split(a, b) => {
                let part = &mut nodes[a..b];
                if part.len() <= 16 {
                    out.extend(part.iter().map(|n| n[3]));
                    continue;
                }
                let mut best = (0usize, 0u32);
                for axis in 0..3 {
                    let lo = part.iter().map(|n| n[axis]).min().unwrap_or(0);
                    let hi = part.iter().map(|n| n[axis]).max().unwrap_or(0);
                    if hi - lo > best.1 {
                        best = (axis, hi - lo);
                    }
                }
                if best.1 == 0 {
                    out.extend(part.iter().map(|n| n[3]));
                    continue;
                }
                let axis = best.0;
                part.sort_unstable_by_key(|n| (n[axis], n[3]));
                let c = part[part.len() / 2][axis];
                let left = part.partition_point(|n| n[axis] < c);
                let right = part.partition_point(|n| n[axis] <= c);
                // Runs in reverse: the left half, the right half, then the plane.
                stack.push(Task::Emit(a + left, a + right));
                stack.push(Task::Split(a + right, b));
                stack.push(Task::Split(a, a + left));
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Small dense symmetric eigenproblems.

/// Eigen-decomposition of a symmetric n × n matrix by cyclic Jacobi rotations: (values, vectors
/// as columns of a row-major matrix).
fn jacobi_eigen(a: &[f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut a = a.to_vec();
    let mut v = vec![0.0f64; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    for _sweep in 0..100 {
        let off: f64 = (0..n).flat_map(|i| (0..n).map(move |j| (i, j))).filter(|(i, j)| i != j).map(|(i, j)| a[i * n + j] * a[i * n + j]).sum();
        let scale: f64 = (0..n).map(|i| a[i * n + i] * a[i * n + i]).sum();
        if off <= 1e-30 * scale.max(f64::MIN_POSITIVE) {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                let apq = a[p * n + q];
                if apq == 0.0 {
                    continue;
                }
                let theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let akp = a[k * n + p];
                    let akq = a[k * n + q];
                    a[k * n + p] = c * akp - s * akq;
                    a[k * n + q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a[p * n + k];
                    let aqk = a[q * n + k];
                    a[p * n + k] = c * apk - s * aqk;
                    a[q * n + k] = s * apk + c * aqk;
                }
                for k in 0..n {
                    let vkp = v[k * n + p];
                    let vkq = v[k * n + q];
                    v[k * n + p] = c * vkp - s * vkq;
                    v[k * n + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    ((0..n).map(|i| a[i * n + i]).collect(), v)
}

/// Solves K q = θ M q for small symmetric K and positive definite M: θ ascending and the
/// M-orthonormal vectors as columns.
fn dense_generalized(k: &[f64], m: &[f64], n: usize) -> Result<(Vec<f64>, Vec<f64>)> {
    // M = L Lᵀ.
    let mut l = vec![0.0f64; n * n];
    for j in 0..n {
        let mut d = m[j * n + j];
        for q in 0..j {
            d -= l[j * n + q] * l[j * n + q];
        }
        if !(d.is_finite() && d > 0.0) {
            return Err(SolverError::NumericalFailure("the trial vectors became dependent".into()));
        }
        let d = d.sqrt();
        l[j * n + j] = d;
        for i in j + 1..n {
            let mut v = m[i * n + j];
            for q in 0..j {
                v -= l[i * n + q] * l[j * n + q];
            }
            l[i * n + j] = v / d;
        }
    }
    // C = L⁻¹ K L⁻ᵀ: solve L W = K, then L Cᵀ = Wᵀ.
    let lower_solve = |b: &[f64]| -> Vec<f64> {
        let mut x = vec![0.0f64; n * n];
        for col in 0..n {
            for i in 0..n {
                let mut v = b[i * n + col];
                for q in 0..i {
                    v -= l[i * n + q] * x[q * n + col];
                }
                x[i * n + col] = v / l[i * n + i];
            }
        }
        x
    };
    let w = lower_solve(k);
    let wt: Vec<f64> = (0..n * n).map(|e| w[(e % n) * n + e / n]).collect();
    let c = lower_solve(&wt);
    let c: Vec<f64> = (0..n * n)
        .map(|e| {
            let (i, j) = (e / n, e % n);
            0.5 * (c[i * n + j] + c[j * n + i])
        })
        .collect();
    let (theta, v) = jacobi_eigen(&c, n);
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|a, b| theta[*a].total_cmp(&theta[*b]));
    // Q = L⁻ᵀ V.
    let mut q = vec![0.0f64; n * n];
    for (out_col, &src) in order.iter().enumerate() {
        for i in (0..n).rev() {
            let mut val = v[i * n + src];
            for r in i + 1..n {
                val -= l[r * n + i] * q[r * n + out_col];
            }
            q[i * n + out_col] = val / l[i * n + i];
        }
    }
    Ok((order.iter().map(|i| theta[*i]).collect(), q))
}

/// X (rows × p) times Q (p × p), both row-major.
fn times(x: &[f64], q: &[f64], p: usize) -> Vec<f64> {
    let rows = x.len() / p;
    let mut out = vec![0.0f64; x.len()];
    for r in 0..rows {
        let xr = &x[r * p..(r + 1) * p];
        let o = &mut out[r * p..(r + 1) * p];
        for (a, xa) in xr.iter().enumerate() {
            if *xa == 0.0 {
                continue;
            }
            for (ob, qb) in o.iter_mut().zip(&q[a * p..(a + 1) * p]) {
                *ob += xa * qb;
            }
        }
    }
    out
}

/// Aᵀ B for two (rows × p) row-major blocks.
fn inner(a: &[f64], b: &[f64], p: usize) -> Vec<f64> {
    let rows = a.len() / p;
    let mut out = vec![0.0f64; p * p];
    for r in 0..rows {
        let ar = &a[r * p..(r + 1) * p];
        let br = &b[r * p..(r + 1) * p];
        for (i, ai) in ar.iter().enumerate() {
            if *ai == 0.0 {
                continue;
            }
            for (o, bj) in out[i * p..(i + 1) * p].iter_mut().zip(br) {
                *o += ai * bj;
            }
        }
    }
    out
}

struct Random(u64);
impl Random {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        ((z >> 11) as f64 + 0.5) / (1u64 << 53) as f64 - 0.5
    }
}

// ---------------------------------------------------------------------------------------------
// Reports.

#[derive(Clone, Debug, Serialize)]
pub struct BodyReport {
    pub name: String,
    pub cells: usize,
    pub voxel_volume_m3: f64,
    pub true_volume_m3: f64,
    pub mass_kg: f64,
    pub material: Material,
}

#[derive(Clone, Debug, Serialize)]
pub struct ModeReport {
    pub number: usize,
    pub frequency_hz: f64,
    /// The share of the moving mass this mode carries along x, y and z.
    pub effective_mass_fraction: [f64; 3],
    /// The share of the mode's kinetic energy in each body.
    pub body_energy: BTreeMap<String, f64>,
    pub dominant_body: String,
    /// Where the mode moves most.
    pub max_motion_at_m: [f64; 3],
    pub relative_residual: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct FrfPeak {
    pub frequency_hz: f64,
    pub displacement_m: f64,
    pub acceleration_m_per_s2: f64,
    /// Frequency over the half-power bandwidth, when both sides fall within the sweep.
    pub q: Option<f64>,
}

#[derive(Clone, Debug, Serialize)]
pub struct ProbeResponse {
    pub name: String,
    pub position_m: [f64; 3],
    pub node_m: [f64; 3],
    pub displacement_m: Vec<f64>,
    pub acceleration_m_per_s2: Vec<f64>,
    pub phase_deg: Vec<f64>,
    pub peaks: Vec<FrfPeak>,
}

/// Peaks of a sampled response: local maxima, highest first, at most `count`, with Q from the
/// half-power points (interpolated).
fn peaks(f: &[f64], amplitude: &[f64], displacement: &[f64], count: usize) -> Vec<FrfPeak> {
    let n = f.len();
    let mut found: Vec<usize> = (0..n)
        .filter(|&i| {
            let left = i == 0 || amplitude[i] > amplitude[i - 1];
            let right = i + 1 == n || amplitude[i] >= amplitude[i + 1];
            left && right && i > 0 && i + 1 < n
        })
        .collect();
    found.sort_by(|a, b| amplitude[*b].total_cmp(&amplitude[*a]));
    found.truncate(count);
    found
        .into_iter()
        .map(|i| {
            let half = amplitude[i] / 2f64.sqrt();
            let cross = |range: &mut dyn Iterator<Item = usize>| -> Option<f64> {
                let mut prev = i;
                for j in range {
                    if amplitude[j] < half {
                        let t = (amplitude[prev] - half) / (amplitude[prev] - amplitude[j]);
                        return Some(f[prev] + t * (f[j] - f[prev]));
                    }
                    if amplitude[j] > amplitude[i] {
                        return None;
                    }
                    prev = j;
                }
                None
            };
            let lo = cross(&mut (0..i).rev());
            let hi = cross(&mut (i + 1..n));
            let q = match (lo, hi) {
                (Some(a), Some(b)) if b > a => Some(f[i] / (b - a)),
                _ => None,
            };
            FrfPeak { frequency_hz: f[i], displacement_m: displacement[i], acceleration_m_per_s2: amplitude[i], q }
        })
        .collect()
}

impl StructuralModal3dCase {
    pub(crate) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        self.check()?;
        let grid = self.grid()?;
        let [nx, ny, nz] = grid.dims;
        let h = grid.h;
        let cells = nx * ny * nz;
        let mut notes: Vec<String> = Vec::new();

        // Solid cells, each with the body it belongs to (the first that holds it), 1-based.
        let spec = PolyMeshSpec { dimensions: grid.dims, lengths: Vec3::new(nx as f64 * h, ny as f64 * h, nz as f64 * h), ..Default::default() };
        let mut owner: Vec<u16> = vec![0; cells];
        let mut body_reports = Vec::new();
        let mut materials = Vec::new();
        for (b, body) in self.bodies.iter().enumerate() {
            let shifted = SurfaceBody { vertices: body.vertices.iter().map(|v| [0, 1, 2].map(|a| v[a] - grid.origin[a])).collect(), ..body.clone() };
            let true_volume = body.validate()?;
            let solid = shifted.voxelize(&spec)?;
            let mut count = 0usize;
            for (cell, s) in solid.iter().enumerate() {
                if *s && owner[cell] == 0 {
                    owner[cell] = (b + 1) as u16;
                    count += 1;
                }
            }
            let material = *self.materials.get(&body.name).unwrap_or(&self.default_material);
            let voxel_volume = count as f64 * h * h * h;
            if count == 0 {
                notes.push(format!("{} holds no cell centre and is left out; use smaller cells to include it", body.name));
            } else if (voxel_volume / true_volume - 1.0).abs() > 0.2 {
                notes.push(format!(
                    "{}'s cells hold {:.0} % of its volume; walls thinner than about two cells are \
                     represented coarsely, so use smaller cells for accurate frequencies",
                    body.name,
                    100.0 * voxel_volume / true_volume
                ));
            }
            body_reports.push(BodyReport {
                name: body.name.clone(),
                cells: count,
                voxel_volume_m3: voxel_volume,
                true_volume_m3: true_volume,
                mass_kg: voxel_volume * material.density_kg_per_m3,
                material,
            });
            materials.push(material);
        }
        require(owner.iter().any(|o| *o != 0), "no body holds a cell centre; use smaller cells")?;

        // Nodes: used by a solid cell; held by a support or free.
        let node_count = (nx + 1) * (ny + 1) * (nz + 1);
        let mut used = vec![false; node_count];
        let mut fixed = vec![false; node_count];
        for (cell, o) in owner.iter().enumerate() {
            if *o != 0 {
                for g in grid.cell_nodes(cell) {
                    used[g] = true;
                }
            }
        }
        let mut support_reports = Vec::new();
        for s in &self.supports {
            let mut held = 0usize;
            match s {
                Support::Body { body, .. } => {
                    let index = self.bodies.iter().position(|b| &b.name == body).map(|i| i + 1);
                    for (cell, o) in owner.iter().enumerate() {
                        if Some(*o as usize) == index {
                            for g in grid.cell_nodes(cell) {
                                held += usize::from(!fixed[g]);
                                fixed[g] = true;
                            }
                        }
                    }
                }
                Support::Box { min_m, max_m, .. } => {
                    let tol = 1e-9 * h;
                    for g in 0..node_count {
                        if !used[g] {
                            continue;
                        }
                        let p = grid.node_m(g);
                        if (0..3).all(|a| p[a] >= min_m[a] - tol && p[a] <= max_m[a] + tol) {
                            held += usize::from(!fixed[g]);
                            fixed[g] = true;
                        }
                    }
                }
            }
            require(held > 0, format!("support {} holds no node of the model", s.name()))?;
            support_reports.push(json!({"name": s.name(), "nodes": held}));
        }
        let free_count = (0..node_count).filter(|g| used[*g] && !fixed[*g]).count();
        require(free_count > 0, "the supports hold every node; nothing can move")?;
        require(free_count <= MAX_FREE_NODES, format!("{free_count} free nodes; at most {MAX_FREE_NODES} (use larger cells)"))?;

        // Elimination order of the free nodes, and their compact numbers.
        let mut coords: Vec<[u32; 4]> = (0..node_count)
            .filter(|g| used[*g] && !fixed[*g])
            .map(|g| {
                let ijk = grid.node_ijk(g);
                [ijk[0] as u32, ijk[1] as u32, ijk[2] as u32, g as u32]
            })
            .collect();
        let mut order = Vec::with_capacity(free_count);
        dissect(&mut coords, &mut order);
        drop(coords);
        let mut compact = vec![u32::MAX; node_count];
        for (c, g) in order.iter().enumerate() {
            compact[*g as usize] = c as u32;
        }

        // Neighbours of every free node through the solid cells.
        let mut neighbours: Vec<Vec<u32>> = vec![Vec::new(); free_count];
        for (cell, o) in owner.iter().enumerate() {
            if *o == 0 {
                continue;
            }
            let ids = grid.cell_nodes(cell).map(|g| compact[g]);
            for a in ids.iter().filter(|a| **a != u32::MAX) {
                for b in ids.iter().filter(|b| **b != u32::MAX) {
                    neighbours[*a as usize].push(*b);
                }
            }
        }
        let mut offsets = vec![0usize; free_count + 1];
        let mut columns: Vec<u32> = Vec::new();
        for (a, list) in neighbours.iter_mut().enumerate() {
            list.sort_unstable();
            list.dedup();
            columns.extend_from_slice(list);
            offsets[a + 1] = columns.len();
        }
        drop(neighbours);
        let zero = vec![[0.0f64; 9]; columns.len()];
        let mut k = BlockMatrix { offsets: offsets.clone(), columns: columns.clone(), blocks: zero.clone() };
        let mut mass = BlockMatrix { offsets, columns, blocks: zero };

        // Assembly.
        let me = hex_mass(h);
        let ke: Vec<Vec<f64>> = materials.iter().map(|mat| hex_stiffness(h, mat)).collect::<Result<_>>()?;
        for (cell, o) in owner.iter().enumerate() {
            if *o == 0 {
                continue;
            }
            let b = *o as usize - 1;
            let rho = materials[b].density_kg_per_m3;
            let ids = grid.cell_nodes(cell).map(|g| compact[g]);
            for (la, a) in ids.iter().enumerate() {
                if *a == u32::MAX {
                    continue;
                }
                for (lb, bn) in ids.iter().enumerate() {
                    if *bn == u32::MAX {
                        continue;
                    }
                    let Some(q) = k.position(*a as usize, *bn as usize) else {
                        continue;
                    };
                    for c in 0..3 {
                        for d in 0..3 {
                            k.blocks[q][3 * c + d] += ke[b][(3 * la + c) * 24 + 3 * lb + d];
                        }
                        mass.blocks[q][4 * c] += rho * me[la][lb];
                    }
                }
            }
        }

        // The shifted matrix A = K + s M, lower columns, dof 3 · node + component.
        let sigma = -(2.0 * PI * SHIFT_HZ).powi(2);
        let n = 3 * free_count;
        let mut starts = vec![0usize; n + 1];
        let mut rows: Vec<u32> = Vec::new();
        let mut values: Vec<f64> = Vec::new();
        for a in 0..free_count {
            for c in 0..3 {
                for q in k.offsets[a]..k.offsets[a + 1] {
                    let b = k.columns[q] as usize;
                    if b < a {
                        continue;
                    }
                    for d in 0..3 {
                        if b == a && d < c {
                            continue;
                        }
                        rows.push((3 * b + d) as u32);
                        values.push(k.blocks[q][3 * c + d] - sigma * mass.blocks[q][3 * c + d]);
                    }
                }
                starts[3 * a + c + 1] = rows.len();
            }
        }
        let factor = Cholesky::factor(&starts, &rows, &values)?;
        drop((starts, rows, values));

        // Subspace iteration.
        let want = (self.modes + RIGID_ALLOWANCE).min(n);
        let p = (want + want.max(8)).min(n);
        let mut random = Random(0x5EED_0F_CA5E);
        let mut x: Vec<f64> = (0..n * p).map(|_| random.next()).collect();
        let mut mx = mass.apply(&x, p);
        let mut theta = vec![0.0f64; p];
        let mut residuals = vec![f64::INFINITY; p];
        let mut iterations = 0usize;
        let mut converged = false;
        while iterations < MAX_ITERATIONS {
            iterations += 1;
            let mut y = mx.clone();
            factor.solve(&mut y, p);
            let my = mass.apply(&y, p);
            let kr = inner(&y, &mx, p);
            let kr: Vec<f64> = (0..p * p).map(|e| 0.5 * (kr[e] + kr[(e % p) * p + e / p])).collect();
            let mr = inner(&y, &my, p);
            let mr: Vec<f64> = (0..p * p).map(|e| 0.5 * (mr[e] + mr[(e % p) * p + e / p])).collect();
            // Kr q = θ Mr q with Kr = Yᵀ A Y, so θ = λ − s.
            let (t, q) = dense_generalized(&kr, &mr, p)?;
            let ax = times(&mx, &q, p);
            x = times(&y, &q, p);
            mx = times(&my, &q, p);
            theta = t;
            // Residuals A x − θ M x of the wanted vectors.
            for (i, res) in residuals.iter_mut().enumerate().take(want) {
                let (mut r2, mut m2) = (0.0f64, 0.0f64);
                for row in 0..n {
                    let a = ax[row * p + i];
                    let b = mx[row * p + i];
                    r2 += (a - theta[i] * b).powi(2);
                    m2 += b * b;
                }
                *res = r2.sqrt() / (theta[i].abs() * m2.sqrt()).max(f64::MIN_POSITIVE);
            }
            if residuals.iter().take(want).all(|r| *r <= TOLERANCE) {
                converged = true;
                break;
            }
        }
        if !converged {
            notes.push(format!(
                "the modes did not all converge in {MAX_ITERATIONS} iterations; the worst \
                 relative residual is {:.1e}",
                residuals.iter().take(want).fold(0.0f64, |a, b| a.max(*b))
            ));
        }

        // Rigid modes out; the elastic ones reported.
        let frequency = |i: usize| (theta[i] + sigma).max(0.0).sqrt() / (2.0 * PI);
        let rigid: Vec<usize> = (0..want).filter(|i| frequency(*i) < self.rigid_below_hz).collect();
        let elastic: Vec<usize> = (0..want).filter(|i| frequency(*i) >= self.rigid_below_hz).take(self.modes).collect();
        if !rigid.is_empty() {
            notes.push(if self.supports.is_empty() {
                format!("{} rigid-body modes (below {} Hz) are left out: nothing holds the model", rigid.len(), self.rigid_below_hz)
            } else {
                format!(
                    "{} modes below {} Hz are left out: part of the model is not held by a support \
                     nor joined to a held part",
                    rigid.len(),
                    self.rigid_below_hz
                )
            });
        }
        if elastic.len() < self.modes {
            notes.push(format!("only {} elastic modes were found; the model has too few free nodes or the rest are rigid", elastic.len()));
        }
        let total_mass: [f64; 3] = [0, 1, 2].map(|d| mass.blocks.iter().map(|b| b[4 * d]).sum::<f64>());
        let shape = |i: usize, node: usize| -> [f64; 3] { [0, 1, 2].map(|c| x[(3 * node + c) * p + i]) };
        let mut mode_reports = Vec::new();
        let mut cumulative = [0.0f64; 3];
        let mut maps: Vec<Vec<f32>> = Vec::new();
        for (number, &i) in elastic.iter().enumerate() {
            let gamma = [0, 1, 2].map(|d| (0..free_count).map(|a| mx[(3 * a + d) * p + i]).sum::<f64>());
            let fraction = [0, 1, 2].map(|d| gamma[d] * gamma[d] / total_mass[d].max(f64::MIN_POSITIVE));
            for d in 0..3 {
                cumulative[d] += fraction[d];
            }
            // Kinetic energy by body, and the largest motion.
            let mut energy = vec![0.0f64; self.bodies.len()];
            let node_shape = |g: usize| -> [f64; 3] {
                let c = compact[g];
                if c == u32::MAX {
                    [0.0; 3]
                } else {
                    shape(i, c as usize)
                }
            };
            for (cell, o) in owner.iter().enumerate() {
                if *o == 0 {
                    continue;
                }
                let b = *o as usize - 1;
                let u = grid.cell_nodes(cell).map(node_shape);
                let mut e = 0.0;
                for la in 0..8 {
                    for lb in 0..8 {
                        e += me[la][lb] * (u[la][0] * u[lb][0] + u[la][1] * u[lb][1] + u[la][2] * u[lb][2]);
                    }
                }
                energy[b] += materials[b].density_kg_per_m3 * e;
            }
            let total: f64 = energy.iter().sum::<f64>().max(f64::MIN_POSITIVE);
            let body_energy: BTreeMap<String, f64> =
                self.bodies.iter().zip(&energy).filter(|(_, e)| **e > 0.0).map(|(b, e)| (b.name.clone(), e / total)).collect();
            let dominant = energy.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)).map_or(String::new(), |(b, _)| self.bodies[b].name.clone());
            let (max_node, max_amp) = (0..free_count)
                .map(|a| {
                    let s = shape(i, a);
                    (a, (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt())
                })
                .max_by(|a, b| a.1.total_cmp(&b.1))
                .unwrap_or((0, 0.0));
            if number < self.map_modes {
                let scale = 1.0 / max_amp.max(f64::MIN_POSITIVE);
                maps.push(
                    (0..cells)
                        .map(|cell| {
                            if owner[cell] == 0 {
                                return 0.0;
                            }
                            let sum: f64 = grid
                                .cell_nodes(cell)
                                .iter()
                                .map(|g| {
                                    let s = node_shape(*g);
                                    (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt()
                                })
                                .sum();
                            (sum / 8.0 * scale) as f32
                        })
                        .collect(),
                );
            }
            mode_reports.push(ModeReport {
                number: number + 1,
                frequency_hz: frequency(i),
                effective_mass_fraction: fraction,
                body_energy,
                dominant_body: dominant,
                max_motion_at_m: grid.node_m(order[max_node] as usize),
                relative_residual: residuals[i],
            });
        }

        // The frequency response by modal superposition.
        let mut nearest = |pos: &[f64; 3], what: &str| -> Result<(usize, [f64; 3])> {
            let best = order
                .iter()
                .enumerate()
                .map(|(c, g)| {
                    let q = grid.node_m(*g as usize);
                    (c, (0..3).map(|a| (q[a] - pos[a]).powi(2)).sum::<f64>())
                })
                .min_by(|a, b| a.1.total_cmp(&b.1));
            let (c, d2) = best.ok_or_else(|| SolverError::InvalidInput("no free node".into()))?;
            if d2.sqrt() > 2.0 * h {
                notes.push(format!("{what} is {:.1} mm from the nearest free node of the model", d2.sqrt() * 1e3));
            }
            Ok((c, grid.node_m(order[c] as usize)))
        };
        let mut force_nodes = Vec::new();
        for f in &self.forces {
            let (c, at) = nearest(&f.position_m, &format!("force {}", f.name))?;
            force_nodes.push((c, unit(f.direction, &f.name)?, f.amplitude_n, at));
        }
        let mut probe_nodes = Vec::new();
        for pr in &self.probes {
            let (c, at) = nearest(&pr.position_m, &format!("probe {}", pr.name))?;
            let dir = match pr.direction {
                Some(d) => Some(unit(d, &pr.name)?),
                None => None,
            };
            probe_nodes.push((c, dir, at));
        }
        let mut responses: Vec<ProbeResponse> = Vec::new();
        let mut sweep: Vec<f64> = Vec::new();
        if !force_nodes.is_empty() && !probe_nodes.is_empty() && !elastic.is_empty() {
            let highest = elastic.iter().map(|i| frequency(*i)).fold(0.0f64, f64::max);
            let stop = self.frf.stop_hz.unwrap_or(1.2 * highest).max(self.frf.start_hz + 1e-6);
            let points = self.frf.points;
            sweep = (0..points)
                .map(|s| self.frf.start_hz + (stop - self.frf.start_hz) * s as f64 / (points - 1) as f64)
                .chain(elastic.iter().map(|i| frequency(*i)).filter(|f| *f > self.frf.start_hz && *f < stop))
                .collect();
            sweep.sort_by(f64::total_cmp);
            sweep.dedup_by(|a, b| (*a - *b).abs() <= 1e-9 * b.abs().max(1.0));
            // Modal force of every mode.
            let modal_force: Vec<f64> = elastic
                .iter()
                .map(|&i| {
                    force_nodes
                        .iter()
                        .map(|(c, d, amp, _)| {
                            let s = shape(i, *c);
                            amp * (s[0] * d[0] + s[1] * d[1] + s[2] * d[2])
                        })
                        .sum()
                })
                .collect();
            let zeta = self.damping_ratio;
            for (pr, (c, dir, at)) in self.probes.iter().zip(&probe_nodes) {
                let mut disp = Vec::with_capacity(sweep.len());
                let mut acc = Vec::with_capacity(sweep.len());
                let mut phase = Vec::with_capacity(sweep.len());
                for f in &sweep {
                    let w = 2.0 * PI * f;
                    // Complex response per component.
                    let mut re = [0.0f64; 3];
                    let mut im = [0.0f64; 3];
                    for (mi, &i) in elastic.iter().enumerate() {
                        let wi = 2.0 * PI * frequency(i);
                        let (a, b) = (wi * wi - w * w, 2.0 * zeta * wi * w);
                        let den = a * a + b * b;
                        if den <= 0.0 {
                            continue;
                        }
                        let s = shape(i, *c);
                        for comp in 0..3 {
                            let g = s[comp] * modal_force[mi];
                            re[comp] += g * a / den;
                            im[comp] -= g * b / den;
                        }
                    }
                    let (amp, ph) = match dir {
                        Some(d) => {
                            let r = re[0] * d[0] + re[1] * d[1] + re[2] * d[2];
                            let i = im[0] * d[0] + im[1] * d[1] + im[2] * d[2];
                            ((r * r + i * i).sqrt(), i.atan2(r).to_degrees())
                        }
                        None => {
                            let a = (0..3).map(|q| re[q] * re[q] + im[q] * im[q]).sum::<f64>().sqrt();
                            (a, 0.0)
                        }
                    };
                    disp.push(amp);
                    acc.push(amp * w * w);
                    phase.push(ph);
                }
                let found = peaks(&sweep, &acc, &disp, 5);
                responses.push(ProbeResponse {
                    name: pr.name.clone(),
                    position_m: pr.position_m,
                    node_m: *at,
                    displacement_m: disp,
                    acceleration_m_per_s2: acc,
                    phase_deg: phase,
                    peaks: found,
                });
            }
            notes.push(format!(
                "the response sums the {} modes found; higher modes add a little static flexibility \
                 that is not included",
                elastic.len()
            ));
        } else if !self.forces.is_empty() || !self.probes.is_empty() {
            notes.push("a frequency response needs at least one force and one probe".into());
        }

        // Mode shapes as image data: the motion of each cell, 1 where the mode moves most.
        if !maps.is_empty() {
            // Viewers read a bounded grid, so a fine one is written in blocks of `step` cells.
            let step = map_step(grid.dims, maps.len() + 2);
            let [mx, my, mz] = grid.dims.map(|n| n.div_ceil(step));
            let blocks = mx * my * mz;
            if step > 1 {
                notes.push(format!("modes.vti has blocks of {step} cells each way, each with its strongest motion"));
            }
            let mut block_body = vec![0u16; blocks];
            let mut block_maps = vec![vec![0.0f32; blocks]; maps.len()];
            for cell in (0..cells).filter(|c| owner[*c] != 0) {
                let (i, j, k) = (cell % nx, (cell / nx) % ny, cell / (nx * ny));
                let block = ((k / step) * my + j / step) * mx + i / step;
                if block_body[block] == 0 {
                    block_body[block] = owner[cell];
                }
                for (coarse, fine) in block_maps.iter_mut().zip(&maps) {
                    coarse[block] = coarse[block].max(fine[cell]);
                }
            }
            let mut v = String::with_capacity(blocks * 7 * (maps.len() + 2));
            let o = grid.origin;
            let s = h * step as f64;
            let _ = writeln!(v, "<?xml version=\"1.0\"?>");
            let _ = writeln!(v, "<VTKFile type=\"ImageData\" version=\"0.1\" byte_order=\"LittleEndian\">");
            let _ = writeln!(
                v,
                "<ImageData WholeExtent=\"0 {mx} 0 {my} 0 {mz}\" Origin=\"{:e} {:e} {:e}\" Spacing=\"{s:e} {s:e} {s:e}\">",
                o[0], o[1], o[2]
            );
            let _ = writeln!(v, "<Piece Extent=\"0 {mx} 0 {my} 0 {mz}\">\n<CellData>");
            let mut array = |name: &str, kind: &str, value: &dyn Fn(usize) -> String| {
                let _ = writeln!(v, "<DataArray type=\"{kind}\" Name=\"{name}\" format=\"ascii\">");
                for block in 0..blocks {
                    v.push_str(&value(block));
                    v.push(if block % 16 == 15 { '\n' } else { ' ' });
                }
                let _ = writeln!(v, "\n</DataArray>");
            };
            array("body", "Float32", &|block| block_body[block].to_string());
            for (mi, map) in block_maps.iter().enumerate() {
                array(&format!("mode_{}", mi + 1), "Float32", &|block| {
                    if map[block] == 0.0 {
                        "0".into()
                    } else {
                        format!("{:.4}", map[block])
                    }
                });
            }
            array("vtkGhostType", "UInt8", &|block| {
                if block_body[block] == 0 {
                    "32".into()
                } else {
                    "0".into()
                }
            });
            let _ = writeln!(v, "</CellData>\n</Piece>\n</ImageData>\n</VTKFile>");
            std::fs::write(out.join("modes.vti"), v)?;
            m.files.push("modes.vti".into());
        }

        let frequencies: Vec<f64> = mode_reports.iter().map(|r| r.frequency_hz).collect();
        let report = json!({
            "cell_m": h,
            "origin_m": grid.origin,
            "dimensions": grid.dims,
            "free_nodes": free_count,
            "held_nodes": (0..node_count).filter(|g| used[*g] && fixed[*g]).count(),
            "dofs": n,
            "factor_entries": factor.entries(),
            "iterations": iterations,
            "converged": converged,
            "total_mass_kg": body_reports.iter().map(|b| b.mass_kg).sum::<f64>(),
            "moving_mass_kg": total_mass,
            "bodies": body_reports,
            "supports": support_reports,
            "rigid_modes": rigid.len(),
            "damping_ratio": self.damping_ratio,
            "frequencies_hz": frequencies,
            "modes": mode_reports,
            "cumulative_effective_mass_fraction": cumulative,
            "mapped_modes": maps.len(),
            "forces": self.forces.iter().zip(&force_nodes).map(|(f, n)| json!({"name": f.name, "position_m": f.position_m, "node_m": n.3})).collect::<Vec<_>>(),
            "probes": responses.iter().map(|r| json!({"name": r.name, "position_m": r.position_m, "node_m": r.node_m, "peaks": r.peaks})).collect::<Vec<_>>(),
            "notes": notes,
        });
        super::domains::json(out, m, "modal_report.json", &report)?;
        if !responses.is_empty() {
            super::domains::json(out, m, "frf.json", &json!({"frequencies_hz": sweep, "damping_ratio": self.damping_ratio, "probes": responses}))?;
        }
        m.linear_solver_converged = Some(converged);
        super::domains::metric(m, "first_frequency_hz", frequencies.first().copied().unwrap_or(f64::NAN));
        super::domains::metric(m, "modes", frequencies.len() as f64);
        super::domains::metric(m, "rigid_modes", rigid.len() as f64);
        super::domains::metric(m, "dofs", n as f64);
        super::domains::metric(m, "factor_entries", factor.entries() as f64);
        super::domains::metric(m, "iterations", iterations as f64);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_fine_grids_mode_shapes_are_written_in_blocks() {
        assert_eq!(map_step([40, 25, 15], 12), 1);
        for (dims, fields) in [([400, 300, 30], 14), ([1024, 60, 60], 3), ([150, 150, 150], 52)] {
            let step = map_step(dims, fields);
            let blocks = |s: usize| dims.iter().map(|n: &usize| n.div_ceil(s)).product::<usize>();
            assert!(step > 1 && blocks(step) <= MAX_MAP_CELLS && blocks(step) * fields <= MAX_MAP_VALUES);
            assert!(blocks(step - 1) > MAX_MAP_CELLS || blocks(step - 1) * fields > MAX_MAP_VALUES);
        }
    }

    #[test]
    fn sparse_cholesky_solves_a_banded_system() {
        // A 1D Laplacian plus identity, columns lower, order as given.
        let n = 50;
        let mut starts = vec![0];
        let mut rows = vec![];
        let mut values = vec![];
        for j in 0..n {
            rows.push(j as u32);
            values.push(3.0);
            if j + 1 < n {
                rows.push((j + 1) as u32);
                values.push(-1.0);
            }
            starts.push(rows.len());
        }
        let f = Cholesky::factor(&starts, &rows, &values).unwrap();
        let x: Vec<f64> = (0..n).map(|i| (i as f64 * 0.3).sin()).collect();
        let mut b: Vec<f64> = (0..n).map(|i| 3.0 * x[i] - if i > 0 { x[i - 1] } else { 0.0 } - if i + 1 < n { x[i + 1] } else { 0.0 }).collect();
        f.solve(&mut b, 1);
        for i in 0..n {
            assert!((b[i] - x[i]).abs() < 1e-12);
        }
    }

    #[test]
    fn the_element_has_six_rigid_modes_and_bends_softly() {
        let k = hex_stiffness(0.01, &Material::default()).unwrap();
        let (values, _) = jacobi_eigen(&k, 24);
        let largest = values.iter().fold(0.0f64, |a, b| a.max(*b));
        let zeros = values.iter().filter(|v| v.abs() < 1e-9 * largest).count();
        assert_eq!(zeros, 6, "{values:?}");
        assert!(values.iter().all(|v| *v > -1e-9 * largest));
    }

    #[test]
    fn dissection_orders_every_node_once() {
        let mut nodes: Vec<[u32; 4]> = (0..1000u32).map(|g| [g % 10, (g / 10) % 10, g / 100, g]).collect();
        let mut out = vec![];
        dissect(&mut nodes, &mut out);
        let mut seen = out.clone();
        seen.sort_unstable();
        assert_eq!(seen, (0..1000).collect::<Vec<_>>());
    }
}
