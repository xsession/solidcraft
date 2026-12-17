//! Ionic wind (`ionic_wind_v1`): the push that a corona discharge gives the air, as in an
//! ion-wind thruster, a "lifter" or an electrostatic fan with no moving parts.
//!
//! Thin wires at a high voltage (the emitters) ionise the air right around them once the field
//! there reaches Peek's onset field. The ions drift along the electric field to the collectors
//! and push the air as they go: the force on the air is the charge density times the field,
//! `rho E`, per unit volume. This module finds that force on the flow case's background grid and
//! hands it to the airflow as a body force, so the air speed comes from the usual flow solve.
//!
//! On the grid: the potential solves Poisson's equation with the ions' own charge,
//! `div(eps grad phi) = -rho`, in the air and through insulating bodies (a printed frame or duct,
//! `insulator_permittivity`). Collector bodies are conductors at their voltage. The charge
//! follows `div(mu rho E) = 0` in the air, upwind; ions that reach a collector, an insulator or a
//! grounded side leave. Ion drift (`mu E`, tens to hundreds of m/s) is far faster than the air,
//! so the air's own motion is left out of the drift (one-way coupling).
//!
//! The wires are far thinner than the cells, so each wire cell holds the wire as a line inside it
//! (a sub-grid model, as a well in a reservoir grid): the cell's potential stands for the
//! potential at the cell's equivalent radius `r_e = 0.2 h` from the wire. Between the wire and
//! `r_e` the field and charge follow the coaxial solution of a unipolar corona with the field at
//! the wire held at the onset field (Kaptsov's condition):
//! `E(r)^2 = (a E0 / r)^2 + I'/(2 pi eps0 mu) (1 - a^2 / r^2)` for current `I'` per length. The
//! voltage across that region links the wire's voltage to its cell, and `I'` is the current the
//! cell gives the grid. Without corona the same region is a plain line charge,
//! `E(r) = a E_wire / r`.
//!
//! The coupled problem is solved by fixed-point iteration with under-relaxed charge: each pass
//! solves the potential (preconditioned conjugate gradients), then the near-wire regions, then
//! the charge, exactly, in one sweep of the air cells from high to low potential.
//!
//! What is not modelled: the ionisation layer's own thickness and light, negative-corona
//! (Trichel) pulsing, charge left on insulating surfaces, humidity's effect on mobility, and
//! ion diffusion. The charge's polarity follows the emitters' voltage; positive and negative
//! corona use the same onset field.
use super::poly::CollocatedFlowCase;
use crate::core::Vec3;
use crate::{require, Result, SolverError};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::fmt::Write as _;
use std::path::Path;

/// The permittivity of free space, F/m.
pub const EPSILON_0: f64 = 8.854_187_812_8e-12;
/// At most this many emitters and as many collectors.
pub const MAX_ELECTRODES: usize = 32;
/// The equivalent radius of a line through a cell, over the cell's width (Peaceman's 0.198 for
/// the five-point Laplacian, rounded).
const EQUIVALENT_RADIUS: f64 = 0.2;
/// Simpson panels for the near-wire voltage.
const PANELS: usize = 64;

/// A thin wire at a high voltage that ionises the air around it.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Emitter {
    /// A surface body of the case that traces the wire: a thin ring, a straight rod, a saw-tooth
    /// strip. It need not be as thin as the wire; `wire_diameter_m` is the wire's real size.
    pub body: String,
    pub voltage_v: f64,
    pub wire_diameter_m: f64,
}

/// A conductor that takes the ions: a ring, a foil skirt, a mesh. A solid body of the case.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Collector {
    pub body: String,
    #[serde(default)]
    pub voltage_v: f64,
}

/// The electrodes and the air's electrical properties.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(default, deny_unknown_fields)]
pub struct IonWind {
    pub emitters: Vec<Emitter>,
    pub collectors: Vec<Collector>,
    /// Ion mobility in air, m^2/(V s): about 2e-4 for the positive ions of a positive corona.
    pub mobility_m2_per_vs: f64,
    /// Air density over that at 25 °C and 1 atm (Peek's delta).
    pub relative_air_density: f64,
    /// Peek's surface factor: 1 for a smooth clean wire, down to about 0.8 for a rough one.
    pub surface_factor: f64,
    /// Relative permittivity of the other solid bodies (insulators).
    pub insulator_permittivity: f64,
    /// Domain sides at 0 V (left, right, bottom, top, front, back); the others are insulated.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub grounded_sides: Vec<String>,
    pub max_iterations: usize,
    /// Relative change of the current between passes below which the solve has settled.
    pub tolerance: f64,
}

impl Default for IonWind {
    fn default() -> Self {
        Self {
            emitters: Vec::new(),
            collectors: Vec::new(),
            mobility_m2_per_vs: 2.0e-4,
            relative_air_density: 1.0,
            surface_factor: 1.0,
            insulator_permittivity: 3.0,
            grounded_sides: Vec::new(),
            max_iterations: 400,
            tolerance: 1e-3,
        }
    }
}

const SIDES: [&str; 6] = ["left", "right", "bottom", "top", "front", "back"];

/// Peek's onset field at the surface of a wire of radius `a` (m), V/m.
pub fn onset_field(radius_m: f64, relative_density: f64, surface_factor: f64) -> f64 {
    3.1e6 * surface_factor * relative_density * (1.0 + 0.0308 / (relative_density * radius_m).sqrt())
}

/// The coaxial region between a wire of radius `a` and radius `r_e`.
#[derive(Clone, Copy, Debug)]
pub struct NearWire {
    pub a: f64,
    pub r_e: f64,
    pub onset: f64,
    pub mobility: f64,
}

impl NearWire {
    /// Current per length (A/m) with field `e` at `r_e`; zero below onset.
    pub fn current(&self, e: f64) -> f64 {
        let k = self.k(e);
        2.0 * std::f64::consts::PI * EPSILON_0 * self.mobility * k
    }

    fn k(&self, e: f64) -> f64 {
        let ratio = self.a / self.r_e;
        let below = self.onset * ratio;
        if e <= below {
            return 0.0;
        }
        (e * e - below * below) / (1.0 - ratio * ratio)
    }

    /// The field at `r_e` with corona current `per_length` (A/m) and the onset field at the wire.
    pub fn field_from_current(&self, per_length: f64) -> f64 {
        let ratio = self.a / self.r_e;
        let k = per_length.max(0.0) / (2.0 * std::f64::consts::PI * EPSILON_0 * self.mobility);
        ((self.onset * ratio).powi(2) + k * (1.0 - ratio * ratio)).sqrt()
    }

    /// Voltage from the wire to `r_e` with field `e` at `r_e`.
    pub fn voltage(&self, e: f64) -> f64 {
        let k = self.k(e);
        if k == 0.0 {
            return e * self.r_e * (self.r_e / self.a).ln();
        }
        // In u = ln r the integrand r E(r) = sqrt((a E0)^2 + k (r^2 - a^2)) is smooth.
        let (lo, hi) = (self.a.ln(), self.r_e.ln());
        let du = (hi - lo) / PANELS as f64;
        let f = |u: f64| {
            let r = u.exp();
            ((self.a * self.onset).powi(2) + k * (r * r - self.a * self.a)).max(0.0).sqrt()
        };
        let mut sum = f(lo) + f(hi);
        for i in 1..PANELS {
            sum += f(lo + du * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        sum * du / 3.0
    }

    /// The field at `r_e` for which the voltage across the region is `dv`.
    pub fn field_for(&self, dv: f64) -> f64 {
        if dv <= 0.0 {
            return 0.0;
        }
        let mut hi = dv / (self.r_e * (self.r_e / self.a).ln());
        while self.voltage(hi) < dv && hi.is_finite() {
            hi *= 2.0;
        }
        let mut lo = 0.0;
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if self.voltage(mid) < dv {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Air,
    Insulator,
    /// A collector's cells, at its (normalised) voltage.
    Conductor(usize),
}

/// Where the ions went.
#[derive(Default)]
struct Sinks {
    collectors: Vec<f64>,
    insulators: f64,
    sides: f64,
    trapped: f64,
}

/// The settled ion field and its push on the air.
pub struct Solution {
    dims: [usize; 3],
    nodes: [Vec<f64>; 3],
    uniform: bool,
    kind_hidden: Vec<bool>,
    /// Potential, V.
    pub potential: Vec<f64>,
    /// Charge density, C/m^3.
    pub charge: Vec<f64>,
    /// Field, V/m.
    pub field: Vec<Vec3>,
    /// Force on the air, N/m^3.
    pub force: Vec<Vec3>,
    pub report: serde_json::Value,
}

struct Grid {
    dims: [usize; 3],
    nodes: [Vec<f64>; 3],
    width: [Vec<f64>; 3],
}

impl Grid {
    fn index(&self, i: usize, j: usize, k: usize) -> usize {
        (k * self.dims[1] + j) * self.dims[0] + i
    }
    fn ijk(&self, c: usize) -> [usize; 3] {
        let [nx, ny, _] = self.dims;
        [c % nx, (c / nx) % ny, c / (nx * ny)]
    }
    fn volume(&self, c: usize) -> f64 {
        let [i, j, k] = self.ijk(c);
        self.width[0][i] * self.width[1][j] * self.width[2][k]
    }
    fn centre(&self, c: usize) -> [f64; 3] {
        let ijk = self.ijk(c);
        [0, 1, 2].map(|a| 0.5 * (self.nodes[a][ijk[a]] + self.nodes[a][ijk[a] + 1]))
    }
    fn area(&self, c: usize, axis: usize) -> f64 {
        let ijk = self.ijk(c);
        (0..3).filter(|a| *a != axis).map(|a| self.width[a][ijk[a]]).product()
    }
    /// The neighbour across the face of `c` on `side` (0..6: -x, +x, -y, +y, -z, +z).
    fn neighbour(&self, c: usize, side: usize) -> Option<usize> {
        let mut ijk = self.ijk(c);
        let axis = side / 2;
        if side % 2 == 0 {
            ijk[axis] = ijk[axis].checked_sub(1)?;
        } else {
            ijk[axis] += 1;
            if ijk[axis] >= self.dims[axis] {
                return None;
            }
        }
        Some(self.index(ijk[0], ijk[1], ijk[2]))
    }
    fn cell_of(&self, p: [f64; 3]) -> Option<usize> {
        let mut ijk = [0; 3];
        for a in 0..3 {
            let n = &self.nodes[a];
            let last = *n.last()?;
            if !(p[a] >= n[0] && p[a] <= last) {
                return None;
            }
            ijk[a] = n.partition_point(|x| *x <= p[a]).saturating_sub(1).min(self.dims[a] - 1);
        }
        Some(self.index(ijk[0], ijk[1], ijk[2]))
    }
}

impl IonWind {
    pub fn validate(&self, case: &CollocatedFlowCase) -> Result<()> {
        require(!self.emitters.is_empty(), "ion_wind needs at least one emitter")?;
        require(!self.collectors.is_empty(), "ion_wind needs at least one collector")?;
        require(
            self.emitters.len() <= MAX_ELECTRODES && self.collectors.len() <= MAX_ELECTRODES,
            format!("ion_wind takes at most {MAX_ELECTRODES} emitters and {MAX_ELECTRODES} collectors"),
        )?;
        require(case.mesh.xy_shear == 0.0, "ion_wind needs a grid without shear")?;
        for (value, what) in [
            (self.mobility_m2_per_vs, "ion_wind.mobility_m2_per_vs"),
            (self.relative_air_density, "ion_wind.relative_air_density"),
            (self.insulator_permittivity, "ion_wind.insulator_permittivity"),
            (self.tolerance, "ion_wind.tolerance"),
        ] {
            require(value.is_finite() && value > 0.0, format!("{what} must be positive"))?;
        }
        require(self.surface_factor.is_finite() && (0.3..=1.0).contains(&self.surface_factor), "ion_wind.surface_factor must be 0.3 to 1")?;
        require((1..=10_000).contains(&self.max_iterations), "ion_wind.max_iterations must be 1 to 10000")?;
        for side in &self.grounded_sides {
            require(SIDES.contains(&side.as_str()), format!("ion_wind.grounded_sides: unknown side {side}"))?;
        }
        let names: Vec<&str> = self.emitters.iter().map(|e| e.body.as_str()).chain(self.collectors.iter().map(|c| c.body.as_str())).collect();
        for (i, name) in names.iter().enumerate() {
            require(!names[..i].contains(name), format!("body {name} is named by more than one electrode"))?;
            require(case.bodies.iter().any(|b| b.name == *name), format!("ion_wind names body {name}, which the case does not have"))?;
        }
        for e in &self.emitters {
            require(e.voltage_v.is_finite() && e.voltage_v.abs() <= 1e6, format!("emitter {} needs a voltage within 1 MV", e.body))?;
            require(
                e.wire_diameter_m.is_finite() && e.wire_diameter_m > 0.0 && e.wire_diameter_m < 0.05,
                format!("emitter {} needs a wire diameter above 0 and below 50 mm", e.body),
            )?;
        }
        for c in &self.collectors {
            require(c.voltage_v.is_finite() && c.voltage_v.abs() <= 1e6, format!("collector {} needs a voltage within 1 MV", c.body))?;
            require(
                case.bodies.iter().any(|b| b.name == c.body && !b.lumped),
                format!("collector {} must be a solid body the grid holds cells of", c.body),
            )?;
        }
        Ok(())
    }

    /// The case for the airflow: without the emitters as solids. A wire takes a whole cell, or
    /// closes the cell faces it crosses, and would stand in the air many times too thick; its
    /// real drag is about a hundredth of the push.
    pub fn without_wires(&self, case: &CollocatedFlowCase) -> Result<CollocatedFlowCase> {
        let wire = |name: &str| self.emitters.iter().any(|e| e.body == name);
        let mut air = case.clone();
        air.bodies.retain(|b| !wire(&b.name));
        let gone: Vec<String> = case.face_conditions.iter().filter(|f| wire(&f.body)).map(|f| f.name.clone()).collect();
        air.face_conditions.retain(|f| !wire(&f.body));
        let kept = |patch: &str| !wire(patch) && !gone.iter().any(|g| g == patch);
        air.velocity_boundaries.retain(|b| kept(&b.patch));
        air.pressure_boundaries.retain(|b| kept(&b.patch));
        if let Some(heat) = &mut air.thermal {
            for solid in heat.solids.iter().filter(|s| wire(&s.obstacle)) {
                require(
                    solid.power_w == 0.0,
                    format!("emitter {} is too thin to hold heat on the grid: give its power to another body", solid.obstacle),
                )?;
            }
            heat.solids.retain(|s| !wire(&s.obstacle));
        }
        Ok(air)
    }

    /// Solve the ion field on the case's background grid.
    pub fn solve(&self, case: &CollocatedFlowCase) -> Result<Solution> {
        self.validate(case)?;
        let spec = &case.mesh;
        let dims = spec.dimensions;
        let nodes = [spec.nodes(0), spec.nodes(1), spec.nodes(2)];
        let width = [0, 1, 2].map(|a| nodes[a].windows(2).map(|w| w[1] - w[0]).collect::<Vec<_>>());
        let grid = Grid { dims, nodes, width };
        let n = dims[0] * dims[1] * dims[2];
        require(n > 0 && n <= 16_000_000, "ion_wind takes grids of at most 16 million cells")?;

        // Polarity: the charge takes the sign of the emitters' voltage above the collectors'.
        let reference = self.collectors.iter().map(|c| c.voltage_v).sum::<f64>() / self.collectors.len() as f64;
        let sign = if self.emitters[0].voltage_v >= reference { 1.0 } else { -1.0 };
        for e in &self.emitters {
            require((e.voltage_v - reference) * sign > 0.0, "every emitter must be on the same side of the collectors' voltage (one polarity)")?;
        }

        // Cells: solids from obstacles and bodies; collectors are conductors.
        let mut kind = vec![Kind::Air; n];
        for o in &case.obstacles {
            for k in o.min[2]..o.max[2].min(dims[2]) {
                for j in o.min[1]..o.max[1].min(dims[1]) {
                    for i in o.min[0]..o.max[0].min(dims[0]) {
                        kind[grid.index(i, j, k)] = Kind::Insulator;
                    }
                }
            }
        }
        let emitter_names: Vec<&str> = self.emitters.iter().map(|e| e.body.as_str()).collect();
        for body in &case.bodies {
            if body.lumped || emitter_names.contains(&body.name.as_str()) {
                continue;
            }
            let solid = body.voxelize(spec)?;
            let as_kind = match self.collectors.iter().position(|c| c.body == body.name) {
                Some(index) => Kind::Conductor(index),
                None => Kind::Insulator,
            };
            for (c, s) in solid.iter().enumerate() {
                if *s {
                    kind[c] = as_kind;
                }
            }
        }
        let collector_volts: Vec<f64> = self.collectors.iter().map(|c| sign * (c.voltage_v - reference)).collect();
        for (index, collector) in self.collectors.iter().enumerate() {
            require(
                kind.iter().any(|k| *k == Kind::Conductor(index)),
                format!("collector {} takes no grid cell: make it thicker or the cells smaller", collector.body),
            )?;
        }

        // Emitter cells: the air cells the emitter's body touches, sharing the wire's length.
        let mut emitter_of = vec![usize::MAX; n];
        let mut wires = Vec::new();
        for (index, emitter) in self.emitters.iter().enumerate() {
            let body =
                case.bodies.iter().find(|b| b.name == emitter.body).ok_or_else(|| SolverError::InvalidInput(format!("no body {}", emitter.body)))?;
            body.validate()?;
            // The body's surface in patches no larger than a tenth of the smallest cell, by cell.
            let smallest = (0..3).flat_map(|a| grid.width[a].iter().copied()).fold(f64::INFINITY, f64::min);
            let spacing = 0.1 * smallest;
            let mut patches: Patches = Patches::new();
            let mut sampled = 0usize;
            for t in &body.triangles {
                let corners = t.map(|i| body.vertices[i]);
                let cross = cross(sub(corners[1], corners[0]), sub(corners[2], corners[0]));
                let twice = dot(cross, cross).sqrt();
                if !(twice > 0.0) {
                    continue;
                }
                let normal = cross.map(|v| v / twice);
                // Halve the longest edge until the patch is small.
                let mut stack = vec![(corners, 0.5 * twice)];
                while let Some(([p, q, r], area)) = stack.pop() {
                    let edges = [sub(q, p), sub(r, q), sub(p, r)].map(|e| dot(e, e));
                    let longest = edges[0].max(edges[1]).max(edges[2]);
                    if longest > spacing * spacing {
                        let (a, b, c) = if edges[0] == longest {
                            (p, q, r)
                        } else if edges[1] == longest {
                            (q, r, p)
                        } else {
                            (r, p, q)
                        };
                        let middle = [0, 1, 2].map(|k| 0.5 * (a[k] + b[k]));
                        stack.push(([a, middle, c], 0.5 * area));
                        stack.push(([middle, b, c], 0.5 * area));
                        continue;
                    }
                    sampled += 1;
                    require(sampled <= 10_000_000, format!("emitter {} is too large for its cells: make the cells larger", emitter.body))?;
                    let at = [0, 1, 2].map(|k| (p[k] + q[k] + r[k]) / 3.0);
                    if let Some(c) = grid.cell_of(at) {
                        patches.entry(c).or_default().push(Patch { at, normal, area });
                    }
                }
            }
            let cells: Vec<usize> = patches.keys().copied().filter(|c| kind[*c] == Kind::Air).collect();
            require(!cells.is_empty(), format!("emitter {} lies in no air cell of the grid", emitter.body))?;
            let a = 0.5 * emitter.wire_diameter_m;
            let onset = onset_field(a, self.relative_air_density, self.surface_factor);
            let mut pieces = Vec::with_capacity(cells.len());
            for &c in &cells {
                require(emitter_of[c] == usize::MAX, format!("emitter {} shares grid cells with another emitter", emitter.body))?;
                emitter_of[c] = index;
                let (length, direction) = wire_length(&grid, &patches, c);
                let ijk = grid.ijk(c);
                pieces.push(Piece { cell: c, ijk, at: grid.centre(c), size: grid.volume(c).cbrt(), length, direction });
            }
            for segment in segments(&pieces) {
                let length: f64 = segment.iter().map(|p| p.length).sum();
                if !(length > 0.0) {
                    continue;
                }
                // The wire's line charge, shared between the cells it lies in: its potential on
                // the grid is that of a round bar of this radius, the mean over pairs of cells of
                // the log of their distance across the wire.
                let mut log = 0.0;
                for p in &segment {
                    for q in &segment {
                        let d = sub(p.at, q.at);
                        let along = dot(d, p.direction);
                        let across = (dot(d, d) - along * along).max(0.0).sqrt();
                        log += p.length * q.length / (length * length) * across.max(EQUIVALENT_RADIUS * 0.5 * (p.size + q.size)).ln();
                    }
                }
                let r_e = log.exp();
                require(
                    a <= 0.5 * r_e,
                    format!(
                        "emitter {}: the wire is too thick for the cells; it needs cells of at least {:.3} mm",
                        emitter.body,
                        a / (0.5 * EQUIVALENT_RADIUS) * 1e3
                    ),
                )?;
                wires.push(Wire {
                    cells: segment.iter().map(|p| (p.cell, p.length / length)).collect(),
                    emitter: index,
                    length,
                    near: NearWire { a, r_e, onset, mobility: self.mobility_m2_per_vs },
                    volts: sign * (emitter.voltage_v - reference),
                    reach: 0.0,
                    drive: 0.0,
                    field: onset * a / r_e,
                    current: 0.0,
                });
            }
        }

        let eps = |k: Kind| match k {
            Kind::Air => 1.0,
            Kind::Insulator => self.insulator_permittivity,
            Kind::Conductor(_) => f64::INFINITY,
        };
        let grounded: [bool; 6] = std::array::from_fn(|s| self.grounded_sides.iter().any(|g| g == SIDES[s]));
        let ground = -reference * sign;

        // Face coefficients (m) for each unknown cell and side; Dirichlet values beside.
        let mut unknown = vec![usize::MAX; n];
        let mut cells = Vec::new();
        for c in 0..n {
            if !matches!(kind[c], Kind::Conductor(_)) {
                unknown[c] = cells.len();
                cells.push(c);
            }
        }
        let m = cells.len();
        // Per unknown: (side, neighbour unknown or MAX, coefficient, Dirichlet value).
        let mut faces: Vec<[(usize, f64, f64); 6]> = vec![[(usize::MAX, 0.0, 0.0); 6]; m];
        for (u, &c) in cells.iter().enumerate() {
            let ijk = grid.ijk(c);
            for side in 0..6 {
                let axis = side / 2;
                let area = grid.area(c, axis);
                let half = 0.5 * grid.width[axis][ijk[axis]];
                let e_c = eps(kind[c]);
                faces[u][side] = match grid.neighbour(c, side) {
                    Some(nb) => match kind[nb] {
                        Kind::Conductor(index) => (usize::MAX, area * e_c / half, collector_volts[index]),
                        other => {
                            let nb_half = 0.5 * grid.width[axis][grid.ijk(nb)[axis]];
                            (unknown[nb], area / (half / e_c + nb_half / eps(other)), 0.0)
                        }
                    },
                    None if grounded[side] => (usize::MAX, area * e_c / half, ground),
                    None => (usize::MAX, 0.0, 0.0),
                };
            }
        }
        let volume: Vec<f64> = cells.iter().map(|c| grid.volume(*c)).collect();
        let mut g = vec![0.0; m];
        let mut wire_volts = vec![0.0; m];
        for w in &wires {
            for &(c, share) in &w.cells {
                g[unknown[c]] = share * 2.0 * std::f64::consts::PI * w.length / (w.near.r_e / w.near.a).ln();
                wire_volts[unknown[c]] = w.volts;
            }
        }
        require(
            g.iter().any(|v| *v > 0.0) && faces.iter().any(|f| f.iter().any(|(nb, coef, _)| *nb == usize::MAX && *coef > 0.0)),
            "ion_wind: nothing holds the potential (no emitter or no collector next to air)",
        )?;

        let mobility = self.mobility_m2_per_vs;
        // A multigrid preconditioner for the potential.
        let multigrid = {
            let mut offsets = vec![0];
            let mut columns = Vec::new();
            let mut weights = Vec::new();
            let mut extra = vec![0.0; m];
            for u in 0..m {
                for (nb, coef, _) in &faces[u] {
                    if *coef <= 0.0 {
                        continue;
                    }
                    if *nb == usize::MAX {
                        extra[u] += coef;
                    } else {
                        columns.push(*nb);
                        weights.push(*coef);
                    }
                }
                offsets.push(columns.len());
            }
            crate::fvm::PressureMultigrid::from_rows(offsets, columns, weights, extra)?
        };
        let mut phi = vec![0.0; m];
        let mut charge = vec![0.0; m];
        let rhs_of = |source: &[f64], charge: &[f64]| -> Vec<f64> {
            (0..m)
                .map(|u| {
                    let boundary: f64 = faces[u].iter().filter(|(nb, _, _)| *nb == usize::MAX).map(|(_, coef, value)| coef * value).sum();
                    boundary + source[u] + charge[u] * volume[u] / EPSILON_0
                })
                .collect()
        };
        // The voltage the wires' balance is judged against: the emitters' highest.
        let scale = wires.iter().map(|w| w.volts.abs()).fold(0.0, f64::max).max(1.0);
        let mut converged = false;
        let mut iterations = 0;
        let mut sinks = Sinks::default();
        let outer_limit = self.max_iterations.clamp(1, 400);
        // Without ions every wire is a line charge: the voltage each needs per field at r_e.
        {
            let mut source = vec![0.0; m];
            for w in &wires {
                for &(c, _) in &w.cells {
                    source[unknown[c]] += g[unknown[c]] * w.volts;
                }
            }
            conjugate_gradients(&faces, &g, &rhs_of(&source, &charge), &mut phi, &multigrid)?;
            for w in &mut wires {
                let near = w.near.r_e * (w.near.r_e / w.near.a).ln();
                let field = (w.volts - w.mean(&phi, &unknown)) / near;
                w.reach = if field > 0.0 { (w.volts / field).max(near) } else { near };
            }
        }
        let none = vec![0.0; m];
        // How much the currents moved in the last round, weighted by current.
        let mut moved = f64::INFINITY;
        let mut balance = Balance::default();
        let weights: Vec<f64> = wires.iter().map(|w| w.length).collect();
        for _ in 0..outer_limit {
            // The charge needs settling only as tightly as the currents are known.
            let settle = (0.01 * moved).clamp(1e-7, 1e-4);
            // For these wire currents: the potential and the charge, settled together. A wire
            // cell with corona gives the flux its current has at r_e; one without is a line
            // charge (an exact Robin condition through `g`).
            let mut omega: f64 = 0.5;
            let mut previous_swing = f64::INFINITY;
            let mut settled = false;
            for _ in 0..self.max_iterations {
                iterations += 1;
                // Each wire gives its cells the flux of its field at r_e.
                let mut source = vec![0.0; m];
                for w in &wires {
                    let flux = 2.0 * std::f64::consts::PI * w.near.r_e * w.length * w.field;
                    for &(c, share) in &w.cells {
                        source[unknown[c]] += share * flux;
                    }
                }
                conjugate_gradients(&faces, &none, &rhs_of(&source, &charge), &mut phi, &multigrid)?;
                let mut injected = vec![0.0; m];
                for w in &wires {
                    for &(c, share) in &w.cells {
                        injected[unknown[c]] += share * w.current;
                    }
                }
                let (fresh, swept) = sweep(&grid, &kind, &cells, &unknown, &faces, &phi, &injected, mobility, &grounded, collector_volts.len());
                sinks = swept;
                let mut charge_change: f64 = 0.0;
                let mut charge_size: f64 = 0.0;
                for (q, f) in charge.iter_mut().zip(&fresh) {
                    charge_change = charge_change.max((f - *q).abs());
                    charge_size = charge_size.max(f.abs());
                    *q = (1.0 - omega) * *q + omega * f;
                }
                if charge_size == 0.0 || charge_change <= settle * charge_size {
                    settled = true;
                    break;
                }
                // The charge swinging back and forth: smaller shares.
                let swing = charge_change / charge_size;
                if swing > 0.9 * previous_swing {
                    omega = (omega * 0.7).max(0.02);
                } else if swing < 0.5 * previous_swing {
                    omega = (omega * 1.2).min(0.7);
                }
                previous_swing = swing;
            }
            // Each segment's imbalance: the wire's voltage less its near region's and its cells'
            // potential.
            let gap: Vec<f64> = wires.iter().map(|w| w.volts - w.near.voltage(w.field) - w.mean(&phi, &unknown)).collect();
            let worst = gap.iter().map(|v| v.abs()).fold(0.0, f64::max) / scale;
            if settled && moved <= 10.0 * self.tolerance && worst <= self.tolerance {
                converged = true;
                break;
            }
            let now: Vec<f64> = wires.iter().map(|w| w.drive).collect();
            let next = balance.next(&now, &gap, &weights);
            let (mut change, mut total) = (0.0, 0.0);
            for (w, drive) in wires.iter_mut().zip(&next) {
                let before = w.current;
                w.set(*drive, balance.resistance);
                change += (w.current - before).abs();
                total += w.current.max(before);
            }
            moved = if total > 0.0 { change / total } else { 0.0 };
        }

        // Fields at cell centres (normalised polarity), the force and the report.
        let field_at = |u: usize| -> Vec3 {
            let c = cells[u];
            let mut e = [0.0; 3];
            for (axis, value) in e.iter_mut().enumerate() {
                let mut sum = 0.0;
                for side in [2 * axis, 2 * axis + 1] {
                    let (nb, coef, fixed) = faces[u][side];
                    let area = grid.area(c, axis);
                    if coef == 0.0 {
                        continue;
                    }
                    let other = if nb == usize::MAX { fixed } else { phi[nb] };
                    // The field on this cell's side of the face, along +axis.
                    let outward = coef * (phi[u] - other) / (area * eps(kind[c]));
                    sum += if side % 2 == 1 { outward } else { -outward };
                }
                *value = 0.5 * sum;
            }
            Vec3::from(e)
        };
        let mut potential = vec![0.0; n];
        let mut density = vec![0.0; n];
        let mut field = vec![Vec3::ZERO; n];
        let mut force = vec![Vec3::ZERO; n];
        let mut push = Vec3::ZERO;
        let mut peak_field: f64 = 0.0;
        for c in 0..n {
            if let Kind::Conductor(index) = kind[c] {
                potential[c] = sign * collector_volts[index] + reference;
            }
        }
        for (u, &c) in cells.iter().enumerate() {
            let e = field_at(u);
            potential[c] = sign * phi[u] + reference;
            density[c] = sign * charge[u];
            field[c] = e * sign;
            peak_field = peak_field.max(e.norm());
            if kind[c] == Kind::Air {
                // rho E is the same in either polarity.
                force[c] = e * charge[u];
                push += force[c] * volume[u];
            }
        }
        let emitted: Vec<f64> = (0..self.emitters.len()).map(|e| wires.iter().filter(|w| w.emitter == e).map(|w| w.current).sum()).collect();
        let current: f64 = emitted.iter().sum();
        let power: f64 = self.emitters.iter().zip(&emitted).map(|(e, i)| (e.voltage_v - reference).abs() * i).sum::<f64>()
            - self.collectors.iter().zip(&sinks.collectors).map(|(c, i)| (c.voltage_v - reference) * sign * i).sum::<f64>();
        let thrust = push * -1.0;
        let report = json!({
            "converged": converged,
            "iterations": iterations,
            "polarity": if sign > 0.0 { "positive" } else { "negative" },
            "current_a": current,
            "power_w": power,
            "force_on_air_n": push.as_array(),
            "thrust_n": thrust.as_array(),
            "thrust_magnitude_n": thrust.norm(),
            "thrust_per_power_n_per_w": if power > 0.0 { thrust.norm() / power } else { 0.0 },
            "peak_field_v_per_m": peak_field,
            "emitters": self.emitters.iter().zip(&emitted).enumerate().map(|(index, (e, i))| {
                let mine: Vec<&Wire> = wires.iter().filter(|w| w.emitter == index).collect();
                let onset = mine.first().map_or(0.0, |w| w.near.onset);
                let corona: f64 = mine.iter().filter(|w| w.current > 0.0).map(|w| w.length).sum();
                let length: f64 = mine.iter().map(|w| w.length).sum();
                json!({
                    "body": e.body,
                    "voltage_v": e.voltage_v,
                    "wire_diameter_m": e.wire_diameter_m,
                    "wire_length_m": mine.iter().map(|w| w.length).sum::<f64>(),
                    "cells": mine.iter().map(|w| w.cells.len()).sum::<usize>(),
                    "onset_field_v_per_m": onset,
                    "corona_share": if length > 0.0 { corona / length } else { 0.0 },
                    "current_a": i,
                })
            }).collect::<Vec<_>>(),
            "collectors": self.collectors.iter().zip(&sinks.collectors).map(|(c, i)| json!({"body": c.body, "voltage_v": c.voltage_v, "current_a": i})).collect::<Vec<_>>(),
            "lost_to_insulators_a": sinks.insulators,
            "lost_through_sides_a": sinks.sides,
            "trapped_a": sinks.trapped,
            "mobility_m2_per_vs": self.mobility_m2_per_vs,
            "notes": [
                "The ions' drift ignores the air's own motion (one-way coupling): ion drift is far faster than the wind.",
                "The emitter wires do not block the air: they are far thinner than a cell, and their drag is left out.",
                "Insulating surfaces take the ions that reach them; charge they would keep is not modelled.",
            ],
        });
        Ok(Solution {
            dims,
            nodes: grid.nodes,
            uniform: spec.coordinates.is_none(),
            kind_hidden: kind.iter().map(|k| *k != Kind::Air).collect(),
            potential,
            charge: density,
            field,
            force,
            report,
        })
    }
}

/// A small piece of an emitter body's surface.
#[derive(Clone, Copy)]
struct Patch {
    at: [f64; 3],
    normal: [f64; 3],
    area: f64,
}
type Patches = std::collections::BTreeMap<usize, Vec<Patch>>;

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// The length of wire in cell `c`: the length of the piece of wire in the cells around it, in
/// the share of that piece's side surface that lies in the cell. A drawn wire that lies across
/// several cells side by side so counts once, split between them. And the wire's direction there.
fn wire_length(grid: &Grid, patches: &Patches, c: usize) -> (f64, [f64; 3]) {
    let ijk = grid.ijk(c);
    let mut near = Vec::new();
    for dk in -1i64..=1 {
        for dj in -1i64..=1 {
            for di in -1i64..=1 {
                let at = [ijk[0] as i64 + di, ijk[1] as i64 + dj, ijk[2] as i64 + dk];
                if (0..3).any(|a| at[a] < 0 || at[a] >= grid.dims[a] as i64) {
                    continue;
                }
                if let Some(list) = patches.get(&grid.index(at[0] as usize, at[1] as usize, at[2] as usize)) {
                    near.extend_from_slice(list);
                }
            }
        }
    }
    let area = near.iter().map(|p| p.area).sum::<f64>();
    if !(area > 0.0) {
        return (0.0, [0.0, 0.0, 1.0]);
    }
    let mean = [0, 1, 2].map(|a| near.iter().map(|p| p.area * p.at[a]).sum::<f64>() / area);
    let mut cov = [[0.0; 3]; 3];
    for p in &near {
        let d = sub(p.at, mean);
        for r in 0..3 {
            for s in 0..3 {
                cov[r][s] += p.area * d[r] * d[s];
            }
        }
    }
    // The wire's direction: the main axis, by power iteration started off every axis.
    let mut t = [0.6, 0.55, 0.581];
    for _ in 0..60 {
        let next = [0, 1, 2].map(|r| dot(cov[r], t));
        let norm = dot(next, next).sqrt();
        if !(norm > 0.0) {
            break;
        }
        t = next.map(|v| v / norm);
    }
    // The side surface alone: the wire's end faces look along it.
    let side = |p: &Patch| p.area * (1.0 - dot(p.normal, t).powi(2)).max(0.0);
    let total = near.iter().map(side).sum::<f64>();
    if !(total > 0.0) {
        return (0.0, [0.0, 0.0, 1.0]);
    }
    // A uniform piece of length L has the variance L^2 / 12 along itself, which slanted cuts at
    // the cells' faces hardly change.
    let centre = near.iter().map(|p| side(p) * dot(p.at, t)).sum::<f64>() / total;
    let variance = near.iter().map(|p| side(p) * (dot(p.at, t) - centre).powi(2)).sum::<f64>() / total;
    let own = patches.get(&c).map_or(0.0, |list| list.iter().map(side).sum::<f64>());
    ((12.0 * variance).sqrt() * own / total, t)
}

/// The part of a wire in one cell.
#[derive(Clone)]
struct Piece {
    cell: usize,
    ijk: [usize; 3],
    at: [f64; 3],
    size: f64,
    length: f64,
    direction: [f64; 3],
}

/// The wire in segments of about three cells. Along a wire the corona hardly changes from cell to
/// cell, and how a wire's length falls to the cells it crosses is an accident of the grid: a
/// sliver of wire alone in a cell would have no current of its own to speak of.
fn segments(pieces: &[Piece]) -> Vec<Vec<Piece>> {
    let mut left: Vec<Piece> = pieces.to_vec();
    let mut out: Vec<Vec<Piece>> = Vec::new();
    while let Some(seed) = left.first().map(|p| p.ijk) {
        let (near, far): (Vec<Piece>, Vec<Piece>) = left.into_iter().partition(|p| (0..3).all(|a| p.ijk[a].abs_diff(seed[a]) <= 1));
        out.push(near);
        left = far;
    }
    let middle = |s: &[Piece]| [0, 1, 2].map(|a| s.iter().map(|p| p.at[a]).sum::<f64>() / s.len() as f64);
    // Short ends left over join the nearest segment.
    let (mut whole, short): (Vec<_>, Vec<_>) = out.into_iter().partition(|s| s.iter().map(|p| p.length).sum::<f64>() >= 1.5 * s[0].size);
    for s in short {
        let at = middle(&s);
        let distance = |o: &Vec<Piece>| {
            let d = sub(middle(o), at);
            dot(d, d)
        };
        let nearest = (0..whole.len()).min_by(|a, b| distance(&whole[*a]).total_cmp(&distance(&whole[*b])));
        match nearest {
            Some(k) if distance(&whole[k]).sqrt() <= 4.0 * s[0].size => whole[k].extend(s),
            _ => whole.push(s),
        }
    }
    whole
}

/// Finds the wire segments' drives (`Wire::drive`) at which every segment is balanced. The
/// imbalance falls nearly in proportion to the currents (the ions' own charge shields the wires),
/// each segment's also with its neighbours'; so the steps are a common resistance's, corrected
/// by what the last rounds showed (Anderson acceleration).
#[derive(Default)]
struct Balance {
    /// The imbalance's fall per current per length as the first current showed it, V m/A.
    resistance: f64,
    /// The same at the present currents, where the ions' own field pulls more of them away.
    slope: f64,
    /// Rounds the steps are learnt from, fewer after each setback.
    depth: usize,
    /// The mean imbalance at the onset of corona, before any current.
    first: Option<f64>,
    /// The last rounds' drives and imbalances.
    history: Vec<(Vec<f64>, Vec<f64>)>,
    best: Option<(f64, Vec<f64>)>,
}

/// Rounds the steps are learnt from.
const HISTORY: usize = 10;
/// The current per length that shows the resistance, A/m.
const FIRST_CURRENT: f64 = 1e-5;

impl Balance {
    fn next(&mut self, now: &[f64], gap: &[f64], weights: &[f64]) -> Vec<f64> {
        let n = now.len();
        let weight: f64 = weights.iter().sum();
        let inner = |a: &[f64], b: &[f64]| (0..n).map(|k| weights[k] * a[k] * b[k]).sum::<f64>() / weight;
        let mean = (0..n).map(|k| weights[k] * gap[k]).sum::<f64>() / weight;
        let Some(first) = self.first else {
            self.first = Some(mean);
            return vec![FIRST_CURRENT; n];
        };
        if self.resistance <= 0.0 {
            self.resistance = ((first - mean) / FIRST_CURRENT).max(1e3);
            self.slope = self.resistance;
            self.depth = HISTORY;
        }
        let size = inner(gap, gap).sqrt();
        // Much worse than the best round: back to it, with smaller steps and nothing learnt.
        if let Some((least, at)) = &self.best {
            if size > 3.0 * least && !self.history.is_empty() {
                let back = at.clone();
                self.depth = (self.depth / 2).max(2);
                self.history.clear();
                return back;
            }
        }
        if self.best.as_ref().map_or(true, |(least, _)| size < *least) {
            self.best = Some((size, now.to_vec()));
        }
        let average = |v: &[f64]| (0..n).map(|k| weights[k] * v[k]).sum::<f64>() / weight;
        if let Some((x, g)) = self.history.last() {
            let (moved, fell) = (average(now) - average(x), average(g) - mean);
            if moved.abs() > 0.05 * average(now).abs() && fell * moved > 0.0 {
                self.slope = (fell / moved).clamp(0.2 * self.slope, 5.0 * self.slope);
            }
        }
        let step: Vec<f64> = gap.iter().map(|v| v / self.slope).collect();
        let mut next: Vec<f64> = (0..n).map(|k| now[k] + step[k]).collect();
        // The mix of the last rounds' differences that cancels this round's step best.
        let differences: Vec<(Vec<f64>, Vec<f64>)> = self
            .history
            .iter()
            .map(|(x, f)| ((0..n).map(|k| now[k] - x[k]).collect(), (0..n).map(|k| step[k] - f[k] / self.slope).collect()))
            .collect();
        let m = differences.len();
        let mut matrix: Vec<Vec<f64>> = (0..m)
            .map(|r| {
                let mut row: Vec<f64> = (0..m).map(|c| inner(&differences[r].1, &differences[c].1)).collect();
                row[r] *= 1.0 + 1e-8;
                row.push(inner(&differences[r].1, &step));
                row
            })
            .collect();
        if let Some(mix) = solve_small(&mut matrix) {
            for (g, (dx, df)) in mix.iter().zip(&differences) {
                for k in 0..n {
                    next[k] -= g * (dx[k] + df[k]);
                }
            }
        }
        if self.history.len() >= self.depth {
            self.history.remove(0);
        }
        self.history.push((now.to_vec(), gap.to_vec()));
        let most = (2.0 * average(now).abs()).max(2.0 * size / self.slope);
        (0..n).map(|k| next[k].clamp(now[k] - most, now[k] + most)).collect()
    }
}

/// Solves a small system given as rows with their right-hand side last; none if it is singular.
fn solve_small(a: &mut [Vec<f64>]) -> Option<Vec<f64>> {
    let m = a.len();
    for c in 0..m {
        let pivot = (c..m).max_by(|x, y| a[*x][c].abs().total_cmp(&a[*y][c].abs()))?;
        a.swap(c, pivot);
        if !(a[c][c].abs() > f64::MIN_POSITIVE) {
            return None;
        }
        for r in c + 1..m {
            let factor = a[r][c] / a[c][c];
            for k in c..=m {
                a[r][k] -= factor * a[c][k];
            }
        }
    }
    let mut x = vec![0.0; m];
    for r in (0..m).rev() {
        let known: f64 = (r + 1..m).map(|k| a[r][k] * x[k]).sum();
        x[r] = (a[r][m] - known) / a[r][r];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// A segment of an emitter wire.
struct Wire {
    /// The cells it lies in, each with its share of the length.
    cells: Vec<(usize, f64)>,
    emitter: usize,
    length: f64,
    near: NearWire,
    volts: f64,
    /// The voltage it needs per field at r_e while it has no corona, m.
    reach: f64,
    /// What sets its field, A/m: with corona its current per length; below zero, how far it is
    /// short of corona, as the current that would take the same voltage.
    drive: f64,
    /// The field at r_e, V/m.
    field: f64,
    /// The current it gives off, A.
    current: f64,
}

impl Wire {
    fn set(&mut self, drive: f64, resistance: f64) {
        self.drive = drive;
        self.current = drive.max(0.0) * self.length;
        self.field = if drive >= 0.0 {
            self.near.field_from_current(drive)
        } else {
            (self.near.onset * self.near.a / self.near.r_e + drive * resistance / self.reach).max(0.0)
        };
    }

    /// The grid's potential at the segment.
    fn mean(&self, phi: &[f64], unknown: &[usize]) -> f64 {
        self.cells.iter().map(|(c, share)| share * phi[unknown[*c]]).sum()
    }
}

/// Solve `sum coef (phi - phi_nb) + g phi = rhs` by multigrid-preconditioned conjugate
/// gradients, starting from `x`.
fn conjugate_gradients(
    faces: &[[(usize, f64, f64); 6]],
    g: &[f64],
    rhs: &[f64],
    x: &mut [f64],
    multigrid: &crate::fvm::PressureMultigrid,
) -> Result<()> {
    let m = rhs.len();
    let diagonal: Vec<f64> = (0..m).map(|u| faces[u].iter().map(|f| f.1).sum::<f64>() + g[u]).collect();
    require(diagonal.iter().all(|d| *d > 0.0), "ion_wind: a cell of the potential is cut off from every electrode")?;
    let apply = |v: &[f64], out: &mut [f64]| -> Result<()> {
        crate::core::parallel_fill(out, |u, o| {
            let mut s = diagonal[u] * v[u];
            for (nb, coef, _) in &faces[u] {
                if *nb != usize::MAX {
                    s -= coef * v[*nb];
                }
            }
            *o = s;
        });
        Ok(())
    };
    // The solver stops at a residual of tolerance x max(rms(rhs), 1): ask for 1e-9 x rms(rhs).
    let rms = (rhs.iter().map(|v| v * v).sum::<f64>() / m.max(1) as f64).sqrt();
    let config =
        crate::core::LinearConfig { max_iterations: 2000, relative_tolerance: (1e-9 * rms / rms.max(1.0)).max(1e-300), ..Default::default() };
    let result = crate::core::preconditioned_conjugate_gradient(rhs, x, apply, multigrid, config)?;
    require(result.converged, "ion_wind: the potential did not converge")
}

/// The charge (normalised polarity) that carries `source` (A per cell) along the field, upwind,
/// and where it leaves.
#[allow(clippy::too_many_arguments)]
fn sweep(
    grid: &Grid,
    kind: &[Kind],
    cells: &[usize],
    unknown: &[usize],
    faces: &[[(usize, f64, f64); 6]],
    phi: &[f64],
    source: &[f64],
    mobility: f64,
    grounded: &[bool; 6],
    collectors: usize,
) -> (Vec<f64>, Sinks) {
    let m = cells.len();
    let mut order: Vec<usize> = (0..m).filter(|u| kind[cells[*u]] == Kind::Air).collect();
    order.sort_by(|a, b| phi[*b].total_cmp(&phi[*a]));
    let mut q = vec![0.0; m];
    // Air-side field out through each face (V/m, positive outward).
    let out_field = |u: usize, side: usize| -> f64 {
        let (nb, coef, fixed) = faces[u][side];
        if coef == 0.0 {
            return 0.0;
        }
        let other = if nb == usize::MAX { fixed } else { phi[nb] };
        coef * (phi[u] - other) / grid.area(cells[u], side / 2)
    };
    let mut inflow = vec![0.0; m];
    let mut sinks = Sinks { collectors: vec![0.0; collectors], ..Sinks::default() };
    for &u in &order {
        let c = cells[u];
        let mut out = 0.0;
        for side in 0..6 {
            let e = out_field(u, side);
            if e > 0.0 {
                out += mobility * e * grid.area(c, side / 2);
            }
        }
        let carried = source[u] + inflow[u];
        if out <= 0.0 {
            sinks.trapped += carried;
            continue;
        }
        q[u] = carried / out;
        for side in 0..6 {
            let e = out_field(u, side);
            if e <= 0.0 {
                continue;
            }
            let current = mobility * e * grid.area(c, side / 2) * q[u];
            match grid.neighbour(c, side) {
                Some(nb) => match kind[nb] {
                    Kind::Air => inflow[unknown[nb]] += current,
                    Kind::Insulator => sinks.insulators += current,
                    Kind::Conductor(index) => {
                        if let Some(slot) = sinks.collectors.get_mut(index) {
                            *slot += current;
                        }
                    }
                },
                None if grounded[side] => sinks.sides += current,
                None => sinks.trapped += current,
            }
        }
    }
    (q, sinks)
}

impl Solution {
    /// The acceleration (m/s^2) the ions give the air in each cell of the flow mesh.
    pub fn acceleration(&self, case: &CollocatedFlowCase, centres: impl Iterator<Item = Vec3>) -> Result<Vec<Vec3>> {
        let density = case.config.density;
        require(density.is_finite() && density > 0.0, "ion_wind needs a positive air density")?;
        centres
            .map(|centre| {
                let [i, j, k] = super::porous::background_index(case, centre)
                    .ok_or_else(|| SolverError::InvalidInput("a flow cell lies outside the ion wind's grid".into()))?;
                let c = (k * self.dims[1] + j) * self.dims[0] + i;
                Ok(self.force.get(c).copied().unwrap_or(Vec3::ZERO) / density)
            })
            .collect()
    }

    /// `ion_wind.json`, and on a grid of equal cells `ion_wind.vti` with the potential, field,
    /// charge and force.
    pub fn write(&self, out: &Path, m: &mut super::RunManifest) -> Result<()> {
        std::fs::write(out.join("ion_wind.json"), serde_json::to_vec_pretty(&self.report)?)?;
        m.files.push("ion_wind.json".into());
        if let Some(v) = self.report.get("current_a").and_then(serde_json::Value::as_f64) {
            m.metrics.insert("ion_current_a".into(), v);
        }
        if let Some(v) = self.report.get("thrust_magnitude_n").and_then(serde_json::Value::as_f64) {
            m.metrics.insert("ion_thrust_n".into(), v);
        }
        if !self.uniform {
            return Ok(());
        }
        let [nx, ny, nz] = self.dims;
        let h = [0, 1, 2].map(|a| self.nodes[a].get(1).copied().unwrap_or(0.0) - self.nodes[a].first().copied().unwrap_or(0.0));
        let mut v = String::new();
        let _ = writeln!(v, "<?xml version=\"1.0\"?>");
        let _ = writeln!(v, "<VTKFile type=\"ImageData\" version=\"0.1\" byte_order=\"LittleEndian\">");
        let _ = writeln!(v, "<ImageData WholeExtent=\"0 {nx} 0 {ny} 0 {nz}\" Origin=\"0 0 0\" Spacing=\"{:e} {:e} {:e}\">", h[0], h[1], h[2]);
        let _ = writeln!(v, "<Piece Extent=\"0 {nx} 0 {ny} 0 {nz}\">\n<CellData>");
        let mut array = |name: &str, kind: &str, value: &dyn Fn(usize) -> String| {
            let _ = writeln!(v, "<DataArray type=\"{kind}\" Name=\"{name}\" format=\"ascii\">");
            for c in 0..self.potential.len() {
                v.push_str(&value(c));
                v.push(if c % 16 == 15 { '\n' } else { ' ' });
            }
            let _ = writeln!(v, "\n</DataArray>");
        };
        array("ion_force_n_per_m3", "Float32", &|c| format!("{:.6e}", self.force[c].norm()));
        array("charge_density_c_per_m3", "Float32", &|c| format!("{:.6e}", self.charge[c]));
        array("electric_field_v_per_m", "Float32", &|c| format!("{:.6e}", self.field[c].norm()));
        array("potential_v", "Float32", &|c| format!("{:.6e}", self.potential[c]));
        array("vtkGhostType", "UInt8", &|c| if self.kind_hidden[c] { "32".into() } else { "0".into() });
        let _ = writeln!(v, "</CellData>\n</Piece>\n</ImageData>\n</VTKFile>");
        std::fs::write(out.join("ion_wind.vti"), v)?;
        m.files.push("ion_wind.vti".into());
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_near_wire_region_is_a_line_charge_below_onset_and_a_corona_above() {
        let near = NearWire { a: 5e-5, r_e: 2e-4, onset: onset_field(5e-5, 1.0, 1.0), mobility: 2e-4 };
        // Peek: 3.1 MV/m (1 + 0.0308 / sqrt(5e-5 m)) = 16.6 MV/m for a 0.1 mm wire.
        assert!((near.onset - 16.60e6).abs() < 0.05e6, "{}", near.onset);
        let below = near.onset * near.a / near.r_e * 0.9;
        assert_eq!(near.current(below), 0.0);
        assert!((near.voltage(below) - below * near.r_e * (4.0f64).ln()).abs() < 1e-9 * near.voltage(below));
        // Above onset the field at the wire stays at onset: E(a) from the formula is E0.
        let above = near.onset * near.a / near.r_e * 1.5;
        assert!(near.current(above) > 0.0);
        // The voltage rises with the field, and field_for inverts it.
        let dv = near.voltage(above);
        assert!(dv > near.voltage(below));
        assert!((near.field_for(dv) - above).abs() < 1e-6 * above);
        // Continuous through onset.
        let at = near.onset * near.a / near.r_e;
        assert!((near.voltage(at * (1.0 + 1e-9)) - near.voltage(at)).abs() < 1e-3);
    }
}
