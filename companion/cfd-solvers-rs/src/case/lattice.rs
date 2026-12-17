//! `collocated_flow3d` on a graphics card (`gpu_lattice_flow_v1`): the case's `gpu` member runs
//! the flow as lattice Boltzmann (D3Q19, Smagorinsky large-eddy simulation) on a lattice
//! `refine` times finer than the case's grid along each axis, instead of the finite-volume
//! solver. The case's grid must be of equal cubes. Solids are the grid obstacles and the surface
//! bodies, taken cell by cell on the lattice; fans, porous blocks, fixed-velocity inlets, the
//! external fan, pressure openings, slip sides and rotating regions are carried over. A region's
//! solids' surfaces move while the parts stand, or, with `motion: turning`, its parts turn
//! through the lattice: marked where they stand at the start, each step they fill the cells
//! they have turned to, a body by the share of the cell it covers (so its surface moves
//! smoothly, not cell by cell), a porous block by its drag on the air moving past it. An inlet or
//! opening on a body's face (`face_conditions`) makes boundary cells of the body's lattice cells
//! behind the face. Heat is solved after the flow, on the
//! case's grid, as the finite-volume run solves it; with `thermal.buoyancy` it is stepped with
//! the flow and lifts the air.
//! Goals are followed on the case's grid, on the flow averaged between their evaluations. Dust is
//! followed through the grid's mean flow. With cut cells, a lattice cell a body's surface crosses
//! keeps its air and turns back the share of the flow the body fills (Noble and Torczynski 1998).
//! The other finite-volume members are refused: a run never drops what the case asked for.
//!
//! The fields are written on the case's grid, each cell the mean of its lattice cells, in the
//! finite-volume run's files and names, so whatever reads those reads these.
use super::{
    fan::FanInlet,
    internal_fan::{curve_pressure, swirl_speed},
    poly::{CollocatedFlowCase, GpuLattice, PolyMeshSpec, Progress},
    write_field, RunManifest,
};
use crate::{
    core::Vec3,
    fvm::{PressureBoundaryType, TurbulenceModel, VelocityBoundaryType},
    gpu::{
        self,
        lattice::{self as lb, FanGpu, ProbeGpu, RegionGpu, Setup},
        split::Split,
    },
    io::{self, DataArray, VtuMesh},
    require, Result, SolverError,
};
use std::path::Path;

/// The most lattice cells a run may ask for, whatever the card: a bound on what a hostile case
/// can allocate on the host for the cell kinds and the fields read back.
pub const MAX_LATTICE_CELLS: usize = 1 << 30;
/// Lattice steps between looks at the fans and the progress.
const CONTROL_STEPS: usize = 20;
/// How many times the flow is read back for the mean that carries the heat.
const FLOW_SAMPLES: usize = 32;
/// The most steps the energy equation takes in a run whose heat drives the flow.
const HEAT_STEPS: usize = 4000;
/// The temperature rise the lattice's speed scale allows for where heat drives the flow, K.
const BUOYANT_RISE_K: f64 = 30.0;

/// How many times the flow is read back between two evaluations of the goals.
const GOAL_LOOKS: usize = 8;

/// The flow the goals read, summed over the looks since their last evaluation: the volume flow
/// through each face of the goals' mesh, and each cell's velocity and kinematic pressure.
#[derive(Default)]
struct GoalFlow {
    flux: Vec<f64>,
    velocity: Vec<Vec3>,
    pressure: Vec<f64>,
    looks: u32,
}

impl GoalFlow {
    fn add(&mut self, flux: &[f64], velocity: &[Vec3], pressure: &[f64]) {
        if self.looks == 0 {
            self.flux = flux.to_vec();
            self.velocity = velocity.to_vec();
            self.pressure = pressure.to_vec();
        } else {
            for (sum, v) in self.flux.iter_mut().zip(flux) {
                *sum += v;
            }
            for (sum, v) in self.velocity.iter_mut().zip(velocity) {
                *sum = *sum + *v;
            }
            for (sum, v) in self.pressure.iter_mut().zip(pressure) {
                *sum += v;
            }
        }
        self.looks += 1;
    }

    /// The means, and a fresh start.
    fn take(&mut self) -> (Vec<f64>, Vec<Vec3>, Vec<f64>) {
        let by = 1.0 / f64::from(self.looks.max(1));
        self.looks = 0;
        (
            std::mem::take(&mut self.flux).into_iter().map(|v| v * by).collect(),
            std::mem::take(&mut self.velocity).into_iter().map(|v| v * by).collect(),
            std::mem::take(&mut self.pressure).into_iter().map(|v| v * by).collect(),
        )
    }
}

/// With cut cells, the most points along an axis a lattice cell's filled share is measured on,
/// and the most such points in all.
const CUT_SUB: usize = 4;
const MAX_CUT_POINTS: usize = 1 << 28;

const SIDES: [&str; 6] = ["left", "right", "bottom", "top", "front", "back"];

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("the graphics-card flow solver does not do {what} yet; run the case without `gpu`"))
}

struct Scales {
    /// Lattice cell size (m) and step (s).
    dx: f64,
    dt: f64,
}

impl Scales {
    fn speed(&self) -> f64 {
        self.dx / self.dt
    }
}

struct FanControl {
    name: String,
    unit: [f64; 3],
    /// Block centre (lattice cells), length along the direction and cross-section (m, m²).
    centre: [f64; 3],
    length: f64,
    area: f64,
    floor_cells: f64,
    omega: Option<f64>,
    pressure_rise: f64,
    flow: f64,
    within: bool,
    history: Vec<(usize, f64, f64)>,
}

impl FanControl {
    fn gpu(&self, s: &Scales, density: f64) -> FanGpu {
        let lattice = (s.dt / s.dx) * (s.dt / s.dx);
        let push = self.pressure_rise / (density * self.length) * s.dt * s.dt / s.dx;
        let axial = (self.flow / self.area).max(0.0) / s.speed();
        FanGpu {
            axis: [self.unit[0] as f32, self.unit[1] as f32, self.unit[2] as f32, push as f32],
            centre: [self.centre[0] as f32, self.centre[1] as f32, self.centre[2] as f32, (axial / (self.length / s.dx)) as f32],
            shape: [(self.pressure_rise / density * lattice) as f32, self.omega.map_or(0.0, |w| w * s.dt) as f32, self.floor_cells as f32, 0.0],
        }
    }
}

/// The side's axis and whether it is the high end.
fn side_axis(side: usize) -> (usize, bool) {
    (side / 2, side % 2 == 1)
}

pub(super) fn run(case: &CollocatedFlowCase, settings: &GpuLattice, out: &Path, m: &mut RunManifest) -> Result<()> {
    for (present, what) in [
        (case.dust.is_some() && !case.rotating_regions.is_empty(), "dust with rotating regions"),
        (case.cut_cells && !case.rotating_regions.is_empty(), "cut cells with rotating regions"),
        (case.cut_cells && !case.face_conditions.is_empty(), "conditions on body faces with cut cells"),
        (!case.transferred.is_empty(), "transferred boundary conditions"),
        (case.ion_wind.is_some(), "ionic wind (run it on the processor)"),
        (case.mesh.xy_shear != 0.0, "sheared grids"),
        (
            case.turbulence.is_some_and(|t| !matches!(t.model, TurbulenceModel::Smagorinsky | TurbulenceModel::Laminar)),
            "turbulence models other than Smagorinsky",
        ),
    ] {
        if present {
            return Err(unsupported(what));
        }
    }
    // Cut cells are the lattice's own here: what is solved on the case's grid (heat, goals,
    // dust) keeps the grid's whole cells.
    let cut = case.cut_cells;
    let whole_cells;
    let case = if cut {
        whole_cells = CollocatedFlowCase { cut_cells: false, ..case.clone() };
        &whole_cells
    } else {
        case
    };
    // Parts that turn through the grid are no solids of it: per region, their bodies (a body
    // thinner than a grid cell too, which the lattice may well resolve) and porous blocks.
    let all_parts = case;
    let standing;
    let mut turning_bodies: Vec<(String, Vec<super::bodies::SurfaceBody>)> = Vec::new();
    let mut turning_porous: Vec<(String, String)> = Vec::new();
    let case = match super::turning::TurningParts::split(case)? {
        Some((mut still, parts)) => {
            for part in parts {
                let (region, mut bodies, porous, thin) = part.into_parts();
                for name in thin {
                    if let Some(at) = still.bodies.iter().position(|b| b.name == name) {
                        bodies.push(still.bodies.remove(at));
                    }
                }
                turning_porous.extend(porous.into_iter().map(|block| (block.name, region.name.clone())));
                turning_bodies.push((region.name, bodies));
            }
            standing = still;
            &standing
        }
        None => case,
    };
    let turns = !turning_bodies.is_empty();
    require((1..=16).contains(&settings.refine), "gpu.refine must be 1 to 16")?;
    require((1..=settings.refine).contains(&settings.output_refine), "gpu.output_refine must be 1 to gpu.refine")?;
    require(settings.smagorinsky.is_finite() && (0.0..=0.5).contains(&settings.smagorinsky), "gpu.smagorinsky must be 0 to 0.5")?;
    require(settings.lattice_speed.is_finite() && (0.01..=0.15).contains(&settings.lattice_speed), "gpu.lattice_speed must be 0.01 to 0.15")?;
    let config = &case.config;
    require(config.density.is_finite() && config.density > 0.0, "density must be positive")?;
    require(config.kinematic_viscosity.is_finite() && config.kinematic_viscosity > 0.0, "kinematic viscosity must be positive")?;
    let d = case.mesh.dimensions;
    let l = [case.mesh.lengths.x, case.mesh.lengths.y, case.mesh.lengths.z];
    require(d.iter().all(|n| *n > 0) && l.iter().all(|x| x.is_finite() && *x > 0.0), "positive grid dimensions and lengths required")?;
    // The lattice: cubes `refine` times smaller than the grid's smallest cell side, as many
    // along each axis as fill the domain to the nearest whole cube. A grid of cubes gets
    // `refine` lattice cells per cell; a grid whose cells differ a little between the axes gets
    // lattice cells that are cubes to within half a cell over the whole domain. A grid with
    // node coordinates of its own (locally refined) gets the one lattice too, as fine everywhere
    // as its smallest cell asks: a larger cell of it holds more lattice cells.
    case.mesh.check_coordinates()?;
    let uneven = case.mesh.coordinates.is_some();
    let nodes: [Vec<f64>; 3] = [0, 1, 2].map(|a| case.mesh.nodes(a));
    let h = case.mesh.min_width();
    require(h.is_finite() && h > 0.0, "the grid's cells need a positive width")?;
    let r = settings.refine;
    let n = [0, 1, 2].map(|a| ((l[a] * r as f64 / h).round() as usize).max(1));
    // The lattice index of the grid's node plane `c` along axis `a`.
    let planes: [Vec<usize>; 3] = [0, 1, 2].map(|a| {
        (0..=d[a])
            .map(|c| match nodes[a].get(c).filter(|_| uneven) {
                Some(x) => ((x / l[a] * n[a] as f64).round().max(0.0) as usize).min(n[a]),
                None => (c * n[a] + d[a] / 2) / d[a],
            })
            .collect()
    });
    require(
        planes.iter().all(|p| p.windows(2).all(|w| w[0] < w[1])),
        "a cell of the grid holds no lattice cell: raise gpu.refine",
    )?;
    let edge = |a: usize, c: usize| planes[a].get(c).copied().unwrap_or(n[a]);
    // The grid cell along axis `a` that holds coordinate `x`.
    let cell_at = |a: usize, x: f64| nodes[a].partition_point(|v| *v <= x).saturating_sub(1).min(d[a] - 1);
    // The grid cell each lattice cell lies in, by axis.
    let grid_of: [Vec<usize>; 3] = [0, 1, 2].map(|a| (0..d[a]).flat_map(|c| std::iter::repeat_n(c, edge(a, c + 1) - edge(a, c))).collect());
    let cells = n.iter().try_fold(1usize, |p, x| p.checked_mul(*x)).filter(|c| *c <= MAX_LATTICE_CELLS);
    let cells =
        cells.ok_or_else(|| SolverError::InvalidInput(format!("the lattice may have at most {MAX_LATTICE_CELLS} cells: lower gpu.refine")))?;
    let dx = h / r as f64;
    // The lattice cells' true sides, for areas and positions.
    let spacing = [l[0] / n[0] as f64, l[1] / n[1] as f64, l[2] / n[2] as f64];
    let index = |i: usize, j: usize, k: usize| (k * n[1] + j) * n[0] + i;

    // Solids: grid obstacles, then surface bodies, cell by cell on the lattice.
    let mut solid = vec![false; cells];
    let fill = |solid: &mut [bool], min: [usize; 3], max: [usize; 3]| {
        for k in edge(2, min[2])..edge(2, max[2]) {
            for j in edge(1, min[1])..edge(1, max[1]) {
                for i in edge(0, min[0])..edge(0, max[0]) {
                    if let Some(slot) = solid.get_mut(index(i, j, k)) {
                        *slot = true;
                    }
                }
            }
        }
    };
    let inside = |min: [usize; 3], max: [usize; 3]| (0..3).all(|a| min[a] < max[a] && max[a] <= d[a]);
    for obstacle in &case.obstacles {
        require(inside(obstacle.min, obstacle.max), "obstacle bounds must be nonempty grid cell indices within dimensions")?;
        fill(&mut solid, obstacle.min, obstacle.max);
    }
    let fine = PolyMeshSpec { dimensions: n, lengths: case.mesh.lengths, xy_shear: 0.0, coordinates: None, open_sides: vec![] };
    // With cut cells, a lattice cell a body's surface crosses keeps its air: how much of it the
    // bodies fill is measured on `sub` points along each axis, by the rule that says whether a
    // cell's centre is inside, and the cell is solid only when all of it is filled. `cover` is
    // each cell's filled share, in 255ths (empty without cut cells).
    let mut cover: Vec<u8> = Vec::new();
    if cut && !case.bodies.is_empty() {
        let sub = (1..=CUT_SUB).rev().find(|s| cells.saturating_mul(s * s * s) <= MAX_CUT_POINTS).unwrap_or(1);
        require(sub >= 2, "the lattice is too fine for cut cells: lower gpu.refine, or leave cut cells out")?;
        let finer = PolyMeshSpec { dimensions: [n[0] * sub, n[1] * sub, n[2] * sub], ..fine.clone() };
        let mut filled = vec![false; cells * sub * sub * sub];
        for body in &case.bodies {
            for (slot, inside) in filled.iter_mut().zip(body.voxelize(&finer)?) {
                *slot |= inside;
            }
        }
        let mut count = vec![0u8; cells];
        for (at, _) in filled.iter().enumerate().filter(|(_, inside)| **inside) {
            let (i, j, k) = (at % (n[0] * sub) / sub, at / (n[0] * sub) % (n[1] * sub) / sub, at / (n[0] * sub * n[1] * sub) / sub);
            if let Some(slot) = count.get_mut(index(i, j, k)) {
                *slot += 1;
            }
        }
        let all = (sub * sub * sub) as u32;
        cover = count.iter().map(|c| (u32::from(*c) * 255 / all) as u8).collect();
        for (slot, c) in solid.iter_mut().zip(&count) {
            *slot |= u32::from(*c) == all;
        }
    } else {
        for body in &case.bodies {
            for (slot, inside) in solid.iter_mut().zip(body.voxelize(&fine)?) {
                *slot |= inside;
            }
        }
    }

    // The sides: walls unless the case says otherwise.
    let side_of = |name: &str| SIDES.iter().position(|s| *s == name);
    let mut sides = [0u32; 6];
    let mut inlets = [[0.0f64; 3]; lb::INLETS];
    let mut side_inlet: [Option<usize>; 6] = [None; 6];
    let mut side_open = [false; 6];
    let mut next_inlet = 0;
    let mut pressure: Option<f64> = None;
    // Conditions on body faces: a patch that lets air through makes boundary cells of the
    // body's cells behind its face (`face_kind`: such a cell's word); a wall stays the wall.
    let condition_of = |name: &str| case.face_conditions.iter().position(|c| c.name == name);
    let mut face_kind: Vec<Option<u32>> = vec![None; case.face_conditions.len()];
    for b in &case.velocity_boundaries {
        let Some(side) = side_of(&b.patch) else {
            if let Some(slot) = condition_of(&b.patch).and_then(|ci| face_kind.get_mut(ci)) {
                match b.kind {
                    VelocityBoundaryType::Slip => return Err(unsupported("slip on body faces")),
                    VelocityBoundaryType::ZeroGradient => {
                        slot.get_or_insert(lb::cell(lb::PRESSURE, 0, 0, 0, 0) | lb::BODY_FACE);
                    }
                    VelocityBoundaryType::FixedValue if b.value == Vec3::ZERO => {}
                    VelocityBoundaryType::FixedValue => {
                        require(next_inlet < lb::INLETS - 1, "at most 7 inlets are supported on the graphics card")?;
                        inlets[next_inlet] = [b.value.x, b.value.y, b.value.z];
                        *slot = Some(lb::cell(lb::VELOCITY, 0, 0, next_inlet, 0) | lb::BODY_FACE);
                        next_inlet += 1;
                    }
                }
                continue;
            }
            // A solid's own patch: only the stationary wall it already is.
            require(
                b.kind == VelocityBoundaryType::FixedValue && b.value == Vec3::ZERO,
                "obstacle velocity boundaries must be stationary no-slip walls",
            )?;
            continue;
        };
        match b.kind {
            VelocityBoundaryType::Slip => sides[side] = 1,
            VelocityBoundaryType::ZeroGradient => side_open[side] = true,
            VelocityBoundaryType::FixedValue if b.value == Vec3::ZERO => {}
            VelocityBoundaryType::FixedValue => {
                require(next_inlet < lb::INLETS - 1, "at most 7 inlets are supported on the graphics card")?;
                inlets[next_inlet] = [b.value.x, b.value.y, b.value.z];
                side_inlet[side] = Some(next_inlet);
                next_inlet += 1;
            }
        }
    }
    for b in &case.pressure_boundaries {
        let Some(side) = side_of(&b.patch) else {
            if let Some(slot) = condition_of(&b.patch).and_then(|ci| face_kind.get_mut(ci)).filter(|_| b.kind == PressureBoundaryType::FixedValue) {
                require(pressure.is_none_or(|p| p == b.value), "the graphics-card flow solver takes one fixed pressure for all openings")?;
                pressure = Some(b.value);
                slot.get_or_insert(lb::cell(lb::PRESSURE, 0, 0, 0, 0) | lb::BODY_FACE);
            }
            continue;
        };
        if b.kind == PressureBoundaryType::FixedValue {
            require(pressure.is_none_or(|p| p == b.value), "the graphics-card flow solver takes one fixed pressure for all openings")?;
            pressure = Some(b.value);
            side_open[side] = true;
        }
    }
    let through_faces = face_kind.iter().any(Option::is_some);
    if through_faces && case.thermal.is_some() {
        // As on the processor: flow through a body's face would carry heat out of the solid.
        return Err(unsupported("flow through body faces with heat"));
    }
    // The external fan owns its side's velocity.
    let mut external: Option<(usize, usize, &FanInlet)> = None;
    if let Some(fan) = &case.fan {
        let side = side_of(&fan.patch).ok_or_else(|| SolverError::InvalidInput("the fan's patch must be a side of the domain".into()))?;
        require(next_inlet < lb::INLETS - 1, "at most 7 inlets are supported on the graphics card")?;
        side_inlet[side] = Some(next_inlet);
        side_open[side] = false;
        external = Some((side, next_inlet, fan));
        next_inlet += 1;
    }

    // Reference speed, and from it the step.
    let extent = |min: [usize; 3], max: [usize; 3], a: usize| match (nodes[a].get(min[a]), nodes[a].get(max[a])) {
        (Some(low), Some(high)) => high - low,
        _ => 0.0,
    };
    let mut fastest = [case.initial_velocity.x, case.initial_velocity.y, case.initial_velocity.z].iter().fold(0.0f64, |m, v| m.max(v.abs()));
    for v in inlets.iter().take(next_inlet) {
        fastest = fastest.max((v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt());
    }
    for fan in &case.internal_fans {
        require(inside(fan.min, fan.max), format!("internal fan {} must be a nonempty block of grid cells", fan.name))?;
        let axis = fan.direction.axis();
        let area: f64 = (0..3).filter(|a| *a != axis).map(|a| extent(fan.min, fan.max, a)).product();
        let free = fan.curve.last().map_or(0.0, |p| p.volume_flow_m3_per_s);
        fastest = fastest.max(1.5 * free / area);
    }
    if let Some((side, _, fan)) = external {
        let (axis, _) = side_axis(side);
        let area: f64 = (0..3).filter(|a| *a != axis).map(|a| l[a]).product();
        fastest = fastest.max(1.5 * fan.curve.last().map_or(0.0, |p| p.volume_flow_m3_per_s) / area);
    }
    for region in &case.rotating_regions {
        require(inside(region.min, region.max), format!("rotating region {} must be a nonempty block of grid cells", region.name))?;
        let reach = region.radii.map_or_else(|| (0..3).map(|a| extent(region.min, region.max, a)).fold(0.0, f64::max), |r| r[1]);
        fastest = fastest.max(region.rpm.abs() * std::f64::consts::TAU / 60.0 * reach);
    }
    // Air that heat lifts: the speed a rise of `BUOYANT_RISE_K` gives it over the domain's
    // longest side, √(g β ΔT L), which no inlet or fan tells of.
    if let Some(b) = case.thermal.as_ref().and_then(|t| t.buoyancy.as_ref()) {
        let g = b.gravity_m_per_s2.iter().map(|v| v * v).sum::<f64>().sqrt();
        let reach = l.iter().fold(0.0f64, |m, v| m.max(*v));
        let lifted = (g * b.expansion_per_k.abs() * BUOYANT_RISE_K * reach).sqrt();
        if lifted.is_finite() {
            fastest = fastest.max(lifted);
        }
    }
    let reference = match settings.reference_speed_m_per_s {
        Some(v) => {
            require(v.is_finite() && v > 0.0, "gpu.reference_speed_m_per_s must be positive")?;
            v
        }
        None => (1.5 * fastest).max(0.1),
    };
    let scales = Scales { dx, dt: settings.lattice_speed * dx / reference };
    let duration = match settings.duration_s {
        Some(t) => t,
        None => config.dt * case.output.steps as f64,
    };
    require(duration.is_finite() && duration > 0.0, "the time to simulate must be positive")?;
    let total = (duration / scales.dt).ceil();
    require(total <= 5e7, "the run would take more than 50 million lattice steps: lower gpu.refine or the time to simulate")?;
    let total = total as usize;
    let tau = 0.5 + 3.0 * config.kinematic_viscosity * scales.dt / (dx * dx);

    // Each lattice cell.
    let mut info = vec![lb::cell(lb::FLUID, 0, 0, 0, 0); cells];
    for (slot, solid) in info.iter_mut().zip(&solid) {
        if *solid {
            *slot = lb::cell(lb::SOLID, 0, 0, 0, 0);
        }
    }
    // The bodies' cells behind faces that let air through: of each body with such a face, the
    // cells with air beside them whose face to it is nearest one of the condition's triangles.
    let mut face_cells = vec![false; if through_faces { cells } else { 0 }];
    if through_faces {
        let mut taken: std::collections::BTreeSet<String> = SIDES.iter().map(|s| s.to_string()).chain(case.bodies.iter().map(|b| b.name.clone())).collect();
        let tables = super::obstacles::condition_tables(&case.bodies, &case.face_conditions, &mut taken)?;
        for (body, table) in case.bodies.iter().zip(&tables) {
            let Some(table) = table else { continue };
            let inside = body.voxelize(&fine)?;
            let mut points = Vec::new();
            let mut behind = Vec::new();
            for k in 0..n[2] {
                for j in 0..n[1] {
                    for i in 0..n[0] {
                        let at = index(i, j, k);
                        if !inside.get(at).copied().unwrap_or(false) {
                            continue;
                        }
                        let here = [i, j, k];
                        for (axis, up) in [(0, false), (0, true), (1, false), (1, true), (2, false), (2, true)] {
                            if (up && here[axis] + 1 >= n[axis]) || (!up && here[axis] == 0) {
                                continue;
                            }
                            let mut beside = here;
                            beside[axis] = if up { here[axis] + 1 } else { here[axis] - 1 };
                            if solid.get(index(beside[0], beside[1], beside[2])).copied().unwrap_or(true) {
                                continue;
                            }
                            let mut point = [0, 1, 2].map(|a| (here[a] as f64 + 0.5) * spacing[a]);
                            point[axis] += if up { 0.5 * spacing[axis] } else { -0.5 * spacing[axis] };
                            points.push(point);
                            // With the direction the face looks, as the kernel counts them.
                            behind.push((at, (2 * axis + usize::from(!up) + 1) as u32));
                        }
                    }
                }
            }
            for ((at, looks), triangle) in behind.into_iter().zip(body.nearest_triangles(&points)?) {
                let kind = table.get(triangle).copied().flatten().and_then(|ci| face_kind.get(ci).copied().flatten());
                // A cell behind two such faces keeps the first.
                if let (Some(kind), Some(slot), Some(flag)) = (kind, info.get_mut(at), face_cells.get_mut(at).filter(|f| !**f)) {
                    *slot = kind | (looks << 3);
                    *flag = true;
                }
            }
        }
        require(face_cells.iter().any(|f| *f), "no lattice cell lies behind the body faces that let air through: raise gpu.refine")?;
    }
    // A cut cell's filled share rides in its word; the kernel turns back that share of what
    // would stream through it.
    for (slot, share) in info.iter_mut().zip(&cover) {
        if *slot & 7 == lb::FLUID {
            *slot |= u32::from(*share) << lb::COVER_SHIFT;
        }
    }
    let mut blocks = |min: [usize; 3], max: [usize; 3], mark: &dyn Fn(u32) -> Option<u32>| -> usize {
        let mut marked = 0;
        for k in edge(2, min[2])..edge(2, max[2]) {
            for j in edge(1, min[1])..edge(1, max[1]) {
                for i in edge(0, min[0])..edge(0, max[0]) {
                    if let Some(slot) = info.get_mut(index(i, j, k)) {
                        if let Some(next) = mark(*slot) {
                            *slot = next;
                            marked += 1;
                        }
                    }
                }
            }
        }
        marked
    };
    require(case.internal_fans.len() <= lb::MAX_FANS.min(super::internal_fan::MAX_INTERNAL_FANS), "at most 16 internal fans are supported")?;
    let mut fans = Vec::new();
    let mut probes = Vec::new();
    for (fi, fan) in case.internal_fans.iter().enumerate() {
        require(
            (2..=64).contains(&fan.curve.len()) && fan.relaxation.is_finite() && fan.relaxation > 0.0 && fan.relaxation <= 1.0,
            format!("internal fan {} needs 2..64 curve points and a relaxation in (0, 1]", fan.name),
        )?;
        require(
            fan.rpm.is_none_or(|rpm| rpm.is_finite() && rpm != 0.0 && rpm.abs() <= super::internal_fan::MAX_FAN_RPM),
            format!("internal fan {} speed must be a non-zero rpm", fan.name),
        )?;
        let expected: usize = (0..3).map(|a| edge(a, fan.max[a]) - edge(a, fan.min[a])).product();
        let marked = blocks(fan.min, fan.max, &|cell| (cell & 7 == lb::FLUID).then(|| cell | ((fi as u32 + 1) << 3)));
        // The lattice sees the bodies more finely than the grid: a body beside the fan may fill
        // some lattice cells of the grid cells the fan has. The fan keeps its air.
        require(2 * marked >= expected, format!("internal fan {} covers solid cells; its cells must be fluid", fan.name))?;
        let axis = fan.direction.axis();
        let unit = fan.direction.unit();
        let length = extent(fan.min, fan.max, axis);
        let area: f64 = (0..3).filter(|a| *a != axis).map(|a| extent(fan.min, fan.max, a)).product();
        let half = (0..3).filter(|a| *a != axis).map(|a| 0.5 * extent(fan.min, fan.max, a)).fold(f64::INFINITY, f64::min);
        let mid = 0.5 * (fan.curve.first().map_or(0.0, |p| p.volume_flow_m3_per_s) + fan.curve.last().map_or(0.0, |p| p.volume_flow_m3_per_s));
        fans.push(FanControl {
            name: fan.name.clone(),
            unit: [unit.x, unit.y, unit.z],
            centre: [0, 1, 2].map(|a| 0.5 * (edge(a, fan.min[a]) + edge(a, fan.max[a])) as f64),
            length,
            area,
            floor_cells: 0.25 * half / dx,
            omega: fan.rpm.map(|rpm| rpm * std::f64::consts::TAU / 60.0),
            pressure_rise: curve_pressure(&fan.curve, mid).0,
            flow: 0.0,
            within: false,
            history: Vec::new(),
        });
        probes.push(ProbeGpu {
            lo: [edge(0, fan.min[0]) as u32, edge(1, fan.min[1]) as u32, edge(2, fan.min[2]) as u32, 0],
            hi: [edge(0, fan.max[0]) as u32, edge(1, fan.max[1]) as u32, edge(2, fan.max[2]) as u32, 0],
            dir: [unit.x as f32, unit.y as f32, unit.z as f32, 0.0],
        });
    }
    require(all_parts.porous_blocks.len() <= lb::MAX_POROUS, "at most 31 porous blocks are supported on the graphics card")?;
    let region_of = |name: &str| case.rotating_regions.iter().position(|r| r.name == name).map_or(0, |ri| ri as u32 + 1);
    let mut porous = Vec::new();
    for (pi, block) in all_parts.porous_blocks.iter().enumerate() {
        require(inside(block.min, block.max), format!("porous block {} must be a nonempty block of grid cells", block.name))?;
        require(
            block.viscous_resistance_per_m2.is_finite()
                && block.viscous_resistance_per_m2 >= 0.0
                && block.inertial_resistance_per_m.is_finite()
                && block.inertial_resistance_per_m >= 0.0,
            format!("porous block {} resistances must be finite and non-negative", block.name),
        )?;
        if block.power_w.is_some() && case.thermal.is_none() {
            return Err(SolverError::InvalidInput(format!("porous block {} gives heat (`power_w`), which needs `thermal`", block.name)));
        }
        // A block that turns is marked where it stands at the start, for its region.
        let rest = turning_porous.iter().find(|(name, _)| *name == block.name).map_or(0, |(_, region)| lb::REST_POROUS | (region_of(region) << lb::REST_SHIFT));
        blocks(block.min, block.max, &|cell| (cell & 7 == lb::FLUID).then(|| (cell & !(3 << lb::REST_SHIFT)) | ((pi as u32 + 1) << 8) | rest));
        porous.push([
            (config.kinematic_viscosity * block.viscous_resistance_per_m2 * scales.dt) as f32,
            (0.5 * block.inertial_resistance_per_m * dx) as f32,
        ]);
    }
    require(case.rotating_regions.len() <= lb::MAX_REGIONS, "at most 3 rotating regions are supported on the graphics card")?;
    let mut regions = Vec::new();
    for (ri, region) in case.rotating_regions.iter().enumerate() {
        let axis = region.axis;
        let norm = axis.norm();
        require(norm.is_finite() && norm > 0.0 && region.rpm.is_finite(), format!("rotating region {} needs an axis and a speed", region.name))?;
        // The solids' surfaces move with the region; where its parts turn through the lattice,
        // the solids stand and the region's air cells are those the parts may pass.
        let moving = !region.motion.is_frame();
        let marked = if moving { lb::FLUID } else { lb::SOLID };
        blocks(region.min, region.max, &|cell| (cell & 7 == marked).then(|| cell | ((ri as u32 + 1) << 16)));
        let radii = region.radii.unwrap_or([0.0, 0.0]);
        regions.push(RegionGpu {
            point: [(region.axis_point.x / spacing[0]) as f32, (region.axis_point.y / spacing[1]) as f32, (region.axis_point.z / spacing[2]) as f32, 0.0],
            axis: [
                (axis.x / norm) as f32,
                (axis.y / norm) as f32,
                (axis.z / norm) as f32,
                (region.rpm * std::f64::consts::TAU / 60.0 * scales.dt) as f32,
            ],
            radii: [(radii[0] / dx) as f32, (radii[1] / dx) as f32, if region.radii.is_some() { 1.0 } else { 0.0 }, if moving { 1.0 } else { 0.0 }],
        });
    }
    // The turning bodies, marked where they stand at the start.
    for (region, bodies) in &turning_bodies {
        let rest = lb::REST_BODY | (region_of(region) << lb::REST_SHIFT);
        for body in bodies {
            for (slot, _) in info.iter_mut().zip(body.voxelize(&fine)?).filter(|(_, inside)| *inside) {
                *slot = (*slot & !(3 << lb::REST_SHIFT)) | rest;
            }
        }
    }
    // The open and inlet sides' edge cells.
    let mut inlet_cells = [0usize; 6];
    for side in 0..6 {
        let kind = match (side_inlet[side], side_open[side]) {
            (Some(inlet), _) => lb::cell(lb::VELOCITY, 0, 0, inlet, 0),
            (None, true) => lb::cell(lb::PRESSURE, 0, 0, 0, 0),
            (None, false) => continue,
        };
        sides[side] = 2;
        let (axis, high) = side_axis(side);
        let layer = if high { n[axis] - 1 } else { 0 };
        let (a, b) = ((axis + 1) % 3, (axis + 2) % 3);
        for u in 0..n[a] {
            for v in 0..n[b] {
                let mut at = [0usize; 3];
                at[axis] = layer;
                at[a] = u;
                at[b] = v;
                if let Some(slot) = info.get_mut(index(at[0], at[1], at[2])).filter(|slot| **slot & 7 == lb::FLUID) {
                    *slot = kind;
                    inlet_cells[side] += 1;
                }
            }
        }
    }
    // The external fan: its inlet layer's mean density tells the pressure it works against.
    let mut fan_state = None;
    if let Some((side, inlet, fan)) = external {
        fan.validate()?;
        require(inlet_cells[side] > 0, "the fan's side is all solid")?;
        let (axis, high) = side_axis(side);
        let mut lo = [0u32; 4];
        let mut hi = [n[0] as u32, n[1] as u32, n[2] as u32, 1];
        // The layer beside the inlet's own cells, which hold the density the flow gives them.
        let layer = if high { n[axis].saturating_sub(2) } else { 1.min(n[axis] - 1) } as u32;
        lo[axis] = layer;
        hi[axis] = layer + 1;
        probes.push(ProbeGpu { lo, hi, dir: [0.0; 4] });
        let mid = 0.5 * (fan.curve.first().map_or(0.0, |p| p.volume_flow_m3_per_s) + fan.curve.last().map_or(0.0, |p| p.volume_flow_m3_per_s));
        let flow = fan.initial_volume_flow_m3_per_s.unwrap_or(mid);
        let area = inlet_cells[side] as f64 * (0..3).filter(|a| *a != axis).map(|a| spacing[a]).product::<f64>();
        let mut inward = [0.0; 3];
        inward[axis] = if high { -1.0 } else { 1.0 };
        fan_state = Some((inlet, fan, area, inward, flow, 0.0f64, Vec::<(usize, f64, f64, f64)>::new()));
        inlets[inlet] = inward.map(|c| c * flow / area);
    }
    let to_lattice = |v: [f64; 3]| [(v[0] / scales.speed()) as f32, (v[1] / scales.speed()) as f32, (v[2] / scales.speed()) as f32, 0.0];
    let mut inlet_values = [[0.0f32; 4]; lb::INLETS];
    for (slot, v) in inlet_values.iter_mut().zip(&inlets) {
        *slot = to_lattice(*v);
    }
    inlet_values[lb::INLETS - 1] = to_lattice([case.initial_velocity.x, case.initial_velocity.y, case.initial_velocity.z]);
    let kinematic = (scales.dt / dx) * (scales.dt / dx);
    let pressure_density = 1.0 + 3.0 * pressure.unwrap_or(0.0) * kinematic;
    let setup = Setup {
        size: n,
        info,
        tau: tau as f32,
        smagorinsky: settings.smagorinsky as f32,
        pressure_density: pressure_density as f32,
        gravity: [
            (case.acceleration.x * scales.dt * scales.dt / dx) as f32,
            (case.acceleration.y * scales.dt * scales.dt / dx) as f32,
            (case.acceleration.z * scales.dt * scales.dt / dx) as f32,
        ],
        sides,
        fans: fans.iter().map(|f| f.gpu(&scales, config.density)).collect(),
        porous,
        regions,
        inlets: inlet_values,
        probes,
        grid: case.thermal.as_ref().and_then(|t| t.buoyancy.as_ref()).map(|_| d),
        grid_planes: if uneven { grid_of.iter().flatten().map(|c| *c as u32).collect() } else { Vec::new() },
    };
    let mut lattice = Split::new(gpu::open_all(settings.device.as_deref(), &settings.devices)?, &setup)?;
    drop(setup);
    // The card's name is in `gpu_lattice.json`; the backend is a fixed word a reader can check.
    m.backend = "native_rust_wgpu_gpu".into();

    // The grid the fields are written on: the case's cells, each split `output_refine` times
    // along each axis, that are at least half fluid.
    let o = settings.output_refine;
    let e = [d[0] * o, d[1] * o, d[2] * o];
    // The written cells' node planes: each of the grid's cells split evenly.
    let written_nodes: [Vec<f64>; 3] = [0, 1, 2].map(|a| {
        (0..=e[a])
            .map(|i| match (nodes[a].get(i / o), nodes[a].get(i / o + 1)) {
                (Some(low), Some(high)) if uneven => low + (high - low) * (i % o) as f64 / o as f64,
                _ => l[a] * i as f64 / e[a] as f64,
            })
            .collect()
    });
    let written_centre = |a: usize, i: usize| match (written_nodes[a].get(i), written_nodes[a].get(i + 1)) {
        (Some(low), Some(high)) => 0.5 * (low + high),
        _ => 0.0,
    };
    // The written cell along each axis that a lattice cell's centre lies in.
    let written_of: [Vec<usize>; 3] = [0, 1, 2].map(|a| {
        (0..n[a])
            .map(|at| match grid_of[a].get(at).filter(|_| uneven) {
                Some(c) => {
                    let (first, count) = (edge(a, *c), (edge(a, c + 1) - edge(a, *c)).max(1));
                    c * o + ((2 * (at - first) + 1) * o / (2 * count)).min(o - 1)
                }
                None => ((2 * at + 1) * e[a] / (2 * n[a])).min(e[a] - 1),
            })
            .collect()
    });
    let written = |i: usize, j: usize, k: usize| match (written_of[0].get(i), written_of[1].get(j), written_of[2].get(k)) {
        (Some(x), Some(y), Some(z)) => (z * e[1] + y) * e[0] + x,
        _ => usize::MAX,
    };
    let mut lattice_cells = vec![0u32; e[0] * e[1] * e[2]];
    let mut fluid_fraction = vec![0u32; e[0] * e[1] * e[2]];
    for k in 0..n[2] {
        for j in 0..n[1] {
            for i in 0..n[0] {
                let to = written(i, j, k);
                if let Some(slot) = lattice_cells.get_mut(to) {
                    *slot += 1;
                }
                if !solid.get(index(i, j, k)).copied().unwrap_or(true) {
                    if let Some(slot) = fluid_fraction.get_mut(to) {
                        *slot += 1;
                    }
                }
            }
        }
    }
    // Kept: at least half of its lattice cells are fluid (and it has some).
    let half_fluid = |i: usize| match (fluid_fraction.get(i), lattice_cells.get(i)) {
        (Some(fluid), Some(all)) => *fluid > 0 && *fluid * 2 >= *all,
        _ => false,
    };
    let kept: Vec<usize> = (0..fluid_fraction.len()).filter(|i| half_fluid(*i)).collect();
    require(!kept.is_empty(), "the solids leave no fluid cell")?;
    let full = if uneven {
        VtuMesh::rectilinear_cells(&written_nodes[0], &written_nodes[1], &written_nodes[2])?
    } else {
        VtuMesh::box_cells(e, case.mesh.lengths, 0.0)?
    };
    let export = VtuMesh { points: full.points, cells: kept.iter().filter_map(|i| full.cells.get(*i).cloned()).collect() };
    let frame = |lattice: &Split| -> Result<Vec<DataArray>> {
        let moments = lattice.moments()?;
        let mut sums = vec![[0.0f64; 4]; e[0] * e[1] * e[2]];
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    let at = index(i, j, k);
                    if solid.get(at).copied().unwrap_or(true) {
                        continue;
                    }
                    if let (Some(v), Some(sum)) = (moments.get(at), sums.get_mut(written(i, j, k))) {
                        for c in 0..4 {
                            sum[c] += f64::from(v[c]);
                        }
                    }
                }
            }
        }
        let mean = |i: usize| -> [f64; 4] {
            let count = f64::from(fluid_fraction.get(i).copied().unwrap_or(0)).max(1.0);
            sums.get(i).map_or([1.0, 0.0, 0.0, 0.0], |s| s.map(|v| v / count))
        };
        let speed = scales.speed();
        let velocity_at = |i: usize| {
            let v = mean(i);
            Vec3::new(v[1] * speed, v[2] * speed, v[3] * speed)
        };
        require(
            kept.iter().all(|i| mean(*i).iter().all(|v| v.is_finite())),
            "the flow diverged on the lattice: lower gpu.lattice_speed or raise gpu.refine",
        )
        .map_err(|e| SolverError::NumericalFailure(e.to_string()))?;
        let velocity: Vec<Vec3> = kept.iter().map(|i| velocity_at(*i)).collect();
        let pressure: Vec<f64> = kept.iter().map(|i| (mean(*i)[0] - 1.0) / 3.0 * speed * speed).collect();
        // Vorticity and Q from differences between neighbouring kept cells (one-sided at solids).
        let is_kept = half_fluid;
        let mut vorticity = Vec::with_capacity(kept.len());
        let mut q = Vec::with_capacity(kept.len());
        for &i in &kept {
            let at = [i % e[0], (i / e[0]) % e[1], i / (e[0] * e[1])];
            let here = velocity_at(i);
            let mut g = [[0.0f64; 3]; 3];
            for (axis, stride) in [1, e[0], e[0] * e[1]].into_iter().enumerate() {
                let low = (at[axis] > 0).then(|| i - stride).filter(|c| is_kept(*c));
                let high = (at[axis] + 1 < e[axis]).then(|| i + stride).filter(|c| is_kept(*c));
                let (a, b, span) = match (low, high) {
                    (Some(a), Some(b)) => (velocity_at(a), velocity_at(b), written_centre(axis, at[axis] + 1) - written_centre(axis, at[axis] - 1)),
                    (Some(a), None) => (velocity_at(a), here, written_centre(axis, at[axis]) - written_centre(axis, at[axis] - 1)),
                    (None, Some(b)) => (here, velocity_at(b), written_centre(axis, at[axis] + 1) - written_centre(axis, at[axis])),
                    (None, None) => continue,
                };
                let dv = (b - a) * (1.0 / span);
                // g[c][axis] = d u_c / d x_axis
                g[0][axis] = dv.x;
                g[1][axis] = dv.y;
                g[2][axis] = dv.z;
            }
            vorticity.push(Vec3::new(g[2][1] - g[1][2], g[0][2] - g[2][0], g[1][0] - g[0][1]));
            let mut second = 0.0;
            for (a, row) in g.iter().enumerate() {
                for (b, value) in row.iter().enumerate() {
                    second += value * g[b][a];
                }
            }
            q.push(-0.5 * second);
        }
        Ok(vec![
            DataArray::vector("velocity_m_per_s", velocity),
            DataArray::scalar("kinematic_pressure_m2_per_s2", pressure),
            DataArray::vector("vorticity_per_s", vorticity),
            DataArray::scalar("Q_per_s2", q),
        ])
    };

    // The run: frames at the case's output steps, as times.
    let frame_every = (case.output.output_interval.max(1) as f64 * duration / case.output.steps.max(1) as f64 / scales.dt).round().max(1.0) as usize;
    let mut progress = Progress::new(out, total);
    let mut frames = Vec::new();
    // `temperature`: of every cell of the case's grid (K), written with a flow that heat drives.
    let write = |lattice: &Split, step: usize, temperature: Option<&[f64]>, m: &mut RunManifest, frames: &mut Vec<(f64, String)>| -> Result<()> {
        if case.results_only {
            return Ok(());
        }
        let file = format!("flow_{step:06}.vtu");
        let mut data = frame(lattice)?;
        if let Some(of_grid) = temperature {
            let at = |i: usize| {
                let (x, y, z) = ((i % e[0]) / o, ((i / e[0]) % e[1]) / o, (i / (e[0] * e[1])) / o);
                of_grid.get((z * d[1] + y) * d[0] + x).copied().unwrap_or(f64::NAN)
            };
            data.push(DataArray::scalar("temperature_k", kept.iter().map(|i| at(*i)).collect()));
        }
        write_field(out, m, &file, &export, vec![], data)?;
        frames.push((step as f64 * scales.dt, file));
        Ok(())
    };
    // Heat, as on the processor, on the case's grid, in the solids and the air, with the air
    // carried by the lattice's flow through each grid face. One way: after the flow, the
    // steady energy equation, with the flow averaged over the second half of the run. With
    // `thermal.buoyancy`, two ways: every few lattice steps the energy equation takes a step
    // with the flow of that moment, and each grid cell's air is lifted by its temperature
    // (Boussinesq) until the next. Set up before the run, so a heat input that cannot be used
    // is refused before the card works.
    let mut energy = match &case.thermal {
        Some(heat) => Some((super::conjugate::EnergyState::new(case, heat)?, heat)),
        None => None,
    };
    let buoyancy = case.thermal.as_ref().and_then(|t| t.buoyancy.as_ref());
    if let Some(b) = buoyancy {
        require(
            b.gravity_m_per_s2.iter().all(|g| g.is_finite()) && b.expansion_per_k.is_finite() && b.reference_temperature_k.is_finite(),
            "buoyancy needs finite gravity, expansion and reference temperature",
        )?;
    }
    // Lattice steps between two steps of the energy equation: the case's own time step, at
    // least the fans' interval, and at most `HEAT_STEPS` of them over the run.
    let heat_every = ((config.dt / scales.dt).round() as usize).max(CONTROL_STEPS).max(total / HEAT_STEPS);
    let mut heat_step = 0;
    let mut next_heat = heat_every;
    let mut heat_steps = 0u32;
    let mut last_flux: Option<Vec<f64>> = None;
    let fluid = |i: usize, j: usize, k: usize| !solid.get(index(i, j, k)).copied().unwrap_or(true);
    // The volume flow (m³/s) through each face of the energy equation's mesh, from a velocity
    // (m/s, by lattice cell and axis): through a grid face go the lattice faces on it, each
    // with the mean of the two lattice cells it lies between (none where either is solid), or
    // at a side of the domain with its edge cell's own (none at a wall).
    let through = |speed_at: &dyn Fn(usize, usize) -> f64, centre: Vec3, area: Vec3| -> f64 {
        {
            let (centre, area) = ([centre.x, centre.y, centre.z], [area.x, area.y, area.z]);
            let axis = (0..3).fold(0, |best, a| if area[a].abs() > area[best].abs() { a } else { best });
            let (b, c) = ((axis + 1) % 3, (axis + 2) % 3);
            let plane = ((centre[axis] / spacing[axis]).round().max(0.0) as usize).min(n[axis]);
            let span = |t: usize| {
                let cell = cell_at(t, centre[t]);
                edge(t, cell)..edge(t, cell + 1)
            };
            let mut sum = 0.0;
            for u in span(b) {
                for v in span(c) {
                    let one = |layer: usize| {
                        let mut ijk = [0; 3];
                        ijk[axis] = layer;
                        ijk[b] = u;
                        ijk[c] = v;
                        let [i, j, k] = ijk;
                        fluid(i, j, k).then(|| speed_at(index(i, j, k), axis))
                    };
                    sum += if plane == 0 || plane == n[axis] {
                        let side = 2 * axis + usize::from(plane != 0);
                        let layer = if plane == 0 { 0 } else { n[axis] - 1 };
                        if sides[side] == 2 {
                            one(layer).unwrap_or(0.0)
                        } else {
                            0.0
                        }
                    } else {
                        // A body's cell behind a face that lets air through carries air too.
                        let faced = |layer: usize| {
                            let mut ijk = [0; 3];
                            ijk[axis] = layer;
                            ijk[b] = u;
                            ijk[c] = v;
                            let at = index(ijk[0], ijk[1], ijk[2]);
                            face_cells.get(at).copied().unwrap_or(false).then(|| speed_at(at, axis))
                        };
                        match (one(plane - 1).or_else(|| faced(plane - 1)), one(plane).or_else(|| faced(plane))) {
                            (Some(low), Some(high)) => 0.5 * (low + high),
                            _ => 0.0,
                        }
                    };
                }
            }
            sum * spacing[b] * spacing[c] * area[axis].signum()
        }
    };
    let face_flows = |state: &super::conjugate::EnergyState, speed_at: &dyn Fn(usize, usize) -> f64| -> Vec<f64> {
        state.fluid_flux_from(|centre, area| through(speed_at, centre, area))
    };
    // Goals, as on the processor: followed on the case's grid of fluid cells, each cell with
    // the mean of its lattice cells, each face with the lattice's flow through it. A goal's
    // step counts the case's own time steps.
    // Dust, as on the processor, is followed through that grid's flow after the run.
    if let Some(dust) = &case.dust {
        dust.validate()?;
    }
    let goal_mesh = if case.goals.is_empty() && case.dust.is_none() { None } else { Some(case.build_mesh()?.0) };
    let mut monitor = match &goal_mesh {
        Some(mesh) => super::goals::GoalMonitor::new(case, mesh)?,
        None => None,
    };
    let fixed_pressure = goal_mesh.as_ref().map(|mesh| super::goals::fixed_pressure_lookup(case, mesh)).unwrap_or_default();
    let case_steps = |step: usize| (step as f64 * scales.dt / config.dt).round() as usize;
    let goal_every = ((case.goal_control.unwrap_or_default().window_steps as f64 * config.dt / scales.dt).round() as usize).max(1);
    let mut next_goal = goal_every;
    let goal_look_every = (goal_every / GOAL_LOOKS).max(1);
    let mut next_goal_look = goal_look_every;
    let mut goal_flow = GoalFlow::default();
    // The velocity (m/s) and kinematic pressure (m²/s²) of every cell of the goals' mesh.
    let grid_fields = |mesh: &crate::fvm::PolyMesh, moments: &[[f32; 4]]| -> (Vec<Vec3>, Vec<f64>) {
        let mut sums = vec![[0.0f64; 5]; d[0] * d[1] * d[2]];
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    let at = index(i, j, k);
                    if solid.get(at).copied().unwrap_or(true) {
                        continue;
                    }
                    let cell = match (grid_of[0].get(i), grid_of[1].get(j), grid_of[2].get(k)) {
                        (Some(x), Some(y), Some(z)) => (z * d[1] + y) * d[0] + x,
                        _ => continue,
                    };
                    if let (Some(v), Some(sum)) = (moments.get(at), sums.get_mut(cell)) {
                        for c in 0..4 {
                            sum[c] += f64::from(v[c]);
                        }
                        sum[4] += 1.0;
                    }
                }
            }
        }
        let speed = scales.speed();
        mesh.cells()
            .iter()
            .map(|cell| {
                let c = [cell.center.x, cell.center.y, cell.center.z];
                let at: [usize; 3] = [0, 1, 2].map(|a| cell_at(a, c[a]));
                match sums.get((at[2] * d[1] + at[1]) * d[0] + at[0]).filter(|s| s[4] > 0.0) {
                    Some(s) => (Vec3::new(s[1], s[2], s[3]) * (speed / s[4]), (s[0] / s[4] - 1.0) / 3.0 * speed * speed),
                    None => (Vec3::ZERO, 0.0),
                }
            })
            .unzip()
    };
    // Frames for playback, at the lattice steps nearest the case's steps they are asked at.
    let mut motion = match &case.motion_frames {
        Some(spec) => Some(super::motion::MotionSeries::new(spec)?),
        None => None,
    };
    let motion_at = |k: usize| -> Option<(usize, usize)> {
        let spec = case.motion_frames.as_ref()?;
        let at = spec.from_step.checked_add(k.checked_mul(spec.every_steps)?)?;
        let step = if at >= case.output.steps { total } else { ((at as f64 * config.dt / scales.dt).round() as usize).clamp(1, total) };
        (k < super::motion::MAX_MOTION_FRAMES && at <= case.output.steps).then_some((at, step))
    };
    let mut next_motion = 0;
    if !case.skip_initial_frame {
        let start = energy.as_ref().filter(|_| buoyancy.is_some()).map(|(state, heat)| state.cell_temperature(heat.inflow_temperature_k));
        write(&lattice, 0, start.as_deref(), m, &mut frames)?;
    }
    // The lattice velocity summed over the samples, and how many.
    let mut mean_flow: Vec<[f32; 3]> = Vec::new();
    let mut samples = 0u32;
    let sample_from = total / 2;
    let sample_every = ((total - sample_from) / FLOW_SAMPLES).max(CONTROL_STEPS);
    let mut next_sample = sample_from.max(1);
    let mut sample = |lattice: &Split| -> Result<()> {
        let moments = lattice.moments()?;
        if mean_flow.is_empty() {
            mean_flow = vec![[0.0; 3]; moments.len()];
        }
        for (sum, v) in mean_flow.iter_mut().zip(&moments) {
            sum[0] += v[1];
            sum[1] += v[2];
            sum[2] += v[3];
        }
        samples += 1;
        Ok(())
    };
    let started = std::time::Instant::now();
    let mut step = 0;
    let mut next_frame = frame_every;
    // The goals' latest values, for the progress file while the run goes on.
    let mut latest_goals = serde_json::Value::Null;
    let mut sampled = false;
    while step < total {
        let mut batch = CONTROL_STEPS.min(total - step).min(next_frame.saturating_sub(step).max(1));
        if buoyancy.is_some() {
            batch = batch.min(next_heat.saturating_sub(step).max(1));
        }
        if monitor.is_some() {
            batch = batch.min(next_goal.min(next_goal_look).saturating_sub(step).max(1));
        }
        if let Some((_, due)) = motion.as_ref().and_then(|_| motion_at(next_motion)) {
            batch = batch.min(due.saturating_sub(step).max(1));
        }
        lattice.advance(batch)?;
        step += batch;
        let sums = lattice.probe()?;
        require(
            sums.iter().all(|s| s.iter().all(|v| v.is_finite())),
            "the flow diverged on the lattice: lower gpu.lattice_speed or raise gpu.refine",
        )
        .map_err(|e| SolverError::NumericalFailure(e.to_string()))?;
        for ((fan, control), sum) in case.internal_fans.iter().zip(fans.iter_mut()).zip(&sums) {
            let mean = if sum[3] > 0.0 { f64::from(sum[0]) / f64::from(sum[3]) } else { 0.0 };
            control.flow = mean * scales.speed() * control.area;
            let (target, within) = curve_pressure(&fan.curve, control.flow);
            control.within = within;
            control.pressure_rise += fan.relaxation * (target - control.pressure_rise);
            if control.history.len() < 4096 && (step / CONTROL_STEPS).is_multiple_of(10) {
                control.history.push((step, control.flow, control.pressure_rise));
            }
        }
        if !fans.is_empty() {
            let values: Vec<FanGpu> = fans.iter().map(|f| f.gpu(&scales, config.density)).collect();
            lattice.set_fans(&values);
        }
        if let (Some((inlet, fan, area, inward, flow, system, history)), Some(sum)) = (fan_state.as_mut(), sums.last()) {
            let density = if sum[3] > 0.0 { f64::from(sum[0]) / f64::from(sum[3]) } else { pressure_density };
            // What the fan works against: the pressure just inside it over the openings'.
            *system = (density - pressure_density) / 3.0 * scales.speed() * scales.speed() * config.density;
            let (target, _) = fan.flow_at(system.max(0.0));
            *flow += 0.05 * fan.relaxation * (target - *flow);
            inlet_values[*inlet] = to_lattice(inward.map(|c| c * *flow / *area));
            lattice.set_inlets(&inlet_values);
            if history.len() < 4096 && (step / CONTROL_STEPS).is_multiple_of(10) {
                history.push((step, *flow, *system, fan.pressure_at(*flow)));
            }
        }
        if let (Some((state, heat)), Some(b)) = (energy.as_mut(), buoyancy) {
            if step >= next_heat || step == total {
                let moments = lattice.moments()?;
                let speed = scales.speed();
                let mut flux = face_flows(state, &|cell, axis| moments.get(cell).map_or(0.0, |v| f64::from(v[axis + 1]) * speed));
                state.conserve(&mut flux)?;
                state.step(&flux, heat.inflow_temperature_k, (step - heat_step) as f64 * scales.dt)?;
                heat_step = step;
                next_heat = step + heat_every;
                heat_steps += 1;
                // Each grid cell's lift, −β (T − T_ref) g, in lattice units.
                let to_lattice = scales.dt * scales.dt / dx;
                let lift: Vec<[f32; 4]> = state
                    .cell_temperature(heat.inflow_temperature_k)
                    .iter()
                    .map(|t| {
                        let k = -b.expansion_per_k * (t - b.reference_temperature_k) * to_lattice;
                        [(b.gravity_m_per_s2[0] * k) as f32, (b.gravity_m_per_s2[1] * k) as f32, (b.gravity_m_per_s2[2] * k) as f32, 0.0]
                    })
                    .collect();
                require(lift.iter().all(|a| a.iter().all(|v| v.is_finite())), "the temperatures diverged: lower gpu.lattice_speed or the case's time step")
                    .map_err(|e| SolverError::NumericalFailure(e.to_string()))?;
                lattice.set_acceleration(&lift)?;
                last_flux = Some(flux);
            }
        }
        if ((energy.is_some() && buoyancy.is_none()) || case.dust.is_some()) && (step >= next_sample || step == total) {
            sample(&lattice)?;
            sampled = true;
            next_sample = step + sample_every;
        }
        // The goals read the flow averaged over the looks since the last evaluation, so the
        // lattice's sound waves do not pass for change. No evaluation just short of the end:
        // the one after the run stands for it.
        let mut stopped = false;
        if let (Some(goals), Some(mesh)) = (monitor.as_mut(), goal_mesh.as_ref()) {
            let due = step >= next_goal && total - step > goal_every / 2;
            if due || step >= next_goal_look || step == total {
                next_goal_look = step + goal_look_every;
                let moments = lattice.moments()?;
                let speed = scales.speed();
                let speed_at = |cell: usize, axis: usize| moments.get(cell).map_or(0.0, |v: &[f32; 4]| f64::from(v[axis + 1]) * speed);
                let flux: Vec<f64> = match energy.as_ref() {
                    Some((state, _)) => face_flows(state, &speed_at),
                    None => mesh.faces().iter().map(|f| through(&speed_at, f.center, f.area)).collect(),
                };
                let (velocity, pressure) = grid_fields(mesh, &moments);
                goal_flow.add(&flux, &velocity, &pressure);
            }
            if due {
                next_goal = step + goal_every;
                let (mut flux, velocity, pressure) = goal_flow.take();
                if let Some((state, heat)) = energy.as_mut() {
                    state.conserve(&mut flux)?;
                    if buoyancy.is_none() && goals.thermal() {
                        state.steady(&flux, heat.inflow_temperature_k)?;
                    }
                }
                let lookup = |patch: usize| fixed_pressure.get(patch).copied().flatten();
                let at = case_steps(step);
                // Parts that turn have no settled state to stop at.
                if goals.record(at, mesh, &flux, &pressure, &velocity, &lookup, energy.as_ref().map(|(state, _)| state))? && !turns {
                    goals.stopped_at = Some(at);
                    stopped = true;
                }
                latest_goals = goals.latest();
            }
        }
        if stopped && ((energy.is_some() && buoyancy.is_none()) || case.dust.is_some()) && !sampled {
            // Stopped before the flow was sampled for the heat: the flow as it stands.
            sample(&lattice)?;
        }
        if let Some(series) = motion.as_mut() {
            while let Some((at, due)) = motion_at(next_motion).filter(|(_, due)| *due <= step) {
                // Frames that fall on one lattice step are one frame.
                if motion_at(next_motion + 1).is_none_or(|(_, next)| next > due) {
                    series.offer(at, step as f64 * scales.dt, &frame(&lattice)?)?;
                }
                next_motion += 1;
            }
        }
        progress.step(step, step as f64 * scales.dt, &latest_goals);
        // No frame just short of the end: the last step's frame stands for it.
        if (step >= next_frame && total - step > frame_every / 2) || step == total || stopped {
            let now = energy.as_ref().filter(|_| buoyancy.is_some()).map(|(state, heat)| state.cell_temperature(heat.inflow_temperature_k));
            write(&lattice, step, now.as_deref(), m, &mut frames)?;
            next_frame = step + frame_every;
        }
        if stopped {
            break;
        }
    }
    let wall = started.elapsed().as_secs_f64();
    progress.finish();
    if !case.results_only {
        io::write_pvd(out.join("flow.pvd"), &frames)?;
        m.files.push("flow.pvd".into());
    }

    let heat_flux = match energy.as_mut() {
        Some((state, heat)) => Some(match last_flux.take() {
            // Heat that drove the flow has been stepped with it: its state stands as it is.
            Some(flux) => {
                m.metrics.insert("gpu_heat_steps".into(), f64::from(heat_steps));
                flux
            }
            // The run's last step is always sampled, so there is a mean flow to go by.
            None => {
                let scale = scales.speed() / f64::from(samples.max(1));
                let mut flux = face_flows(state, &|cell, axis| mean_flow.get(cell).map_or(0.0, |v| f64::from(v[axis]) * scale));
                let (before, after) = state.conserve(&mut flux)?;
                m.metrics.insert("gpu_heat_flow_imbalance_before_m3_per_s".into(), before);
                m.metrics.insert("gpu_heat_flow_imbalance_m3_per_s".into(), after);
                m.metrics.insert("gpu_heat_flow_samples".into(), f64::from(samples));
                state.steady(&flux, heat.inflow_temperature_k)?;
                flux
            }
        }),
        None => None,
    };
    // The goals after the run, with the temperatures the reports give.
    if let (Some(goals), Some(mesh)) = (monitor.as_mut(), goal_mesh.as_ref()) {
        if goals.stopped_at.is_none() {
            let (mut flux, velocity, pressure) = goal_flow.take();
            if let Some((state, _)) = energy.as_ref() {
                state.conserve(&mut flux)?;
            }
            let lookup = |patch: usize| fixed_pressure.get(patch).copied().flatten();
            goals.record(case_steps(step), mesh, &flux, &pressure, &velocity, &lookup, energy.as_ref().map(|(state, _)| state))?;
        }
        goals.write(out, m)?;
    }
    if let (Some((state, heat)), Some(flux)) = (energy.as_mut(), heat_flux.as_ref()) {
        state.finish(case, heat, flux, out, m)?;
    }
    // Dust through the flow averaged over the second half of the run, on the case's grid.
    if let (Some(dust), Some(mesh)) = (&case.dust, goal_mesh.as_ref()) {
        let by = 1.0 / samples.max(1) as f32;
        let mean: Vec<[f32; 4]> = mean_flow.iter().map(|v| [1.0, v[0] * by, v[1] * by, v[2] * by]).collect();
        let speed = scales.speed();
        let (velocity, _) = grid_fields(mesh, &mean);
        let face_flux: Vec<f64> = match heat_flux.as_ref().filter(|_| buoyancy.is_none()) {
            Some(flux) => flux.clone(),
            None => mesh.faces().iter().map(|f| through(&|cell, axis| mean.get(cell).map_or(0.0, |v| f64::from(v[axis + 1]) * speed), f.center, f.area)).collect(),
        };
        let fields = super::dust::DustFields {
            velocity: &velocity,
            face_flux: &face_flux,
            background_temperature_k: energy.as_ref().map(|(state, heat)| state.cell_temperature(heat.inflow_temperature_k)),
            gas_conductivity_w_per_m_k: case.thermal.as_ref().map_or(0.026, |t| t.fluid.conductivity_w_per_m_k),
        };
        super::dust::run(case, dust, mesh, &fields, out, m)?;
    }

    // Reports.
    let turned: Vec<serde_json::Value> = case
        .rotating_regions
        .iter()
        .filter(|r| !r.motion.is_frame())
        .map(|r| {
            let cells: usize = (0..3).map(|a| edge(a, r.max[a]) - edge(a, r.min[a])).product();
            serde_json::json!({"name": r.name, "model": "turning_parts", "rpm": r.rpm, "parts": r.parts,
                "axis_point_m": [r.axis_point.x, r.axis_point.y, r.axis_point.z], "axis": [r.axis.x, r.axis.y, r.axis.z],
                "cells": cells, "turns": r.rpm / 60.0 * step as f64 * scales.dt})
        })
        .collect();
    if let Some(series) = &motion {
        series.write(out, m, turned.clone())?;
    }
    if !fans.is_empty() {
        let rows: Vec<_> = case
            .internal_fans
            .iter()
            .zip(&fans)
            .map(|(fan, control)| {
                let mid_radius = 0.5 * control.floor_cells * dx * 4.0;
                let swirl = control.omega.map(|w| swirl_speed(control.pressure_rise, config.density, w.abs(), mid_radius));
                m.metrics.insert(format!("internal_fan_{}_volume_flow_m3_per_s", fan.name), control.flow);
                m.metrics.insert(format!("internal_fan_{}_pressure_rise_pa", fan.name), control.pressure_rise);
                serde_json::json!({
                    "name": control.name,
                    "rpm": fan.rpm,
                    "swirl_m_per_s_at_mid_radius": swirl,
                    "direction": fan.direction,
                    "length_m": control.length,
                    "area_m2": control.area,
                    "volume_flow_m3_per_s": control.flow,
                    "mean_speed_m_per_s": control.flow / control.area,
                    "pressure_rise_pa": control.pressure_rise,
                    "curve_pressure_rise_pa": curve_pressure(&fan.curve, control.flow).0,
                    "within_curve_range": control.within,
                    "curve": fan.curve,
                    "samples": control.history.iter().map(|(step, flow, rise)| serde_json::json!({"step": step, "volume_flow_m3_per_s": flow, "pressure_rise_pa": rise})).collect::<Vec<_>>(),
                })
            })
            .collect();
        let report = serde_json::json!({
            "schema": "cfd-solvers-rs/internal-fans/1",
            "model": "actuator_block_pressure_rise_from_curve_with_euler_swirl",
            "fans": rows,
            "extrapolation": "refused_clamped_to_curve_range",
            "physical_validation": "not_established"
        });
        std::fs::write(out.join("internal_fans.json"), serde_json::to_vec_pretty(&report)?)?;
        m.files.push("internal_fans.json".into());
    }
    if let Some((_, fan, area, _, flow, system, history)) = &fan_state {
        let curve = fan.pressure_at(*flow);
        let report = serde_json::json!({
            "schema": "cfd-solvers-rs/fan-operating-point/1",
            "patch": fan.patch,
            "area_m2": area,
            "volume_flow_m3_per_s": flow,
            "system_pressure_rise_pa": system,
            "curve_pressure_rise_pa": curve,
            "relative_operating_point_mismatch": (system - curve).abs() / curve.abs().max(1e-12),
            "samples": history.iter().map(|(step, flow, system, curve)| serde_json::json!({"step": step, "volume_flow_m3_per_s": flow, "system_pressure_rise_pa": system, "curve_pressure_rise_pa": curve})).collect::<Vec<_>>(),
        });
        std::fs::write(out.join("fan_operating_point.json"), serde_json::to_vec_pretty(&report)?)?;
        m.files.push("fan_operating_point.json".into());
        m.metrics.insert("fan_volume_flow_m3_per_s".into(), *flow);
        m.metrics.insert("fan_system_pressure_rise_pa".into(), *system);
        m.metrics.insert("fan_curve_pressure_rise_pa".into(), curve);
    }
    let rate = lattice.cells() as f64 * total as f64 / wall.max(1e-9) / 1e6;
    let report = serde_json::json!({
        "schema": "cfd-solvers-rs/gpu-lattice/1",
        "device": lattice.name(),
        "devices": lattice.shares(),
        "moves_between_devices": lattice.moves,
        "lattice": n,
        "cells": lattice.cells(),
        "memory_bytes": lb::bytes_for(lattice.cells()),
        "cell_size_m": dx,
        "time_step_s": scales.dt,
        "steps": total,
        "time_s": total as f64 * scales.dt,
        "relaxation_time": tau,
        "reference_speed_m_per_s": reference,
        "output_grid": e,
        "lattice_speed": settings.lattice_speed,
        "smagorinsky": settings.smagorinsky,
        "wall_s": wall,
        "million_cell_updates_per_s": rate,
        "model": "d3q19_regularised_bgk_smagorinsky_guo_forcing_halfway_bounce_back",
        "rotating_regions": "moving_surfaces_of_standing_parts",
        "turning_parts": "partially_saturated_cells_from_the_parts_marked_at_rest_turned_back_each_step",
        "turning": turned,
        "heat": case.thermal.as_ref().map(|t| if t.buoyancy.is_some() {
            "transient_two_way_boussinesq_energy_on_the_grid_stepped_with_the_lattice_face_flows"
        } else {
            "steady_conjugate_energy_on_the_grid_with_the_lattice_mean_face_flows"
        }),
        "heat_every_lattice_steps": buoyancy.map(|_| heat_every),
        "physical_validation": "not_established"
    });
    std::fs::write(out.join("gpu_lattice.json"), serde_json::to_vec_pretty(&report)?)?;
    m.files.push("gpu_lattice.json".into());
    m.metrics.insert("gpu_lattice_cells".into(), lattice.cells() as f64);
    m.metrics.insert("gpu_lattice_steps".into(), total as f64);
    m.metrics.insert("gpu_million_cell_updates_per_s".into(), rate);
    Ok(())
}
