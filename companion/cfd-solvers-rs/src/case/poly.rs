//! Typed JSON access to the general FVM engine. Geometry is explicit and exportable.
use super::{write_field, RunManifest};
use crate::{
    core::*,
    fvm::*,
    io::{self, DataArray, VtuMesh},
    positive, require, Result, SolverError,
};
use serde::{Deserialize, Serialize};
use std::{collections::BTreeSet, path::Path, sync::Arc};

/// Node coordinates per axis for a non-uniform (rectilinear) grid (`local_mesh_v1`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MeshCoordinates {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub z: Vec<f64>,
}

/// Most nodes along one axis of an explicit coordinate list.
pub const MAX_AXIS_NODES: usize = 4097;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PolyMeshSpec {
    pub dimensions: [usize; 3],
    pub lengths: Vec3,
    pub xy_shear: f64,
    /// Optional node coordinates (from 0 to the length, strictly increasing). When given, the
    /// cell counts and lengths must agree with them, and every cell index refers to this grid.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub coordinates: Option<MeshCoordinates>,
    /// Optional sides of the domain (of `left`, `right`, `bottom`, `top`, `front`, `back`) that
    /// open to the outside. When given, air the solids close off from all of them (the air of a
    /// tube through a closed housing, say) is not part of the flow: it is filled with a solid
    /// next to it and named in the mesh report.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub open_sides: Vec<String>,
}
impl Default for PolyMeshSpec {
    fn default() -> Self {
        Self {
            dimensions: [8, 6, 2],
            lengths: Vec3::new(1.0, 1.0, 0.1),
            xy_shear: 0.0,
            coordinates: None,
            open_sides: Vec::new(),
        }
    }
}
impl PolyMeshSpec {
    pub fn build(&self) -> Result<(PolyMesh, VtuMesh)> {
        if let Some(c) = &self.coordinates {
            self.check_coordinates()?;
            let m = make_rectilinear_hexa_mesh(&c.x, &c.y, &c.z)?;
            let export = VtuMesh::rectilinear_cells(&c.x, &c.y, &c.z)?;
            return Ok((m, export));
        }
        let [nx, ny, nz] = self.dimensions;
        let l = self.lengths;
        let m = make_sheared_cartesian_hexa_mesh(nx, ny, nz, l.x, l.y, l.z, self.xy_shear)?;
        let export = VtuMesh::box_cells(self.dimensions, l, self.xy_shear)?;
        Ok((m, export))
    }

    /// Coordinates agree with the dimensions and lengths, and the grid is not sheared.
    pub fn check_coordinates(&self) -> Result<()> {
        let Some(c) = &self.coordinates else { return Ok(()) };
        require(self.xy_shear == 0.0, "mesh coordinates require zero xy_shear")?;
        for (axis, nodes) in [c.x.as_slice(), c.y.as_slice(), c.z.as_slice()].into_iter().enumerate() {
            let name = ["x", "y", "z"][axis];
            require(nodes.len() <= MAX_AXIS_NODES, format!("{name} has more than {MAX_AXIS_NODES} mesh nodes"))?;
            let cells = check_axis_nodes(nodes, name)?;
            require(cells == self.dimensions[axis], format!("{name} mesh nodes disagree with dimensions"))?;
            let length = self.lengths.component(axis);
            let last = nodes[cells];
            require(
                (last - length).abs() <= 1e-9 * length.abs().max(1e-300),
                format!("{name} mesh nodes must end at the length"),
            )?;
        }
        Ok(())
    }

    /// Node coordinates along `axis` (evenly spaced without explicit coordinates).
    pub fn nodes(&self, axis: usize) -> Vec<f64> {
        if let Some(c) = &self.coordinates {
            return match axis {
                0 => c.x.clone(),
                1 => c.y.clone(),
                _ => c.z.clone(),
            };
        }
        let n = self.dimensions.get(axis).copied().unwrap_or(1).max(1);
        let length = self.lengths.component(axis.min(2));
        (0..=n).map(|i| length * i as f64 / n as f64).collect()
    }

    /// The cell along `axis` that contains coordinate `x` (half-open cells), if any.
    pub fn cell_of(&self, axis: usize, x: f64) -> Option<usize> {
        let nodes = self.nodes(axis);
        let n = nodes.len().checked_sub(1)?;
        if !(x >= nodes[0] && x < nodes[n]) {
            return None;
        }
        Some(nodes.partition_point(|v| *v <= x).saturating_sub(1).min(n - 1))
    }

    /// Smallest cell width along any axis.
    pub fn min_width(&self) -> f64 {
        (0..3)
            .flat_map(|a| {
                let n = self.nodes(a);
                n.windows(2).map(|w| w[1] - w[0]).collect::<Vec<_>>()
            })
            .fold(f64::MAX, f64::min)
    }
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PolyOutput {
    pub steps: usize,
    pub output_interval: usize,
}
impl Default for PolyOutput {
    fn default() -> Self {
        Self {
            steps: 20,
            output_interval: 5,
        }
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ScalarPatch {
    pub patch: String,
    pub kind: ScalarBoundaryType,
    #[serde(default)]
    pub value: f64,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct VelocityPatch {
    pub patch: String,
    pub kind: VelocityBoundaryType,
    #[serde(default)]
    pub value: Vec3,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PressurePatch {
    pub patch: String,
    pub kind: PressureBoundaryType,
    #[serde(default)]
    pub value: f64,
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum FlowMethod {
    Simple,
    Piso,
    Pimple,
}
impl Default for FlowMethod {
    fn default() -> Self {
        Self::Piso
    }
}
pub(super) fn unique<'a>(patches: impl Iterator<Item = &'a str>) -> Result<()> {
    let mut seen = BTreeSet::new();
    for p in patches {
        require(seen.insert(p), format!("duplicate boundary patch {p}"))?;
    }
    Ok(())
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PolyScalarCase {
    pub mesh: PolyMeshSpec,
    pub config: ScalarTransportConfig,
    pub output: PolyOutput,
    pub initial: f64,
    pub initial_gradient: Vec3,
    pub velocity: Vec3,
    pub source: f64,
    pub boundaries: Vec<ScalarPatch>,
}
impl Default for PolyScalarCase {
    fn default() -> Self {
        Self {
            mesh: Default::default(),
            config: Default::default(),
            output: Default::default(),
            initial: 1.0,
            initial_gradient: Vec3::ZERO,
            velocity: Vec3::ZERO,
            source: 0.0,
            boundaries: vec![],
        }
    }
}
/// A grid-aligned solid, expressed as half-open integer cell-index bounds.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GridObstacle {
    pub name: String,
    pub min: [usize; 3],
    pub max: [usize; 3],
}

/// How the flow runs on the graphics card.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(default, deny_unknown_fields)]
pub struct GpuLattice {
    /// Lattice cells per grid cell along each axis, 1 to 16.
    pub refine: usize,
    /// Part of the card's name (any case); the environment's `CFD_SOLVE_GPU` overrides it.
    /// Absent: the discrete card with the most memory.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub device: Option<String>,
    /// Cards to share the run between, each named as `device` names one or by `#` and its
    /// number in `cfd-solve cards`; `["all"]` for every one. Each gets a share by its speed, and a
    /// card too slow to help gets none. `CFD_SOLVE_GPU` overrides it.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub devices: Vec<String>,
    /// The Smagorinsky constant of the eddy viscosity.
    pub smagorinsky: f64,
    /// The lattice speed the fastest air should have, in cells per step: 0.05 to 0.15. Lower is
    /// more accurate (less compressible) and takes more steps.
    pub lattice_speed: f64,
    /// The fastest air expected, m/s. Absent: estimated from the inlets, fans and rotors.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reference_speed_m_per_s: Option<f64>,
    /// The time to simulate, s. Absent: the case's `config.dt` times `output.steps`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub duration_s: Option<f64>,
    /// Cells of the written fields per grid cell along each axis: 1 writes them on the case's
    /// grid, more writes finer fields. At most `refine`.
    pub output_refine: usize,
}

impl Default for GpuLattice {
    fn default() -> Self {
        Self { refine: 1, device: None, devices: Vec::new(), smagorinsky: 0.16, lattice_speed: 0.08, reference_speed_m_per_s: None, duration_s: None, output_refine: 1 }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct CollocatedFlowCase {
    pub mesh: PolyMeshSpec,
    /// Solid blocks in half-open background-grid cell coordinates.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub obstacles: Vec<GridObstacle>,
    /// Solids from closed triangle surfaces in metres (`surface_bodies_v1`).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub bodies: Vec<super::bodies::SurfaceBody>,
    /// Boundary patches on parts of surface bodies (`body_face_conditions_v1`).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub face_conditions: Vec<super::bodies::BodyFaceCondition>,
    /// Keep the fluid part of cells the surface bodies cut (`cut_cells_v1`) instead of a
    /// staircase of whole cells.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub cut_cells: bool,
    pub config: CollocatedIncompressibleConfig,
    pub output: PolyOutput,
    pub method: FlowMethod,
    pub initial_velocity: Vec3,
    pub initial_pressure: f64,
    pub acceleration: Vec3,
    pub velocity_boundaries: Vec<VelocityPatch>,
    pub pressure_boundaries: Vec<PressurePatch>,
    pub steady_velocity_tolerance: f64,
    pub steady_continuity_tolerance: f64,
    /// Optional external fan curve on one planar exterior inlet (`fan_curve_v1`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fan: Option<super::fan::FanInlet>,
    /// Optional isotropic Darcy-Forchheimer zones on grid cells (`porous_blocks_v1`).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub porous_blocks: Vec<super::porous::PorousBlock>,
    /// Optional steady conjugate heat transfer on the settled flow (`conjugate_heat_v1`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub thermal: Option<super::conjugate::ConjugateHeat>,
    /// Monitored engineering goals (`goals_v1`).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub goals: Vec<super::goals::Goal>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub goal_control: Option<super::goals::GoalControl>,
    /// Boundary profiles transferred from another run (`transferred_bc_v1`).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub transferred: Vec<TransferredPatch>,
    /// Rotating regions, multiple reference frame model (`rotating_regions_v1`).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub rotating_regions: Vec<super::rotating::RotatingRegion>,
    /// Internal fans, actuator blocks driven by a pressure-flow curve (`internal_fans_v1`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub internal_fans: Vec<super::internal_fan::InternalFan>,
    /// Dust followed through the settled flow to where it deposits (`dust_deposition_v1`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dust: Option<super::dust::Dust>,
    /// Write the results alone (reports, goals, dust) and no field files (`*.vtu`, `*.pvd`,
    /// `thermal.vtu`): a run a fraction of the size (`results_only_v1`).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub results_only: bool,
    /// Write no field file for step 0, the starting state, only the later frames
    /// (`skip_initial_frame_v1`): a large grid's run then keeps one frame less.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub skip_initial_frame: bool,
    /// A turbulence model for large-eddy simulation (`les_v1`): an eddy viscosity from the
    /// resolved velocity each step (Smagorinsky or WALE), added to the molecular one. Absent:
    /// laminar.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub turbulence: Option<crate::fvm::TurbulenceConfig>,
    /// A compact series of frames for playback, `flow_motion.json` (`motion_frames_v1`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub motion_frames: Option<super::motion::MotionFrames>,
    /// Run the flow on a graphics card as lattice Boltzmann (`gpu_lattice_flow_v1`), in a
    /// build with the `gpu` feature.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gpu: Option<GpuLattice>,
    /// Corona emitters and collectors whose ions push the air (`ionic_wind_v1`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ion_wind: Option<super::ion_wind::IonWind>,
}

/// Values for each background-grid face of one exterior patch, taken from another run
/// (FloEFD's transferred boundary conditions). Values run over the patch's two in-plane axes
/// in increasing axis order, the first fastest: left/right (y, z), bottom/top (x, z),
/// front/back (x, y). Velocity needs a fixed-value velocity condition on the patch, pressure
/// a fixed-value pressure condition; the profile replaces their uniform value face by face.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct TransferredPatch {
    pub patch: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub velocity: Option<Vec<Vec3>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pressure: Option<Vec<f64>>,
}

/// The patch's normal axis and in-plane axes, for the six exterior patches.
fn patch_axes(name: &str) -> Option<(usize, [usize; 2])> {
    match name {
        "left" | "right" => Some((0, [1, 2])),
        "bottom" | "top" => Some((1, [0, 2])),
        "front" | "back" => Some((2, [0, 1])),
        _ => None,
    }
}

impl CollocatedFlowCase {
    /// Per-face profiles of the transferred patches on the built mesh.
    fn transferred_profiles(&self, mesh: &PolyMesh) -> Result<FaceProfiles> {
        let mut profiles = FaceProfiles::default();
        if self.transferred.is_empty() {
            return Ok(profiles);
        }
        unique(self.transferred.iter().map(|t| t.patch.as_str()))?;
        profiles.velocity = vec![None; mesh.face_count()];
        profiles.pressure = vec![None; mesh.face_count()];
        for t in &self.transferred {
            let (_, [u, v]) = patch_axes(&t.patch)
                .ok_or_else(|| SolverError::InvalidInput(format!("transferred patch {} is not an exterior patch", t.patch)))?;
            require(
                self.fan.as_ref().is_none_or(|f| f.patch != t.patch),
                format!("the fan owns patch {}; it cannot also be transferred", t.patch),
            )?;
            require(t.velocity.is_some() || t.pressure.is_some(), format!("transferred patch {} has no values", t.patch))?;
            let (nu, nv) = (self.mesh.dimensions[u], self.mesh.dimensions[v]);
            let expected = nu * nv;
            if let Some(values) = &t.velocity {
                require(values.len() == expected, format!("transferred velocity on {} needs {expected} values", t.patch))?;
                require(values.iter().all(|v| v.is_finite()), "nonfinite transferred velocity")?;
                require(
                    self.velocity_boundaries
                        .iter()
                        .any(|b| b.patch == t.patch && b.kind == VelocityBoundaryType::FixedValue),
                    format!("transferred velocity on {} needs a fixed-value velocity condition there", t.patch),
                )?;
            }
            if let Some(values) = &t.pressure {
                require(values.len() == expected, format!("transferred pressure on {} needs {expected} values", t.patch))?;
                require(values.iter().all(|v| v.is_finite()), "nonfinite transferred pressure")?;
                require(
                    self.pressure_boundaries
                        .iter()
                        .any(|b| b.patch == t.patch && b.kind == PressureBoundaryType::FixedValue),
                    format!("transferred pressure on {} needs a fixed-value pressure condition there", t.patch),
                )?;
            }
            let p = mesh.patch_index(&t.patch)?;
            for (fi, face) in mesh.faces().iter().enumerate() {
                if face.patch != Some(p) {
                    continue;
                }
                let (Some(iu), Some(iv)) = (
                    self.mesh.cell_of(u, face.center.component(u)),
                    self.mesh.cell_of(v, face.center.component(v)),
                ) else {
                    return Err(SolverError::InvalidInput("transferred face outside the grid".into()));
                };
                let index = iv * nu + iu;
                profiles.velocity[fi] = t.velocity.as_ref().and_then(|values| values.get(index).copied());
                profiles.pressure[fi] = t.pressure.as_ref().and_then(|values| values.get(index).copied());
            }
        }
        Ok(profiles)
    }
}
impl Default for CollocatedFlowCase {
    fn default() -> Self {
        Self {
            mesh: Default::default(),
            obstacles: vec![],
            bodies: vec![],
            face_conditions: vec![],
            cut_cells: false,
            config: Default::default(),
            output: Default::default(),
            method: FlowMethod::Piso,
            initial_velocity: Vec3::ZERO,
            initial_pressure: 0.0,
            acceleration: Vec3::ZERO,
            velocity_boundaries: vec![],
            pressure_boundaries: vec![],
            steady_velocity_tolerance: 1e-7,
            steady_continuity_tolerance: 1e-8,
            fan: None,
            porous_blocks: vec![],
            thermal: None,
            goals: vec![],
            goal_control: None,
            transferred: vec![],
            rotating_regions: vec![],
            internal_fans: vec![],
            ion_wind: None,
            dust: None,
            results_only: false,
            skip_initial_frame: false,
            turbulence: None,
            motion_frames: None,
            gpu: None,
        }
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SolidHeatCase {
    pub mesh: PolyMeshSpec,
    pub config: SolidHeatConfig,
    pub output: PolyOutput,
    pub initial: f64,
    pub initial_gradient: Vec3,
    pub source: f64,
    pub boundaries: Vec<ScalarPatch>,
}
impl Default for SolidHeatCase {
    fn default() -> Self {
        Self {
            mesh: Default::default(),
            config: Default::default(),
            output: Default::default(),
            initial: 300.0,
            initial_gradient: Vec3::ZERO,
            source: 0.0,
            boundaries: vec![],
        }
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ThermalTransportCase {
    pub mesh: PolyMeshSpec,
    pub config: ThermalTransportConfig,
    pub output: PolyOutput,
    pub initial: f64,
    pub initial_gradient: Vec3,
    pub velocity: Vec3,
    pub source: f64,
    pub absorption: f64,
    pub environment_temperature: f64,
    pub boundaries: Vec<ScalarPatch>,
}
impl Default for ThermalTransportCase {
    fn default() -> Self {
        Self {
            mesh: Default::default(),
            config: Default::default(),
            output: Default::default(),
            initial: 300.0,
            initial_gradient: Vec3::ZERO,
            velocity: Vec3::ZERO,
            source: 0.0,
            absorption: 0.0,
            environment_temperature: 300.0,
            boundaries: vec![],
        }
    }
}

// Every step gets a diagnostic record; only selected snapshots are written to VTU.
// A failed linear solve returns an error before a success manifest is written.
fn series(
    frame: impl FnMut(usize) -> Result<(f64, Vec<DataArray>, serde_json::Value, Option<bool>)>,
    out: &Path,
    m: &mut RunManifest,
    mesh: &VtuMesh,
    control: PolyOutput,
    stem: &str,
) -> Result<()> {
    series_until(
        frame,
        out,
        m,
        mesh,
        control,
        stem,
        &std::cell::Cell::new(false),
        true,
        true,
        &std::cell::RefCell::new(serde_json::Value::Null),
    )
}

/// Like [`series`], but a frame may request an early stop through `stop`; the stopping step
/// is then written as the final snapshot.
fn series_until(
    mut frame: impl FnMut(usize) -> Result<(f64, Vec<DataArray>, serde_json::Value, Option<bool>)>,
    out: &Path,
    m: &mut RunManifest,
    mesh: &VtuMesh,
    control: PolyOutput,
    stem: &str,
    stop: &std::cell::Cell<bool>,
    fields: bool,
    start: bool,
    goals: &std::cell::RefCell<serde_json::Value>,
) -> Result<()> {
    require(
        control.output_interval > 0,
        "output interval must be positive",
    )?;
    let mut frames = vec![];
    let mut reports = vec![];
    let mut progress = Progress::new(out, control.steps);
    for i in 0..=control.steps {
        let (time, data, report, linear) = frame(i)?;
        require(time.is_finite(), "nonfinite output time")?;
        if let Ok(goals) = goals.try_borrow() {
            progress.step(i, time, &goals);
        }
        if let Some(converged) = linear {
            m.linear_solver_converged = Some(converged);
            if !converged {
                return Err(SolverError::NumericalFailure(
                    "linear solve did not converge; see case controls".into(),
                ));
            }
        }
        reports.push(serde_json::json!({"step":i,"coordinate":time,"report":report}));
        let stopping = stop.get();
        let due = (i == 0 && start) || (i > 0 && i % control.output_interval == 0) || i == control.steps || stopping;
        if fields && due {
            let file = format!("{stem}_{i:06}.vtu");
            write_field(out, m, &file, mesh, vec![], data)?;
            frames.push((time, file));
        }
        if stopping {
            break;
        }
    }
    if fields {
        let pvd = format!("{stem}.pvd");
        io::write_pvd(out.join(&pvd), &frames)?;
        m.files.push(pvd);
    }
    let file = format!("{stem}_diagnostics.json");
    std::fs::write(out.join(&file), serde_json::to_vec_pretty(&reports)?)?;
    m.files.push(file);
    progress.finish();
    Ok(())
}

/// The running job's progress, for whoever watches the run (the app's solver monitor): the
/// step, the step count, the simulated time and the goals' latest values, in `progress.json`
/// beside the results. It is written at most four times a second, each time whole (written
/// aside, then renamed over the old one, so a reader never sees half of it), and removed when
/// the run finishes: it is no result.
pub(super) struct Progress {
    path: std::path::PathBuf,
    steps: usize,
    started: std::time::Instant,
    last: Option<std::time::Instant>,
}

impl Progress {
    const FILE: &'static str = "progress.json";

    pub(super) fn new(out: &Path, steps: usize) -> Self {
        Self {
            path: out.join(Self::FILE),
            steps,
            started: std::time::Instant::now(),
            last: None,
        }
    }

    pub(super) fn step(&mut self, step: usize, time: f64, goals: &serde_json::Value) {
        let now = std::time::Instant::now();
        if self.last.is_some_and(|last| now.duration_since(last).as_millis() < 250) && step < self.steps {
            return;
        }
        self.last = Some(now);
        let text = serde_json::json!({
            "step": step,
            "steps": self.steps,
            "time_s": time,
            "wall_s": now.duration_since(self.started).as_secs_f64(),
            "goals": goals,
        });
        // Progress is a courtesy: a run never fails because it could not be reported.
        let aside = self.path.with_extension("json.part");
        if std::fs::write(&aside, text.to_string()).is_ok() {
            let _ = std::fs::rename(&aside, &self.path);
        }
    }

    pub(super) fn finish(&self) {
        let _ = std::fs::remove_file(&self.path);
        let _ = std::fs::remove_file(self.path.with_extension("json.part"));
    }
}
impl PolyScalarCase {
    pub(super) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        let (mesh, export) = self.mesh.build()?;
        require(
            self.velocity.is_finite() && self.initial_gradient.is_finite(),
            "nonfinite scalar profile/velocity",
        )?;
        unique(self.boundaries.iter().map(|b| b.patch.as_str()))?;
        let mut s = ScalarTransport::new(mesh.clone(), self.config)?;
        s.initialize_profile(|p| self.initial + self.initial_gradient.dot(p))?;
        s.set_source_constant(self.source)?;
        s.set_face_flux(
            mesh.faces()
                .iter()
                .map(|f| self.velocity.dot(f.area))
                .collect(),
        )?;
        for b in &self.boundaries {
            s.set_boundary(&b.patch, b.kind, b.value)?;
        }
        series(
            |i| {
                let r = if i > 0 { Some(s.step()?) } else { None };
                Ok((
                    s.time(),
                    vec![DataArray::scalar("scalar", s.values().to_vec())],
                    serde_json::json!({"linear":r,"volume_integral":s.volume_integral(),"minimum":s.minimum(),"maximum":s.maximum()}),
                    r.map(|r| r.converged),
                ))
            },
            out,
            m,
            &export,
            self.output,
            "transport",
        )?;
        m.metrics.insert("time_s".into(), s.time());
        m.metrics
            .insert("volume_integral".into(), s.volume_integral());
        m.metrics
            .insert("operator_assemblies".into(), s.operator_assemblies() as f64);
        Ok(())
    }
}
impl CollocatedFlowCase {
    /// Build both solver and visualization topology from one retained cell set.
    /// Empty obstacles retain the original box/sheared-box behavior.
    pub fn build_mesh(&self) -> Result<(PolyMesh, VtuMesh)> {
        super::obstacles::build(&self.mesh, &self.obstacles, &self.bodies, &self.face_conditions, self.cut_cells)
    }

    /// Names of all solids: grid boxes first, then surface bodies.
    pub fn solid_names(&self) -> Vec<&str> {
        self.obstacles
            .iter()
            .map(|o| o.name.as_str())
            .chain(self.bodies.iter().map(|b| b.name.as_str()))
            .collect()
    }

    pub(super) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        if let Some(settings) = &self.gpu {
            #[cfg(feature = "gpu")]
            return super::lattice::run(self, settings, out, m);
            #[cfg(not(feature = "gpu"))]
            {
                let _ = settings;
                return Err(SolverError::Unsupported(
                    "this build has no graphics-card solver: build cfd-solve with `--features gpu`, or run the case without `gpu`".into(),
                ));
            }
        }
        // Parts that turn through the grid are not solids of the mesh: run the case without
        // them, and move them step by step.
        // The ions' push on the air, from the corona's settled field. Its wires are far thinner
        // than a cell, so the air is then solved without them as solids.
        let ions = match &self.ion_wind {
            Some(wind) => Some(wind.solve(self)?),
            None => None,
        };
        let air = match &self.ion_wind {
            Some(wind) => Some(wind.without_wires(self)?),
            None => None,
        };
        let case = air.as_ref().unwrap_or(self);
        match super::turning::TurningParts::split(case)? {
            Some((still, parts)) => still.run_flow(out, m, parts, ions),
            None => case.run_flow(out, m, vec![], ions),
        }
    }

    fn run_flow(&self, out: &Path, m: &mut RunManifest, parts: Vec<super::turning::Parts>, ion_wind: Option<super::ion_wind::Solution>) -> Result<()> {
        // The heat solve runs on the background grid, where a body face is between a fluid cell
        // and a solid one: flow through it would carry heat out of the solid. Closed conditions
        // (walls, slip) on body faces are fine; openings there are not yet.
        if self.thermal.is_some() {
            for condition in &self.face_conditions {
                let open = self.pressure_boundaries.iter().any(|p| {
                    p.patch == condition.name && matches!(p.kind, PressureBoundaryType::FixedValue)
                }) || self.velocity_boundaries.iter().any(|v| {
                    v.patch == condition.name
                        && match v.kind {
                            VelocityBoundaryType::FixedValue => v.value.norm() > 0.0,
                            VelocityBoundaryType::ZeroGradient => true,
                            VelocityBoundaryType::Slip => false,
                        }
                });
                require(
                    !open,
                    format!(
                        "body face condition {} lets flow through a body face, which is not supported with conjugate heat transfer yet",
                        condition.name
                    ),
                )?;
            }
        }
        // Cut cells change which cells and faces exist; the features that map grid cells or
        // exterior faces by index are not combined with them yet.
        if self.cut_cells {
            for (unsupported, what) in [
                (self.thermal.is_some(), "conjugate heat transfer"),
                (!self.transferred.is_empty(), "transferred boundary conditions"),
                (!self.rotating_regions.is_empty(), "rotating regions"),
                (!self.internal_fans.is_empty(), "internal fans"),
                (!self.porous_blocks.is_empty(), "porous blocks"),
                (self.fan.is_some(), "an external fan"),
                (!self.mesh.open_sides.is_empty(), "open sides on the mesh"),
            ] {
                require(!unsupported, format!("cut cells are not supported with {what} yet"))?;
            }
        }
        if let Some(dust) = &self.dust {
            dust.validate()?;
            require(!self.cut_cells, "dust is not supported with cut cells yet")?;
            require(self.rotating_regions.is_empty(), "dust is not supported with rotating regions yet")?;
        }
        let (mesh, export) = self.build_mesh()?;
        positive(self.steady_velocity_tolerance, "steady velocity tolerance")?;
        positive(
            self.steady_continuity_tolerance,
            "steady continuity tolerance",
        )?;
        unique(self.velocity_boundaries.iter().map(|b| b.patch.as_str()))?;
        unique(self.pressure_boundaries.iter().map(|b| b.patch.as_str()))?;
        if !self.obstacles.is_empty() || !self.bodies.is_empty() {
            for name in self
                .velocity_boundaries
                .iter()
                .map(|b| b.patch.as_str())
                .chain(self.pressure_boundaries.iter().map(|b| b.patch.as_str()))
            {
                let patch = mesh.patch_index(name)?;
                // With open sides named, a closed side whose air was all filled is just wall.
                let closed = !self.mesh.open_sides.is_empty() && !self.mesh.open_sides.iter().any(|s| s == name);
                require(
                    closed || mesh.faces().iter().any(|face| face.patch == Some(patch)),
                    format!("obstacles remove every face of configured boundary patch {name}"),
                )?;
            }
        }
        for obstacle in self.solid_names() {
            for b in self
                .velocity_boundaries
                .iter()
                .filter(|b| b.patch == obstacle)
            {
                require(
                    b.kind == VelocityBoundaryType::FixedValue && b.value == Vec3::ZERO,
                    "obstacle velocity boundaries must be stationary no-slip walls",
                )?;
            }
            for b in self
                .pressure_boundaries
                .iter()
                .filter(|b| b.patch == obstacle)
            {
                require(
                    b.kind == PressureBoundaryType::ZeroGradient && b.value == 0.0,
                    "obstacle pressure boundaries must be zero-gradient",
                )?;
            }
        }
        let mut s = CollocatedIncompressible::new(mesh.clone(), self.config)?;
        s.initialize_uniform(self.initial_velocity, self.initial_pressure)?;
        for b in &self.velocity_boundaries {
            s.set_velocity_boundary(&b.patch, b.kind, b.value)?;
        }
        for b in &self.pressure_boundaries {
            s.set_pressure_boundary(&b.patch, b.kind, b.value)?;
        }
        for obstacle in self.solid_names() {
            s.set_velocity_boundary(obstacle, VelocityBoundaryType::FixedValue, Vec3::ZERO)?;
            s.set_pressure_boundary(obstacle, PressureBoundaryType::ZeroGradient, 0.0)?;
        }
        let frames = super::rotating::RotatingFrames::new(self, &mesh)?;
        let frame_velocity = frames.cell_velocities(&mesh);
        // The air's velocity relative to the porous zones: those that turn move with their frame.
        let relative = |velocity: &[Vec3]| -> Vec<Vec3> {
            velocity.iter().zip(&frame_velocity).map(|(u, v)| v.map_or(*u, |v| *u - v)).collect()
        };
        let mut profiles = self.transferred_profiles(&mesh)?;
        let frame_flux = frames.rotate_walls(self, &mesh, &mut profiles)?;
        let turning = if parts.is_empty() { None } else { Some(super::turning::TurningParts::new(self, &mesh, parts)?) };
        if let Some(parts) = &turning {
            parts.spin_walls(&mesh, &mut profiles)?;
        }
        s.set_face_profiles(profiles)?;
        if !frames.is_empty() {
            s.set_convective_flux_offset(frame_flux)?;
        }
        let ion_acceleration = match &ion_wind {
            Some(solution) => Some(solution.acceleration(self, mesh.cells().iter().map(|cell| cell.center))?),
            None => None,
        };
        let with_ions = |mut a: Vec<Vec3>| {
            if let Some(ions) = &ion_acceleration {
                for (slot, push) in a.iter_mut().zip(ions) {
                    *slot += *push;
                }
            }
            a
        };
        let mut base_acceleration = with_ions(vec![self.acceleration; mesh.cell_count()]);
        s.set_body_acceleration(&base_acceleration)?;
        let mut internal_fans = super::internal_fan::InternalFans::new(self, &mesh)?;
        let mut fan = match &self.fan {
            Some(f) => {
                let controller = super::fan::FanController::new(self, f, &mesh)?;
                s.set_velocity_boundary(
                    controller.patch(),
                    VelocityBoundaryType::FixedValue,
                    controller.velocity(),
                )?;
                Some(controller)
            }
            None => None,
        };
        let mut energy = match &self.thermal {
            Some(heat) => Some(super::conjugate::EnergyState::new(self, heat)?),
            None => None,
        };
        let mut monitor = super::goals::GoalMonitor::new(self, &mesh)?;
        let fixed_pressure = super::goals::fixed_pressure_lookup(self, &mesh);
        let stop = std::cell::Cell::new(false);
        // The goals' latest values, for the progress file while the run goes on.
        let latest_goals = std::cell::RefCell::new(serde_json::Value::Null);
        let porous = if self.porous_blocks.is_empty() {
            None
        } else {
            Some(super::porous::PorousZones::new(self, &mesh)?)
        };
        // A porous zone that turns (a cooler's fins on a rotor) resists the air's motion
        // relative to it: the drag pulls toward the frame's velocity, −β(U − Ω×r).
        let base_target: Vec<Vec3> = if porous.is_some() && !frames.is_empty() {
            frame_velocity.iter().map(|v| v.unwrap_or(Vec3::ZERO)).collect()
        } else {
            vec![Vec3::ZERO; mesh.cell_count()]
        };
        if porous.is_some() && !frames.is_empty() {
            s.set_drag_target(&base_target)?;
        }
        let mut motion = match &self.motion_frames {
            Some(spec) => Some(super::motion::MotionSeries::new(spec)?),
            None => None,
        };
        let mut last = None;
        let steady = self.method == FlowMethod::Simple;
        let stem = if steady { "steady_iterations" } else { "flow" };
        series_until(
            |i| {
                let info = if i > 0 {
                    let beta = match &porous {
                        Some(zones) => Some(zones.drag(self, &relative(s.velocity()))?),
                        None => None,
                    };
                    if !frames.is_empty() || internal_fans.is_some() {
                        let mut a = base_acceleration.clone();
                        if let Some(fans) = &internal_fans {
                            fans.add_to(&mut a);
                        }
                        if !frames.is_empty() {
                            a = frames.acceleration(&a, s.velocity());
                        }
                        s.set_body_acceleration(&a)?;
                    }
                    if let Some(parts) = &turning {
                        // The parts at their angle at the end of this step.
                        let (pulled, toward) = parts.drag(self, &mesh, s.time() + self.config.dt, s.velocity())?;
                        let mut drag = beta.clone().unwrap_or_else(|| vec![0.0; mesh.cell_count()]);
                        let mut target = base_target.clone();
                        for (c, b) in pulled.iter().enumerate() {
                            if *b > 0.0 {
                                drag[c] = *b;
                                target[c] = toward[c];
                            }
                        }
                        s.set_implicit_drag(&drag)?;
                        s.set_drag_target(&target)?;
                    } else if let Some(beta) = &beta {
                        s.set_implicit_drag(beta)?;
                    }
                    if let Some(model) = self.turbulence {
                        s.set_eddy_viscosity(&crate::fvm::eddy_viscosity(&mesh, s.velocity(), model)?)?;
                    }
                    let r = match self.method {
                        FlowMethod::Simple => s.iterate_simple()?,
                        FlowMethod::Piso => s.step_piso()?,
                        FlowMethod::Pimple => s.step_pimple()?,
                    };
                    let linear =
                        r.pressure.converged && s.momentum_results().iter().all(|r| r.converged);
                    last = Some((r, linear));
                    if let (Some(state), Some(heat)) = (energy.as_mut(), &self.thermal) {
                        if let Some(b) = &heat.buoyancy {
                            state.step(&s.convective_flux(), heat.inflow_temperature_k, self.config.dt)?;
                            base_acceleration =
                                with_ions(state.buoyancy(b, self.acceleration, heat.inflow_temperature_k));
                            s.set_body_acceleration(&base_acceleration)?;
                        }
                    }
                    if let Some(goals) = monitor.as_mut() {
                        if goals.due(i) {
                            if let (Some(state), Some(heat)) = (energy.as_mut(), &self.thermal) {
                                if heat.buoyancy.is_none() && goals.needs_thermal_refresh(i) {
                                    state.steady(&s.convective_flux(), heat.inflow_temperature_k)?;
                                }
                            }
                            let lookup =
                                |patch: usize| fixed_pressure.get(patch).copied().flatten();
                            if goals.record(
                                i,
                                &mesh,
                                s.face_flux(),
                                s.pressure(),
                                s.velocity(),
                                &lookup,
                                energy.as_ref(),
                            )? {
                                goals.stopped_at = Some(i);
                                stop.set(true);
                            }
                            if let Ok(mut latest) = latest_goals.try_borrow_mut() {
                                *latest = goals.latest();
                            }
                        }
                    }
                    if let Some(fans) = internal_fans.as_mut() {
                        fans.update(i, &mesh, s.face_flux());
                    }
                    if let Some(controller) = fan.as_mut() {
                        if let Some(velocity) = controller.update(i, &mesh, s.pressure())? {
                            let patch = controller.patch().to_owned();
                            s.set_velocity_boundary_value(&patch, velocity)?;
                        }
                    }
                    Some(r)
                } else {
                    None
                };
                let d = velocity_derived_fields(&mesh, s.velocity())?;
                let mut data = vec![
                    DataArray::vector("velocity_m_per_s", s.velocity().to_vec()),
                    DataArray::scalar("kinematic_pressure_m2_per_s2", s.pressure().to_vec()),
                    DataArray::vector("vorticity_per_s", d.vorticity),
                    DataArray::scalar("Q_per_s2", d.q_criterion),
                    DataArray::scalar("lambda2_per_s2", d.lambda2),
                    DataArray::scalar("enstrophy_per_s2", d.enstrophy),
                ];
                if let (Some(state), Some(heat)) = (energy.as_ref(), &self.thermal) {
                    if heat.buoyancy.is_some() {
                        data.push(DataArray::scalar(
                            "temperature_k",
                            state.fluid_temperature(heat.inflow_temperature_k),
                        ));
                    }
                }
                if let Some(model) = self.turbulence {
                    data.push(DataArray::scalar("eddy_viscosity_m2_per_s", crate::fvm::eddy_viscosity(&mesh, s.velocity(), model)?));
                }
                if let Some(series) = motion.as_mut() {
                    series.offer(i, s.time(), &data)?;
                }
                Ok((
                    if steady { i as f64 } else { s.time() },
                    data,
                    serde_json::json!({"physical_time_s":s.time(),"coupling":info,"momentum":s.momentum_results(),"continuity_l2":s.continuity_l2()?,
                        "fan":fan.as_ref().and_then(|f| f.history.last().copied())}),
                    last.map(|(_, linear)| linear),
                ))
            },
            out,
            m,
            &export,
            self.output,
            stem,
            &stop,
            !self.results_only,
            !self.skip_initial_frame,
            &latest_goals,
        )?;
        if let Some((r, linear)) = last {
            m.metrics
                .insert("velocity_rms_change".into(), r.velocity_rms_change);
            if steady {
                m.steady_state_converged = Some(
                    linear
                        && r.velocity_rms_change <= self.steady_velocity_tolerance
                        && r.continuity_l2 <= self.steady_continuity_tolerance,
                );
            }
        }
        m.metrics.insert("time_s".into(), s.time());
        if self.mesh.xy_shear == 0.0 {
            // The collocated PISO/PIMPLE path is reliable for small viscous diffusion numbers;
            // keep this below about 0.1 (see the README).
            let h = self.mesh.min_width();
            m.metrics.insert(
                "max_viscous_diffusion_number".into(),
                self.config.kinematic_viscosity * self.config.dt / (h * h),
            );
        }
        m.metrics.insert("continuity_l2".into(), s.continuity_l2()?);
        m.metrics
            .insert("continuity_max".into(), s.continuity_max()?);
        m.metrics
            .insert("kinetic_energy_J".into(), s.kinetic_energy());
        if !self.obstacles.is_empty() || !self.bodies.is_empty() {
            super::obstacles::write_report(self, &mesh, s.face_flux(), out, m)?;
        }
        if let Some(zones) = &porous {
            zones.write_report(self, &mesh, &relative(s.velocity()), out, m)?;
        }
        let turned = turning.as_ref().map(|t| t.report(s.time())).unwrap_or_default();
        if let Some(series) = &motion {
            series.write(out, m, turned.clone())?;
        }
        if !turned.is_empty() {
            let mut report = frames.report(&mesh, s.velocity());
            if let Some(rows) = report.get_mut("regions").and_then(serde_json::Value::as_array_mut) {
                rows.extend(turned);
            }
            std::fs::write(out.join("rotating_regions.json"), serde_json::to_vec_pretty(&report)?)?;
            m.files.push("rotating_regions.json".into());
        } else if !frames.is_empty() {
            let report = frames.report(&mesh, s.velocity());
            std::fs::write(out.join("rotating_regions.json"), serde_json::to_vec_pretty(&report)?)?;
            m.files.push("rotating_regions.json".into());
        }
        if let Some(controller) = fan {
            super::fan::write_report(&controller, out, m)?;
        }
        if let Some(fans) = &internal_fans {
            fans.write_report(out, m)?;
        }
        if let Some(solution) = &ion_wind {
            solution.write(out, m)?;
        }
        if let Some(goals) = &monitor {
            goals.write(out, m)?;
        }
        let mut background_temperature_k = None;
        if let (Some(mut state), Some(heat)) = (energy, &self.thermal) {
            if heat.buoyancy.is_none() {
                state.steady(&s.convective_flux(), heat.inflow_temperature_k)?;
            }
            if self.dust.is_some() {
                background_temperature_k = Some(state.cell_temperature(heat.inflow_temperature_k));
            }
            state.finish(self, heat, s.face_flux(), out, m)?;
        }
        if let Some(dust) = &self.dust {
            let fields = super::dust::DustFields {
                velocity: s.velocity(),
                face_flux: s.face_flux(),
                background_temperature_k,
                gas_conductivity_w_per_m_k: self
                    .thermal
                    .as_ref()
                    .map_or(0.026, |t| t.fluid.conductivity_w_per_m_k),
            };
            super::dust::run(self, dust, &mesh, &fields, out, m)?;
        }
        Ok(())
    }
}
impl SolidHeatCase {
    pub(super) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        let (mesh, export) = self.mesh.build()?;
        require(
            self.initial_gradient.is_finite(),
            "invalid temperature gradient",
        )?;
        unique(self.boundaries.iter().map(|b| b.patch.as_str()))?;
        let mut s = SolidHeatConduction::new(mesh, self.config)?;
        s.initialize_profile(|p| self.initial + self.initial_gradient.dot(p))?;
        s.set_volumetric_heat_source_constant(self.source)?;
        for b in &self.boundaries {
            s.set_boundary(
                &b.patch,
                if b.kind == ScalarBoundaryType::FixedValue {
                    SolidThermalBoundaryType::FixedTemperature
                } else {
                    SolidThermalBoundaryType::Adiabatic
                },
                b.value,
            )?;
        }
        series(
            |i| {
                let r = if i > 0 { Some(s.step()?) } else { None };
                Ok((
                    s.time(),
                    vec![DataArray::scalar("temperature_K", s.temperature().to_vec())],
                    serde_json::json!({"linear":r,"sensible_energy_J":s.total_sensible_energy()}),
                    r.map(|r| r.converged),
                ))
            },
            out,
            m,
            &export,
            self.output,
            "solid_heat",
        )?;
        m.metrics.insert("time_s".into(), s.time());
        m.metrics
            .insert("sensible_energy_J".into(), s.total_sensible_energy());
        Ok(())
    }
}
impl ThermalTransportCase {
    pub(super) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        let (mesh, export) = self.mesh.build()?;
        require(
            self.velocity.is_finite()
                && self.initial_gradient.is_finite()
                && self.source.is_finite(),
            "invalid thermal inputs",
        )?;
        unique(self.boundaries.iter().map(|b| b.patch.as_str()))?;
        let mut s = ThermalTransport::new(mesh.clone(), self.config)?;
        s.initialize_profile(|p| self.initial + self.initial_gradient.dot(p))?;
        for b in &self.boundaries {
            s.set_boundary(
                &b.patch,
                ThermalBoundary {
                    fixed_temperature: b.kind == ScalarBoundaryType::FixedValue,
                    temperature: b.value,
                },
            )?;
        }
        s.set_face_mass_flux(
            mesh.faces()
                .iter()
                .map(|f| self.config.density * self.velocity.dot(f.area))
                .collect(),
        )?;
        s.set_reactive_radiative_source(
            Some(Box::new(move |_, _, _| Ok(self.source))),
            Arc::new(OpticallyThinRadiation::new(self.absorption)?),
            self.environment_temperature,
        )?;
        if let Some(dt) = s.transport_stable_timestep(1.0)? {
            require(
                self.config.dt <= dt,
                "explicit thermal dt exceeds transport stability bound",
            )?;
            m.metrics.insert("transport_dt_bound_s".into(), dt);
        }
        series(
            |i| {
                if i > 0 {
                    s.step()?;
                }
                Ok((
                    s.time(),
                    vec![DataArray::scalar("temperature_K", s.temperature().to_vec())],
                    serde_json::json!({"sensible_energy_J":s.total_sensible_enthalpy()?}),
                    None,
                ))
            },
            out,
            m,
            &export,
            self.output,
            "thermal",
        )?;
        m.metrics.insert("time_s".into(), s.time());
        m.metrics
            .insert("sensible_energy_J".into(), s.total_sensible_enthalpy()?);
        Ok(())
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StressPatch {
    pub patch: String,
    pub kind: ScalarBoundaryType,
    pub value: SymmetricTensor3,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "model", rename_all = "snake_case", deny_unknown_fields)]
pub enum RansModelSpec {
    SpalartAllmaras {
        #[serde(default)]
        config: SpalartAllmarasConfig,
        nu_tilde: f64,
        wall_distance: f64,
        #[serde(default)]
        boundaries: Vec<ScalarPatch>,
    },
    KEpsilon {
        #[serde(default)]
        config: KEpsilonConfig,
        k: f64,
        epsilon: f64,
        #[serde(default)]
        k_boundaries: Vec<ScalarPatch>,
        #[serde(default)]
        epsilon_boundaries: Vec<ScalarPatch>,
    },
    KOmegaSst {
        #[serde(default)]
        config: KOmegaSSTConfig,
        k: f64,
        omega: f64,
        wall_distance: f64,
        grid_scale: Option<f64>,
        #[serde(default)]
        k_boundaries: Vec<ScalarPatch>,
        #[serde(default)]
        omega_boundaries: Vec<ScalarPatch>,
    },
    ReynoldsStress {
        #[serde(default)]
        config: ReynoldsStressConfig,
        stress: SymmetricTensor3,
        epsilon: f64,
        #[serde(default)]
        stress_boundaries: Vec<StressPatch>,
        #[serde(default)]
        epsilon_boundaries: Vec<ScalarPatch>,
    },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RansTransportCase {
    #[serde(default)]
    pub mesh: PolyMeshSpec,
    #[serde(default)]
    pub output: PolyOutput,
    pub turbulence: RansModelSpec,
    #[serde(default)]
    pub velocity: Vec3,
    #[serde(default)]
    pub velocity_gradient: VelocityGradient3,
}
enum NativeRans {
    Sa(SpalartAllmarasTransport),
    Ke(KEpsilonTransport),
    Sst(KOmegaSSTTransport),
    Rsm(ReynoldsStressTransport),
}
impl RansModelSpec {
    fn build(&self, mesh: PolyMesh) -> Result<NativeRans> {
        Ok(match self {
            Self::SpalartAllmaras {
                config,
                nu_tilde,
                wall_distance,
                boundaries,
            } => {
                let mut s = SpalartAllmarasTransport::new(mesh, *config)?;
                s.initialize(*nu_tilde)?;
                s.set_wall_distance(*wall_distance)?;
                unique(boundaries.iter().map(|b| b.patch.as_str()))?;
                for b in boundaries {
                    s.set_boundary(&b.patch, b.kind, b.value)?;
                }
                NativeRans::Sa(s)
            }
            Self::KEpsilon {
                config,
                k,
                epsilon,
                k_boundaries,
                epsilon_boundaries,
            } => {
                let mut s = KEpsilonTransport::new(mesh, *config)?;
                s.initialize(*k, *epsilon)?;
                unique(k_boundaries.iter().map(|b| b.patch.as_str()))?;
                unique(epsilon_boundaries.iter().map(|b| b.patch.as_str()))?;
                for b in k_boundaries {
                    s.set_k_boundary(&b.patch, b.kind, b.value)?;
                }
                for b in epsilon_boundaries {
                    s.set_epsilon_boundary(&b.patch, b.kind, b.value)?;
                }
                NativeRans::Ke(s)
            }
            Self::KOmegaSst {
                config,
                k,
                omega,
                wall_distance,
                grid_scale,
                k_boundaries,
                omega_boundaries,
            } => {
                let mut s = KOmegaSSTTransport::new(mesh, *config)?;
                s.initialize(*k, *omega)?;
                s.set_wall_distance(*wall_distance)?;
                if let Some(d) = grid_scale {
                    s.set_grid_scale(*d)?;
                }
                unique(k_boundaries.iter().map(|b| b.patch.as_str()))?;
                unique(omega_boundaries.iter().map(|b| b.patch.as_str()))?;
                for b in k_boundaries {
                    s.set_k_boundary(&b.patch, b.kind, b.value)?;
                }
                for b in omega_boundaries {
                    s.set_omega_boundary(&b.patch, b.kind, b.value)?;
                }
                NativeRans::Sst(s)
            }
            Self::ReynoldsStress {
                config,
                stress,
                epsilon,
                stress_boundaries,
                epsilon_boundaries,
            } => {
                let n = mesh.cell_count();
                let mut s = ReynoldsStressTransport::new(mesh, *config)?;
                s.initialize_profile(&vec![*stress; n], &vec![*epsilon; n])?;
                unique(stress_boundaries.iter().map(|b| b.patch.as_str()))?;
                unique(epsilon_boundaries.iter().map(|b| b.patch.as_str()))?;
                for b in stress_boundaries {
                    s.set_boundary(&b.patch, b.kind, b.value)?;
                }
                for b in epsilon_boundaries {
                    s.set_epsilon_boundary(&b.patch, b.kind, b.value)?;
                }
                NativeRans::Rsm(s)
            }
        })
    }
}
impl RansTransportCase {
    pub(super) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        let (mesh, export) = self.mesh.build()?;
        require(
            self.velocity.is_finite() && self.velocity_gradient.iter().all(|v| v.is_finite()),
            "nonfinite RANS velocity",
        )?;
        let velocity = |p: Vec3| {
            let g = self.velocity_gradient;
            self.velocity
                + Vec3::new(
                    g[0] * p.x + g[1] * p.y + g[2] * p.z,
                    g[3] * p.x + g[4] * p.y + g[5] * p.z,
                    g[6] * p.x + g[7] * p.y + g[8] * p.z,
                )
        };
        let u: Vec<_> = mesh.cells().iter().map(|c| velocity(c.center)).collect();
        let flux: Vec<_> = mesh
            .faces()
            .iter()
            .map(|f| velocity(f.center).dot(f.area))
            .collect();
        let mut solver = self.turbulence.build(mesh)?;
        match &mut solver {
            NativeRans::Sa(s) => {
                s.set_velocity(&u)?;
                s.set_face_flux(flux)?;
            }
            NativeRans::Ke(s) => {
                s.set_velocity(&u)?;
                s.set_face_flux(flux)?;
            }
            NativeRans::Sst(s) => {
                s.set_velocity(&u)?;
                s.set_face_flux(flux)?;
            }
            NativeRans::Rsm(s) => {
                s.set_velocity(&u)?;
                s.set_face_flux(flux)?;
            }
        }
        let mut time = 0.0;
        series(
            |i| {
                let (t, mut data, linear) = match &mut solver {
                    NativeRans::Sa(s) => {
                        let r = if i > 0 { Some(s.step()?) } else { None };
                        (
                            s.time(),
                            vec![
                                DataArray::scalar("nu_tilde_m2_per_s", s.nu_tilde().to_vec()),
                                DataArray::scalar(
                                    "eddy_viscosity_m2_per_s",
                                    s.kinematic_eddy_viscosity()?,
                                ),
                            ],
                            r.map(|r| r.converged),
                        )
                    }
                    NativeRans::Ke(s) => {
                        let r = if i > 0 { Some(s.step()?) } else { None };
                        (
                            s.time(),
                            vec![
                                DataArray::scalar("k_m2_per_s2", s.k().to_vec()),
                                DataArray::scalar("epsilon_m2_per_s3", s.epsilon().to_vec()),
                                DataArray::scalar(
                                    "eddy_viscosity_m2_per_s",
                                    s.kinematic_eddy_viscosity()?,
                                ),
                            ],
                            r.map(|r| r.first.converged && r.second.converged),
                        )
                    }
                    NativeRans::Sst(s) => {
                        let r = if i > 0 { Some(s.step()?) } else { None };
                        (
                            s.time(),
                            vec![
                                DataArray::scalar("k_m2_per_s2", s.k().to_vec()),
                                DataArray::scalar("omega_per_s", s.omega().to_vec()),
                                DataArray::scalar(
                                    "eddy_viscosity_m2_per_s",
                                    s.kinematic_eddy_viscosity()?,
                                ),
                                DataArray::scalar("SST_F1", s.blending_f1().to_vec()),
                                DataArray::scalar("SST_F2", s.blending_f2().to_vec()),
                                DataArray::scalar(
                                    "DES_dissipation_factor",
                                    s.hybrid_dissipation_factor().to_vec(),
                                ),
                            ],
                            r.map(|r| r.first.converged && r.second.converged),
                        )
                    }
                    NativeRans::Rsm(s) => {
                        let r = if i > 0 { Some(s.step()?) } else { None };
                        let stress = s.reynolds_stress();
                        let data = vec![
                            DataArray {
                                name: "Reynolds_stress_xx_yy_zz_xy_xz_yz_m2_per_s2".into(),
                                components: 6,
                                values: stress.iter().flat_map(|r| r.components()).collect(),
                            },
                            DataArray::scalar("k_m2_per_s2", s.turbulent_kinetic_energy()),
                            DataArray::scalar("epsilon_m2_per_s3", s.epsilon().to_vec()),
                            DataArray::scalar(
                                "eddy_viscosity_m2_per_s",
                                s.kinematic_eddy_viscosity()?,
                            ),
                        ];
                        (
                            s.time(),
                            data,
                            r.map(|r| r.stress.iter().all(|r| r.converged) && r.epsilon.converged),
                        )
                    }
                };
                time = t;
                data.push(DataArray::vector("prescribed_velocity_m_per_s", u.clone()));
                Ok((
                    t,
                    data,
                    serde_json::json!({"linear_converged":linear,"velocity_coupling":"prescribed"}),
                    linear,
                ))
            },
            out,
            m,
            &export,
            self.output,
            "rans",
        )?;
        m.metrics.insert("time_s".into(), time);
        Ok(())
    }
}
