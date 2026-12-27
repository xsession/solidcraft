//! Typed contracts for the independent Multiphysics commands.
use crate::multiphysics_jobs::JobSnapshot;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::Value;
use solidcraft_multiphysics::{Project, Study, Template, Validation, case_hash};

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SurfaceInput {
    pub mesh: solidcraft_multiphysics::mesh_diagnostics::SurfaceMesh,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Empty {}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Create {
    pub template: String,
    pub name: String,
    #[serde(default)]
    pub case: Option<Value>,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StudyId {
    pub id: String,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Update {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    pub question: String,
    pub case: Value,
}
/// One study per value, replacing the existing scalar at an RFC 6901 pointer in a copy of
/// the source study's case.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Sweep {
    pub id: String,
    pub pointer: String,
    pub values: Vec<Value>,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CompareStudies {
    #[serde(default)]
    pub ids: Vec<String>,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Wizard {
    pub name: String,
    #[serde(default)]
    pub question: String,
    pub spec: solidcraft_multiphysics::wizard::EnclosureSpec,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct JobId {
    pub job_id: String,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ExportCase {
    pub id: String,
    pub path: String,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ExportResult {
    pub id: String,
    pub run_id: String,
    pub directory: String,
}
/// `multiphysics.result.report`: one study's component table over several runs.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ReportRuns {
    pub id: String,
    /// The runs, in this order (default: every run with a thermal report, oldest first).
    #[serde(default)]
    pub run_ids: Vec<String>,
    /// A new directory to write report.csv and report.html into.
    #[serde(default)]
    pub directory: Option<String>,
    /// Also return the CSV and HTML texts in the reply.
    #[serde(default)]
    pub inline: bool,
}

#[derive(Serialize, JsonSchema)]
pub struct ReportReply {
    pub runs: Vec<solidcraft_multiphysics::report::RunSummary>,
    /// The files written into `directory`.
    pub files: Vec<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub csv: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub html: Option<String>,
}

/// One run to compare: a study and one of its runs (default: its latest run with a thermal
/// report).
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CompareSide {
    pub id: String,
    #[serde(default)]
    pub run_id: Option<String>,
}

/// `multiphysics.result.compare`: two runs' component tables part by part.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CompareRuns {
    pub first: CompareSide,
    pub second: CompareSide,
    /// Also return the comparison as CSV.
    #[serde(default)]
    pub csv: bool,
}

#[derive(Serialize, JsonSchema)]
pub struct CompareReply {
    pub comparison: solidcraft_multiphysics::variants::Comparison,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub csv: Option<String>,
}

/// `multiphysics.model.mesh_study` makes the two coarser grids of a mesh study.
#[derive(Serialize, JsonSchema)]
pub struct MeshStudyReply {
    /// The fine study and its two clones, coarser by √2 and by 2: fine, medium, coarse.
    pub studies: [String; 3],
    /// Their base cell sizes (mm) and cell counts.
    pub cell_mm: [f64; 3],
    pub cells: [f64; 3],
}

/// `multiphysics.result.convergence`: the same study on three grids.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Convergence {
    pub fine: CompareSide,
    pub medium: CompareSide,
    pub coarse: CompareSide,
}

#[derive(Serialize, JsonSchema)]
pub struct ConvergenceReply {
    /// Cells of the three runs' grids, fine to coarse.
    pub cells: [f64; 3],
    /// Ratios of the grids' representative sizes, fine to medium and medium to coarse.
    pub ratios: [f64; 2],
    /// The inflow the temperature rises are measured from, °C.
    pub inflow_c: f64,
    pub parts: Vec<solidcraft_multiphysics::convergence::PartEstimate>,
    /// Notes on the grids (a ratio under 1.3, a run of an earlier revision).
    pub notes: Vec<String>,
}

/// `multiphysics.view.save`: keep a result view in a study, by name.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ViewSave {
    pub id: String,
    /// The view: its name, and what it shows. Without `ghosted`, the parts ghosted now.
    pub view: solidcraft_multiphysics::result_views::ResultView,
    /// Take the parts ghosted now in place of the view's `ghosted`.
    #[serde(default)]
    pub ghosted_now: bool,
}

/// `multiphysics.view.apply`, `multiphysics.view.remove`: a study's view by name.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ViewName {
    pub id: String,
    pub name: String,
}

#[derive(Serialize, JsonSchema)]
pub struct ViewsReply {
    /// The study's views, in the order they were first saved.
    pub views: Vec<solidcraft_multiphysics::result_views::ResultView>,
    /// For a save, whether it replaced a view of the same name.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub replaced: Option<bool>,
}

#[derive(Serialize, JsonSchema)]
pub struct ViewApplied {
    /// The view, for the host to set its cut plot, colour scale and range from.
    pub view: solidcraft_multiphysics::result_views::ResultView,
    /// The parts drawn see-through now.
    pub ghosted: Vec<String>,
    /// Parts the view names that the design no longer has (skipped).
    pub missing: Vec<String>,
    /// What colour-by gave, when the view colours the parts and the study has what it needs;
    /// otherwise why not, in `notes`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub colouring: Option<solidcraft_multiphysics::setup_check::Colouring>,
    pub notes: Vec<String>,
}

/// `multiphysics.module.capture`: keep a study's setup of one placement of a component.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModuleCapture {
    /// The study of the model whose setup is kept.
    pub id: String,
    /// The component definition, by name.
    pub component: String,
    /// The module's name (default "<component> setup"); one of the same name is replaced.
    #[serde(default)]
    pub name: Option<String>,
    /// Which placement to read, by its occurrences' names joined with `/` (default the first).
    #[serde(default)]
    pub placement: Option<String>,
}

/// `multiphysics.module.apply`: give a module to every placement of its component.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModuleApply {
    pub id: String,
    pub expected_revision: u64,
    pub module: String,
}

/// `multiphysics.module.remove`: a module by name.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModuleName {
    pub module: String,
}

/// `multiphysics.module.export` (the module to write, a new file) and `.import` (a file; module
/// renames what it holds).
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModuleFile {
    #[serde(default)]
    pub module: Option<String>,
    pub path: String,
}

#[derive(Serialize, JsonSchema)]
pub struct ModuleReply {
    pub module: solidcraft_multiphysics::modules::Module,
    /// Whether a module of the same name was replaced.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub replaced: Option<bool>,
    /// The component's placements, by label (for a capture).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub placements: Vec<String>,
}

#[derive(Serialize, JsonSchema)]
pub struct ModulesReply {
    pub modules: Vec<solidcraft_multiphysics::modules::Module>,
}

#[derive(Serialize, JsonSchema)]
pub struct ModuleApplied {
    /// Placements set up, and bodies set in them.
    pub placements: usize,
    pub bodies: usize,
    /// `placement/body` of the module's bodies a placement does not have.
    pub missing: Vec<String>,
    /// The study as built again (as `multiphysics.model.set` replies).
    pub build: Value,
}

/// One retained original VTU or PVD artifact, addressed by saved study and run identity.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct InspectResult {
    pub id: String,
    pub run_id: String,
    pub artifact: String,
}

#[derive(Serialize, JsonSchema)]
pub struct ResultInspection {
    pub id: String,
    pub run_id: String,
    pub artifact: String,
    pub captured_study_revision: u64,
    pub current_study_revision: u64,
    pub case_hash: String,
    pub stale: bool,
    pub content: ResultInspectionContent,
}

/// Metadata only: no field arrays, guessed units, or implied physical validation.
#[derive(Serialize, JsonSchema)]
#[serde(tag = "format", rename_all = "lowercase")]
pub enum ResultInspectionContent {
    Vtu { points: usize, cells: usize, connectivity_indices: usize, cell_types: Vec<u8>, fields: Vec<ResultField> },
    Pvd { frames: Vec<ResultFrame> },
}

#[derive(Serialize, JsonSchema)]
pub struct ResultField {
    pub name: String,
    pub association: String,
    pub data_type: String,
    pub components: usize,
    pub tuples: usize,
}

#[derive(Serialize, JsonSchema)]
pub struct ResultFrame {
    /// Producer coordinate, which may be physical time or iteration; no unit is inferred.
    pub coordinate: f64,
    pub file: String,
    pub part: usize,
    /// True when the referenced file is retained with this same run.
    pub retained: bool,
}
#[derive(Serialize, JsonSchema)]
pub struct StudyReply {
    pub study: StudyView,
}
/// A new study with a copy of another study's committed case.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CloneStudy {
    pub id: String,
    #[serde(default)]
    pub name: String,
}
#[derive(Serialize, JsonSchema)]
pub struct CloneReply {
    pub study: StudyView,
}
#[derive(Serialize, JsonSchema)]
pub struct SweepReply {
    pub studies: Vec<StudyView>,
}
#[derive(Serialize, JsonSchema)]
pub struct WizardReply {
    pub study: StudyView,
    pub report: solidcraft_multiphysics::wizard::WizardReport,
}
#[derive(Serialize, JsonSchema)]
pub struct ProjectReply {
    pub project: ProjectView,
}

/// One selected study's authoring state. Retained dataset bytes never enter command replies.
#[derive(Serialize, JsonSchema)]
pub struct StudyView {
    pub id: String,
    pub name: String,
    pub question: String,
    pub profile: String,
    pub revision: u64,
    pub case: Value,
    pub runs: Vec<RunSummary>,
    /// For a study of the loaded model: what it takes from the design.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub model: Option<solidcraft_multiphysics::model::ModelLink>,
}

/// A project listing contains identity and run metadata, without numerical case payloads.
#[derive(Serialize, JsonSchema)]
pub struct ProjectView {
    pub next_id: u64,
    pub studies: Vec<StudySummary>,
}

#[derive(Serialize, JsonSchema)]
pub struct StudySummary {
    pub id: String,
    pub name: String,
    pub question: String,
    pub profile: String,
    pub revision: u64,
    pub case_hash: String,
    /// The authored solver id when it is text of at most 80 bytes; otherwise absent.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub solver: Option<String>,
    pub runs: Vec<RunSummary>,
}

#[derive(Serialize, JsonSchema)]
pub struct RunSummary {
    pub id: String,
    pub study_revision: u64,
    pub case_hash: String,
    pub stale: bool,
    pub artifact_count: usize,
    pub execution_completed: bool,
    pub linear_solver_converged: Option<bool>,
    pub steady_state_converged: Option<bool>,
}

fn run_summaries(study: &Study, hash: &str) -> Vec<RunSummary> {
    study
        .runs
        .iter()
        .map(|run| RunSummary {
            id: run.id.clone(),
            study_revision: run.study_revision,
            case_hash: run.case_hash.clone(),
            stale: run.study_revision != study.revision || run.case_hash != hash,
            artifact_count: run.artifacts.len(),
            execution_completed: run.manifest.get("execution_completed").and_then(Value::as_bool).unwrap_or(false),
            linear_solver_converged: run.manifest.get("linear_solver_converged").and_then(Value::as_bool),
            steady_state_converged: run.manifest.get("steady_state_converged").and_then(Value::as_bool),
        })
        .collect()
}

impl TryFrom<&Study> for StudyView {
    type Error = solidcraft_multiphysics::Error;
    fn try_from(study: &Study) -> Result<Self, Self::Error> {
        let hash = case_hash(&study.case)?;
        Ok(Self {
            id: study.id.clone(),
            name: study.name.clone(),
            question: study.question.clone(),
            profile: study.profile.clone(),
            revision: study.revision,
            case: study.case.clone(),
            runs: run_summaries(study, &hash),
            model: study.model.clone(),
        })
    }
}

impl TryFrom<&Study> for StudySummary {
    type Error = solidcraft_multiphysics::Error;
    fn try_from(study: &Study) -> Result<Self, Self::Error> {
        let hash = case_hash(&study.case)?;
        let solver = study.case.get("solver").and_then(Value::as_str).filter(|solver| solver.len() <= 80).map(str::to_owned);
        Ok(Self {
            id: study.id.clone(),
            name: study.name.clone(),
            question: study.question.clone(),
            profile: study.profile.clone(),
            revision: study.revision,
            solver,
            runs: run_summaries(study, &hash),
            case_hash: hash,
        })
    }
}

impl TryFrom<&Project> for ProjectView {
    type Error = solidcraft_multiphysics::Error;
    fn try_from(project: &Project) -> Result<Self, Self::Error> {
        Ok(Self { next_id: project.next_id, studies: project.studies.iter().map(StudySummary::try_from).collect::<Result<_, _>>()? })
    }
}
#[derive(Serialize, JsonSchema)]
pub struct CatalogReply {
    pub catalog: Value,
    pub templates: Vec<Template>,
    pub host_available: bool,
}
#[derive(Serialize, JsonSchema)]
pub struct PreflightReply {
    pub validation: Validation,
    pub host_available: bool,
    pub execution_scope: String,
}
#[derive(Serialize, JsonSchema)]
pub struct JobsReply {
    pub jobs: Vec<JobSnapshot>,
}
#[derive(Serialize, JsonSchema)]
pub struct Removed {
    pub removed: String,
}
#[derive(Serialize, JsonSchema)]
pub struct Exported {
    pub files: Vec<String>,
}

/// CAD bodies to bring into a 3-D airflow case (see `case_scene::import_components`).
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ComponentImport {
    pub case: Value,
    /// Body names of the current model; empty means every body.
    #[serde(default)]
    pub bodies: Vec<String>,
    /// Tessellation quality: standard (default), fine or finest.
    #[serde(default)]
    pub quality: Option<String>,
    #[serde(default)]
    pub options: solidcraft_multiphysics::case_scene::ImportOptions,
}

/// The bodies of the current model, by name.
#[derive(Serialize, JsonSchema)]
pub struct CadBodies {
    pub bodies: Vec<String>,
}

/// Which of the engineering database's fans to list, and the speed to give their curves at.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FanList {
    /// Only this fan (its id).
    #[serde(default)]
    pub id: Option<String>,
    /// Each curve at this speed (rpm) by the fan laws, as well as at the rated speed.
    #[serde(default)]
    pub rpm: Option<f64>,
}

/// One fan of the engineering database.
#[derive(Serialize, JsonSchema)]
pub struct FanEntry {
    pub id: String,
    pub name: String,
    pub kind: String,
    pub diameter_mm: f64,
    pub hub_mm: f64,
    pub rated_rpm: f64,
    /// `[volume flow m³/s, static pressure rise Pa]` at the rated speed.
    pub curve: Vec<[f64; 2]>,
    /// The asked speed and the curve at it, when a speed was asked.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rpm: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub curve_at_rpm: Option<Vec<[f64; 2]>>,
}

/// The engineering database's fans.
#[derive(Serialize, JsonSchema)]
pub struct FanListReply {
    pub fans: Vec<FanEntry>,
    /// What the curves are: representative curves of their kind, not a maker's data.
    pub note: String,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FeaturePrepare {
    pub case: Value,
    pub kind: solidcraft_multiphysics::authoring::FeatureKind,
    pub name: String,
    #[serde(default)]
    pub replace_fan_patch_conditions: bool,
}

// ---------------------------------------------------------------- studies of the loaded model

/// `multiphysics.model.create`: a study of the loaded model.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelCreate {
    pub name: String,
    /// The 3-D flow template whose fluid and solver settings the study starts from
    /// (default `flow-channel`).
    #[serde(default)]
    pub template: Option<String>,
    #[serde(default)]
    pub analysis: solidcraft_multiphysics::model::Analysis,
    /// Bodies of the design; empty or absent means every body.
    #[serde(default)]
    pub bodies: Vec<String>,
    /// A part selection whose bodies the study uses, worked out again at every build
    /// (`multiphysics.parts.selection`); not with `bodies`.
    #[serde(default)]
    pub selection: Option<String>,
    #[serde(default)]
    pub margin_mm: f64,
    #[serde(default)]
    pub cell_mm: Option<f64>,
    /// The fluid and run length (default air for two seconds, stopping once the goals settle).
    #[serde(default)]
    pub flow: Option<solidcraft_multiphysics::model::ModelFlow>,
}

/// `multiphysics.model.leave_out_small`: leave the parts smaller than a size out of a study.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelLeaveOutSmall {
    pub id: String,
    pub expected_revision: u64,
    /// Parts whose largest bounding-box side is under this many millimetres are left out.
    pub below_mm: f64,
}

/// `multiphysics.model.set`: replace a model study's settings and build its case again.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelSet {
    pub id: String,
    pub expected_revision: u64,
    #[serde(default)]
    pub analysis: Option<solidcraft_multiphysics::model::Analysis>,
    /// The study's bodies by name; replaces a part selection.
    #[serde(default)]
    pub bodies: Option<Vec<String>>,
    /// A part selection whose bodies the study uses from now on; `""` goes back to the list.
    #[serde(default)]
    pub selection: Option<String>,
    #[serde(default)]
    pub margin_mm: Option<f64>,
    /// A cell size in mm; `0` goes back to the automatic size.
    #[serde(default)]
    pub cell_mm: Option<f64>,
    /// Keep the fluid part of the cells the bodies cut (companion 0.14.0).
    #[serde(default)]
    pub cut_cells: Option<bool>,
    /// How fine the automatic grid is, 1 to 7 (3 is the automatic size); 0 goes back to it.
    /// Setting a level clears a typed cell size.
    #[serde(default)]
    pub mesh_level: Option<u8>,
    /// The fluid and how long the run simulates.
    #[serde(default)]
    pub flow: Option<solidcraft_multiphysics::model::ModelFlow>,
    /// The bodies that are porous zones, with their resistances (replaces the list; [] for none).
    #[serde(default)]
    pub porous: Option<Vec<solidcraft_multiphysics::model::ModelPorous>>,
    /// Bodies that stand for fans inside the domain (replaces the list; [] for none).
    #[serde(default)]
    pub internal_fans: Option<Vec<solidcraft_multiphysics::model::ModelInternalFan>>,
    /// Regions turning about an axis around bodies (replaces the list; [] for none).
    #[serde(default)]
    pub rotating: Option<Vec<solidcraft_multiphysics::model::ModelRotating>>,
    /// Close the grid faces thin walls cross between fluid cells (lumped plates).
    #[serde(default)]
    pub close_thin_walls: Option<bool>,
    /// Run the flow on a graphics card, on a lattice this many times finer than the grid along
    /// each axis (1 to 16); 0 goes back to the processor's solver.
    #[serde(default)]
    pub gpu_refine: Option<u8>,
}

/// `multiphysics.model.surroundings`: the air around an external study, or remove it.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelSurroundingsInput {
    pub id: String,
    pub expected_revision: u64,
    /// m/s; 0 for still air.
    #[serde(default)]
    pub breeze_m_per_s: Option<f64>,
    #[serde(default)]
    pub breeze_from: Option<solidcraft_multiphysics::environment::BreezeFrom>,
    #[serde(default)]
    pub floor: Option<bool>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.model.dust`: dust in the air of a study, or remove it.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelDustInput {
    pub id: String,
    pub expected_revision: u64,
    #[serde(default)]
    pub concentration_mg_per_m3: Option<f64>,
    #[serde(default)]
    pub sizes: Option<Vec<solidcraft_multiphysics::environment::DustSize>>,
    #[serde(default)]
    pub density_kg_per_m3: Option<f64>,
    #[serde(default)]
    pub particles_per_size: Option<usize>,
    #[serde(default)]
    pub entry: Option<solidcraft_multiphysics::environment::DustEntry>,
    /// The box a body of the design bounds, shrunk by `inset_mm` on every side: the inside of an
    /// enclosure whose walls are that thick, as a `box` entry.
    #[serde(default)]
    pub inside_of: Option<String>,
    #[serde(default)]
    pub inset_mm: Option<f64>,
    #[serde(default)]
    pub max_time_s: Option<f64>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.model.ion_wind`: the corona wires and collectors of an ionic wind study, or
/// remove them.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelIonWindInput {
    pub id: String,
    pub expected_revision: u64,
    #[serde(default)]
    pub emitters: Option<Vec<solidcraft_multiphysics::ion_wind::ModelEmitter>>,
    #[serde(default)]
    pub collectors: Option<Vec<solidcraft_multiphysics::ion_wind::ModelCollector>>,
    #[serde(default)]
    pub relative_air_density: Option<f64>,
    #[serde(default)]
    pub surface_factor: Option<f64>,
    #[serde(default)]
    pub grounded_sides: Option<Vec<String>>,
    #[serde(default)]
    pub remove: bool,
}

/// A season for `multiphysics.model.climate seasons`.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ClimateSeason {
    pub name: String,
    pub low_c: f64,
    pub high_c: f64,
    pub dew_point_c: f64,
    pub dust_mg_per_m3: f64,
}

/// `multiphysics.model.climate`: the year of conditions a study works through, or remove it.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelClimateInput {
    pub id: String,
    pub expected_revision: u64,
    #[serde(default)]
    pub conditions: Option<Vec<solidcraft_multiphysics::environment::ClimateCondition>>,
    /// Seasons that make the conditions: each a night, morning, afternoon and evening.
    #[serde(default)]
    pub seasons: Option<Vec<ClimateSeason>>,
    #[serde(default)]
    pub humid_limit_pct: Option<f64>,
    /// The condition studies' time step, s (default 0.02).
    #[serde(default)]
    pub time_step_s: Option<f64>,
    /// The air time each condition study runs for, s (default 20).
    #[serde(default)]
    pub air_time_s: Option<f64>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.model.climate_studies`'s reply.
#[derive(Serialize, JsonSchema)]
pub struct ClimateStudiesReply {
    /// One per condition, in the climate's order.
    pub studies: Vec<String>,
    pub conditions: Vec<String>,
}

/// `multiphysics.result.climate`: the year added up from a study's condition studies.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ClimateResultInput {
    pub id: String,
    /// Run folders on disk for conditions whose study has no kept or finished run in this
    /// session: `{study, directory}` (cfd-solve's output folder).
    #[serde(default)]
    pub runs: Vec<ClimateRunFolder>,
    /// A new directory for `climate-parts.csv`, `climate-deposits.csv` and `climate.json`.
    #[serde(default)]
    pub directory: Option<String>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ClimateRunFolder {
    pub study: String,
    pub directory: String,
}

#[derive(Serialize, JsonSchema)]
pub struct ClimateResultReply {
    #[serde(flatten)]
    pub summary: solidcraft_multiphysics::environment::ClimateSummary,
    pub files: Vec<String>,
}

/// `multiphysics.model.fan`: a fan on a face of the model on the domain boundary, or remove it.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelFanInput {
    pub id: String,
    pub expected_revision: u64,
    #[serde(default)]
    pub name: Option<String>,
    #[serde(default)]
    pub face: Option<ModelFacePick>,
    /// `[volume flow m³/s, pressure rise Pa]` points, flow rising and pressure falling.
    #[serde(default)]
    pub curve: Option<Vec<[f64; 2]>>,
    /// The curve's pressure is total, not static.
    #[serde(default)]
    pub total_pressure: bool,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.model.adapt`: refine where a kept run's field changes most from cell to cell.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelAdapt {
    pub id: String,
    pub expected_revision: u64,
    pub run_id: String,
    /// The run's field file (default its last flow_*.vtu).
    #[serde(default)]
    pub artifact: Option<String>,
    /// The field (default the velocity).
    #[serde(default)]
    pub field: Option<String>,
    /// The share of cells with the largest jumps to refine, above 0 and at most 0.5 (default 0.1).
    #[serde(default)]
    pub fraction: Option<f64>,
    /// Most regions, 1 to 16 (default 4).
    #[serde(default)]
    pub regions: Option<usize>,
    /// Split cells by 2 to 4 (default 2).
    #[serde(default)]
    pub factor: Option<usize>,
    /// Remove the adaptive refinements instead.
    #[serde(default)]
    pub remove: bool,
}

/// What a solution-adaptive refinement found.
#[derive(Serialize, JsonSchema)]
pub struct ModelAdapted {
    pub run_id: String,
    pub artifact: String,
    pub field: String,
    pub cells: usize,
    pub flagged: usize,
    /// The refined boxes in CAD coordinates (mm), as `[low, high]`.
    pub regions_mm: Vec<[[f64; 3]; 2]>,
}

/// A face of the model, by its name or by a point on it (mm).
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelFacePick {
    pub body: String,
    #[serde(default)]
    pub face: Option<String>,
    #[serde(default)]
    pub point: Option<[f64; 3]>,
}

/// `multiphysics.model.condition`: put a condition on a face of the model, or remove one.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelCondition {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    #[serde(default)]
    pub face: Option<ModelFacePick>,
    #[serde(default)]
    pub role: Option<solidcraft_multiphysics::model::OpeningRole>,
    /// Remove the condition called `name` instead.
    #[serde(default)]
    pub remove: bool,
}

/// What building a model study's case gave.
#[derive(Serialize, JsonSchema)]
pub struct ModelReply {
    pub study: StudyView,
    pub link: solidcraft_multiphysics::model::ModelLink,
    /// The CAD point at the domain origin (mm).
    pub origin_mm: [f64; 3],
    /// Which domain face each condition lies on: `[condition, face]`.
    pub placed: Vec<(String, String)>,
    pub solid_fraction: f64,
    pub fluid_regions: usize,
    pub notes: Vec<String>,
    pub issues: Vec<String>,
    /// What `multiphysics.model.adapt` found, for its reply.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub adapted: Option<ModelAdapted>,
}

/// `multiphysics.model.status`: whether the case still matches the model.
#[derive(Serialize, JsonSchema)]
pub struct ModelStatus {
    pub id: String,
    /// The case was built from the model as it is now.
    pub current: bool,
    /// Why the case cannot be built now (a body or face is gone), if so.
    pub problem: Option<String>,
    pub link: solidcraft_multiphysics::model::ModelLink,
    /// The computational domain the case is built in, in CAD coordinates (mm): the bodies'
    /// exact box, plus the margin for an external study.
    pub domain_mm: Option<[[f64; 3]; 2]>,
    /// Where each condition's face is, for drawing it: in the order of `link.openings`.
    pub faces: Vec<ModelFaceMark>,
}

/// A point on a condition's face and the face's outward normal there (exact geometry).
#[derive(Serialize, JsonSchema)]
pub struct ModelFaceMark {
    pub name: String,
    pub point_mm: Option<[f64; 3]>,
    pub normal: Option<[f64; 3]>,
}

/// `multiphysics.model.leak`: a path through the fluid between two points of the model (mm).
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelLeak {
    pub id: String,
    /// A face, by a point on it (mm), on the side the path starts.
    pub from: ModelFacePick,
    pub to: ModelFacePick,
}

/// The fluid path between the two points, if fluid connects them.
#[derive(Serialize, JsonSchema)]
pub struct ModelLeakReply {
    pub connected: bool,
    /// Fluid cell centres along the shortest path, in CAD coordinates (mm).
    pub path_mm: Vec<[f64; 3]>,
}

/// `multiphysics.model.refine`: smaller cells around a body or a face of the model, or remove.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelRefine {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    #[serde(default)]
    pub body: Option<String>,
    #[serde(default)]
    pub face: Option<ModelFacePick>,
    /// Split cells by 2 to 4 (default 2).
    #[serde(default)]
    pub factor: Option<usize>,
    /// Cells of space around the target that are split too (default 1).
    #[serde(default)]
    pub margin_cells: Option<f64>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.model.goal`: a monitored quantity on the model, or remove one.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelGoalInput {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    #[serde(default)]
    pub kind: Option<solidcraft_multiphysics::model::ModelGoalKind>,
    #[serde(default)]
    pub face: Option<ModelFacePick>,
    #[serde(default)]
    pub point_mm: Option<[f64; 3]>,
    #[serde(default)]
    pub expression: Option<String>,
    /// The body of a body temperature goal.
    #[serde(default)]
    pub body: Option<String>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.model.heat`: heat transfer in a study of the model, on or off, and the fluid's
/// thermal settings.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelHeatSet {
    pub id: String,
    pub expected_revision: u64,
    #[serde(default)]
    pub enabled: Option<bool>,
    /// The temperature of the fluid flowing in, K.
    #[serde(default)]
    pub inflow_temperature_k: Option<f64>,
    #[serde(default)]
    pub fluid: Option<solidcraft_multiphysics::model::FluidHeat>,
    /// Natural convection: true (air under the design's gravity, Z up), settings of its own,
    /// or false to solve heat on the settled flow again.
    #[serde(default)]
    pub buoyancy: Option<BuoyancyInput>,
}

/// Natural convection on (air's defaults), off, or given.
#[derive(Deserialize, JsonSchema)]
#[serde(untagged)]
pub enum BuoyancyInput {
    On(bool),
    Given(solidcraft_multiphysics::model::ModelBuoyancy),
}

/// `multiphysics.model.material`: the material and power of bodies of the model, or remove.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelMaterial {
    pub id: String,
    pub expected_revision: u64,
    /// The bodies, by name (1 to 256).
    #[serde(default)]
    pub bodies: Vec<String>,
    /// Or a part selection: the material goes on the bodies it holds now.
    #[serde(default)]
    pub selection: Option<String>,
    /// W/(m·K); kept when a body already has a material and this is absent.
    #[serde(default)]
    pub conductivity_w_per_m_k: Option<f64>,
    /// Heat released evenly in each body, W.
    #[serde(default)]
    pub power_w: Option<f64>,
    #[serde(default)]
    pub density_kg_per_m3: Option<f64>,
    #[serde(default)]
    pub specific_heat_j_per_kg_k: Option<f64>,
    #[serde(default)]
    pub max_temperature_k: Option<f64>,
    /// Remove the bodies' materials instead (they conduct like the starter material).
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.model.light_heat`: the heat light or radio waves leave in the bodies, from an
/// optical or an antenna run.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelLightHeat {
    pub id: String,
    pub expected_revision: u64,
    /// The optical or antenna study of the same design.
    #[serde(default)]
    pub from: Option<String>,
    /// A kept run of it; absent: its latest.
    #[serde(default)]
    pub run_id: Option<String>,
    /// No heat from light any more.
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.model.heat_source`: heat released on a face of the model, or remove one.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelHeatSource {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    #[serde(default)]
    pub face: Option<ModelFacePick>,
    #[serde(default)]
    pub power_w: Option<f64>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.model.thermal_face`: a thermal condition on a face of the model on the domain
/// boundary, or remove one.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelThermalFace {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    #[serde(default)]
    pub face: Option<ModelFacePick>,
    #[serde(default)]
    pub condition: Option<solidcraft_multiphysics::model::ThermalFace>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.parts.tag`: tags and attributes on some of the design's parts.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PartsTag {
    /// The bodies, by name; or `selection`.
    #[serde(default)]
    pub bodies: Vec<String>,
    /// A part selection whose bodies, as the design is now, are changed.
    #[serde(default)]
    pub selection: Option<String>,
    #[serde(default)]
    pub add_tags: Vec<String>,
    #[serde(default)]
    pub remove_tags: Vec<String>,
    /// Attributes to set (a number or a text), or `null` to remove one.
    #[serde(default)]
    pub attributes: std::collections::BTreeMap<String, Option<solidcraft_multiphysics::parts::AttrValue>>,
}

/// `multiphysics.parts.selection`: add, replace or remove a named part selection.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PartsSelection {
    pub name: String,
    /// What it holds: saved bodies or a live query. Absent with `remove`.
    #[serde(default)]
    pub members: Option<solidcraft_multiphysics::parts::Members>,
    #[serde(default)]
    pub remove: bool,
}

/// One body of the design with what the registry records about it.
#[derive(Serialize, JsonSchema)]
pub struct PartView {
    pub body: String,
    pub tags: Vec<String>,
    pub attributes: std::collections::BTreeMap<String, solidcraft_multiphysics::parts::AttrValue>,
}

/// A selection and the bodies it holds now.
#[derive(Serialize, JsonSchema)]
pub struct PartSelectionView {
    pub selection: solidcraft_multiphysics::parts::PartSelection,
    pub bodies: Vec<String>,
    /// Bodies a saved selection names that the design no longer has.
    pub missing: Vec<String>,
    /// Why the selection cannot be worked out now, if so.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub problem: Option<String>,
}

/// `multiphysics.parts.list` and the reply of the commands that change parts.
#[derive(Serialize, JsonSchema)]
pub struct PartsReply {
    /// Every body of the design, in the design's order.
    pub parts: Vec<PartView>,
    pub selections: Vec<PartSelectionView>,
    /// Parts the registry records that the design no longer has.
    pub missing: Vec<String>,
}

/// `multiphysics.parts.table`: the component table of a study.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PartsTable {
    /// The study.
    pub id: String,
    /// The run the results come from; by default the latest run with a thermal report.
    #[serde(default)]
    pub run_id: Option<String>,
    /// Only the bodies of this part selection.
    #[serde(default)]
    pub selection: Option<String>,
    /// Show the design's bodies the study leaves out too.
    #[serde(default)]
    pub all_bodies: bool,
    /// Add the table as CSV to the reply.
    #[serde(default)]
    pub csv: bool,
}

#[derive(Serialize, JsonSchema)]
pub struct PartsTableReply {
    pub table: solidcraft_multiphysics::component_table::ComponentTable,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub csv: Option<String>,
}

/// `multiphysics.parts.select`: put some of the design's parts in its selection, the one the
/// tree, the component table and the 3-D view share.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PartsSelect {
    /// The bodies, by name; or `selection`. None (and no selection): the selection is cleared.
    #[serde(default)]
    pub bodies: Vec<String>,
    /// A part selection whose bodies, as the design is now, are selected.
    #[serde(default)]
    pub selection: Option<String>,
    /// Add to what is selected instead of replacing it.
    #[serde(default)]
    pub add: bool,
}

#[derive(Serialize, JsonSchema)]
pub struct PartsSelectReply {
    /// The bodies selected now, in the design's order.
    pub selected: Vec<String>,
    /// Bodies a saved selection names that the design no longer has.
    pub missing: Vec<String>,
}

/// `multiphysics.parts.ghost`: draw some parts see-through, letting clicks reach what is behind.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PartsGhost {
    /// The bodies, by name; or `selection`.
    #[serde(default)]
    pub bodies: Vec<String>,
    /// A part selection whose bodies, as the design is now, are changed.
    #[serde(default)]
    pub selection: Option<String>,
    /// False: draw them solid again.
    #[serde(default = "yes")]
    pub ghost: bool,
    /// Ghost only these, drawing every other part solid (with `ghost`); or, with no bodies or
    /// selection, draw every part solid.
    #[serde(default)]
    pub only: bool,
}

fn yes() -> bool {
    true
}

/// `multiphysics.parts.find`: the study's parts that meet every rule, on setup and results.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PartsFind {
    pub id: String,
    pub rules: Vec<solidcraft_multiphysics::find::FindRule>,
    /// The run results come from (default: the latest with a thermal report).
    #[serde(default)]
    pub run_id: Option<String>,
    /// Also look at the design's bodies the study leaves out.
    #[serde(default)]
    pub all_bodies: bool,
    /// Put what is found in the design's selection.
    #[serde(default)]
    pub select: bool,
}

#[derive(Serialize, JsonSchema)]
pub struct PartsFindReply {
    pub found: Vec<String>,
    /// The run the result rules read; none before a run with a thermal report.
    pub run: Option<String>,
}

/// `multiphysics.parts.group`: tag parts by the kind of part their reference designators name.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PartsGroup {
    /// The bodies, by name; or `selection`; neither: every body of the design.
    #[serde(default)]
    pub bodies: Vec<String>,
    /// A part selection whose bodies, as the design is now, are grouped.
    #[serde(default)]
    pub selection: Option<String>,
}

#[derive(Serialize, JsonSchema)]
pub struct PartsGroupReply {
    /// The parts tagged, each with its designator and the kind of part (its new tag).
    pub grouped: Vec<solidcraft_multiphysics::grouping::Grouped>,
    /// The parts whose names carry no designator of a known kind, left as they were.
    pub other: Vec<String>,
}

/// `multiphysics.parts.similar`: the parts shaped like one part.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PartsSimilar {
    /// The part the others are compared with.
    pub body: String,
    /// How far, in per cent of the larger, a volume or a side may differ (default 1, at most 50).
    #[serde(default)]
    pub tolerance_pct: Option<f64>,
    /// Put the similar parts in the design's selection.
    #[serde(default)]
    pub select: bool,
}

#[derive(Serialize, JsonSchema)]
pub struct PartsSimilarReply {
    /// The parts alike in volume and bounding box, `body` among them, in the design's order.
    pub similar: Vec<String>,
}

/// `multiphysics.parts.check`: a study of the model checked before it runs.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PartsCheck {
    pub id: String,
}

/// `multiphysics.parts.colour`: colour the design's parts by their setup in a study.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PartsColour {
    /// The study; not needed with `by: none`.
    #[serde(default)]
    pub id: Option<String>,
    pub by: solidcraft_multiphysics::setup_check::ColourBy,
    /// For verdicts: the run (default the latest with a thermal report).
    #[serde(default)]
    pub run_id: Option<String>,
}

#[derive(Serialize, JsonSchema)]
pub struct PartsGhostReply {
    /// The parts drawn see-through now, in the design's order.
    pub ghosted: Vec<String>,
}

// ---------------------------------------------------------------- antennas of the loaded model

/// `multiphysics.antenna.create`: an antenna study of the loaded model.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AntennaCreate {
    pub name: String,
    /// Bodies of the design; empty or absent means every body.
    #[serde(default)]
    pub bodies: Vec<String>,
    /// A part selection whose bodies the study uses; not with `bodies`.
    #[serde(default)]
    pub selection: Option<String>,
    #[serde(default)]
    pub start_hz: Option<f64>,
    #[serde(default)]
    pub stop_hz: Option<f64>,
    /// Air around the bodies on every side, mm; 0 (default): a quarter of the wavelength.
    #[serde(default)]
    pub margin_mm: f64,
}

/// `multiphysics.antenna.set`: the band, the run and the source's power of an antenna study.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AntennaSet {
    pub id: String,
    pub expected_revision: u64,
    #[serde(default)]
    pub start_hz: Option<f64>,
    #[serde(default)]
    pub stop_hz: Option<f64>,
    #[serde(default)]
    pub points: Option<usize>,
    #[serde(default)]
    pub cells_per_wavelength: Option<f64>,
    /// Metal thinner than this along an axis is a sheet, mm (0: by the wavelength).
    #[serde(default)]
    pub sheet_mm: Option<f64>,
    /// The run ends when the energy left is this many dB under its highest.
    #[serde(default)]
    pub settle_db: Option<f64>,
    /// Frequencies of the pattern, the field maps and the heat (replaces the list; empty: mid-band).
    #[serde(default)]
    pub field_hz: Option<Vec<f64>>,
    #[serde(default)]
    pub emission_points: Option<usize>,
    #[serde(default)]
    pub distance_m: Option<f64>,
    #[serde(default)]
    pub power_w: Option<f64>,
    #[serde(default)]
    pub margin_mm: Option<f64>,
}

/// `multiphysics.antenna.material`: what bodies are made of for radio waves.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AntennaMaterial {
    pub id: String,
    pub expected_revision: u64,
    pub bodies: Vec<String>,
    /// Absent: copper again.
    #[serde(default)]
    pub material: Option<solidcraft_multiphysics::antenna::RadioMaterial>,
}

/// `multiphysics.antenna.port`: add, change or remove a port.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AntennaPortInput {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    /// The gap's two ends, on two conductors, mm (needed for a new port).
    #[serde(default)]
    pub from_mm: Option<[f64; 3]>,
    #[serde(default)]
    pub to_mm: Option<[f64; 3]>,
    /// Its width along one other axis, mm (all 0: a single line).
    #[serde(default)]
    pub across_mm: Option<[f64; 3]>,
    #[serde(default)]
    pub resistance_ohm: Option<f64>,
    #[serde(default)]
    pub excited: Option<bool>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.antenna.lumped`: add, change or remove a resistor, coil or capacitor.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AntennaLumpedInput {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    /// Its two ends, on two conductors, mm (needed for a new one).
    #[serde(default)]
    pub from_mm: Option<[f64; 3]>,
    #[serde(default)]
    pub to_mm: Option<[f64; 3]>,
    /// Its width along one other axis, mm (all 0: a single line).
    #[serde(default)]
    pub across_mm: Option<[f64; 3]>,
    /// 0 takes a value out again.
    #[serde(default)]
    pub resistance_ohm: Option<f64>,
    #[serde(default)]
    pub inductance_h: Option<f64>,
    #[serde(default)]
    pub capacitance_f: Option<f64>,
    /// Side by side instead of one after the other.
    #[serde(default)]
    pub parallel: Option<bool>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.antenna.probe`: add, move or remove a field probe.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AntennaProbeInput {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    /// Where it is in the design, mm (needed unless removing).
    #[serde(default)]
    pub point_mm: Option<[f64; 3]>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.antenna.result`: what an antenna run found.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AntennaResultInput {
    pub id: String,
    /// A kept run of the study; absent: its latest.
    #[serde(default)]
    pub run_id: Option<String>,
}

#[derive(Serialize, JsonSchema)]
pub struct AntennaResultReply {
    pub id: String,
    pub run_id: String,
    pub result: solidcraft_multiphysics::antenna::AntennaResult,
    /// The scattering parameters as a Touchstone file's text, when the run wrote one.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub touchstone: Option<String>,
}

// ---------------------------------------------------------------- acoustics of the loaded model

fn acoustic_margin() -> f64 {
    100.0
}

fn external() -> solidcraft_multiphysics::model::Analysis {
    solidcraft_multiphysics::model::Analysis::External
}

/// `multiphysics.acoustics.create`: an acoustic study of the loaded model.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AcousticCreate {
    pub name: String,
    /// Around the bodies (default, with `margin_mm` of air) or inside them (an enclosure).
    #[serde(default = "external")]
    pub analysis: solidcraft_multiphysics::model::Analysis,
    /// Bodies of the design; empty or absent means every body.
    #[serde(default)]
    pub bodies: Vec<String>,
    /// A part selection whose bodies the study uses; not with `bodies`.
    #[serde(default)]
    pub selection: Option<String>,
    /// Air around the bodies on every side, mm (default 100).
    #[serde(default = "acoustic_margin")]
    pub margin_mm: f64,
    /// The side of a cubic cell, mm; absent: the longest side over 64, within 64³ cells.
    #[serde(default)]
    pub cell_mm: Option<f64>,
}

/// `multiphysics.acoustics.set`: the air, the run and the walls of an acoustic study.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AcousticSet {
    pub id: String,
    pub expected_revision: u64,
    #[serde(default)]
    pub sound_speed_m_per_s: Option<f64>,
    #[serde(default)]
    pub density_kg_per_m3: Option<f64>,
    #[serde(default)]
    pub duration_s: Option<f64>,
    #[serde(default)]
    pub analysis_start_s: Option<f64>,
    /// The fraction of sound energy the bodies' walls absorb, 0 (rigid) to 0.99.
    #[serde(default)]
    pub wall_absorption: Option<f64>,
    /// Absorption of single bodies by name (replaces the list); 0 to 0.99 each.
    #[serde(default)]
    pub body_absorption: Option<std::collections::BTreeMap<String, f64>>,
    /// Sides of the domain that are rigid walls (replaces the list): left, right, bottom, top,
    /// front, back.
    #[serde(default)]
    pub rigid_sides: Option<Vec<String>>,
    /// Frequencies the level maps are made at (replaces the list; empty: the sources' own).
    #[serde(default)]
    pub map_frequencies_hz: Option<Vec<f64>>,
    #[serde(default)]
    pub margin_mm: Option<f64>,
    /// The cell size, mm (0: automatic).
    #[serde(default)]
    pub cell_mm: Option<f64>,
}

/// `multiphysics.acoustics.source`: add, change or remove a sound source.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AcousticSourceInput {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    /// Where it is in the design, mm (needed for a new source).
    #[serde(default)]
    pub point_mm: Option<[f64; 3]>,
    /// Sound pressure level one metre away in free field, dB (default 90 for a new source).
    #[serde(default)]
    pub level_db: Option<f64>,
    /// Default for a new source: a 1 kHz tone.
    #[serde(default)]
    pub signal: Option<solidcraft_multiphysics::acoustics::SoundSignal>,
    #[serde(default)]
    pub delay_s: Option<f64>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.acoustics.microphone`: add, move or remove a microphone.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AcousticMicrophoneInput {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    /// Where it is in the design, mm (needed unless removing).
    #[serde(default)]
    pub point_mm: Option<[f64; 3]>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.acoustics.result`: what an acoustic run found.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AcousticResultInput {
    pub id: String,
    /// A kept run of the study; absent: its latest.
    #[serde(default)]
    pub run_id: Option<String>,
}

#[derive(Serialize, JsonSchema)]
pub struct AcousticResultReply {
    pub id: String,
    pub run_id: String,
    /// The design point at the domain's low corner, mm.
    pub origin_mm: [f64; 3],
    pub result: solidcraft_multiphysics::acoustics::AcousticResult,
}

/// `multiphysics.acoustics.wav`: a microphone's sound as a WAV file.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AcousticWavInput {
    pub id: String,
    #[serde(default)]
    pub run_id: Option<String>,
    pub microphone: String,
    /// The new file's path.
    pub path: String,
    /// The pressure at full scale, Pa; absent: the loudest sample at 90 % of full scale. Give
    /// the same value for several microphones to compare their loudness by ear.
    #[serde(default)]
    pub full_scale_pa: Option<f64>,
}

#[derive(Serialize, JsonSchema)]
pub struct AcousticWavReply {
    pub file: String,
    pub samples: usize,
    pub sample_rate_hz: f64,
    pub full_scale_pa: f64,
}

// ---------------------------------------------------------------- optics of the loaded model

/// `multiphysics.optics.create`: an optical study of the loaded model.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct OpticsCreate {
    pub name: String,
    /// Bodies of the design; empty or absent means every body.
    #[serde(default)]
    pub bodies: Vec<String>,
    /// A part selection whose bodies the study uses; not with `bodies`.
    #[serde(default)]
    pub selection: Option<String>,
}

/// `multiphysics.optics.set`: the run's settings and the light curtain's test objects.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct OpticsSet {
    pub id: String,
    pub expected_revision: u64,
    /// The surface of bodies without their own.
    #[serde(default)]
    pub default_surface: Option<solidcraft_multiphysics::optics::OpticalSurface>,
    /// Bodies standing for what a light curtain must detect (replaces the list).
    #[serde(default)]
    pub test_objects: Option<Vec<String>>,
    #[serde(default)]
    pub max_bounces: Option<usize>,
    /// Sample rays kept to draw, at most 2000.
    #[serde(default)]
    pub path_rays: Option<usize>,
    /// A receiver is blocked below this fraction of its clear-path power, between 0 and 1.
    #[serde(default)]
    pub switch_fraction: Option<f64>,
    #[serde(default)]
    pub seed: Option<u64>,
}

/// `multiphysics.optics.surface`: a body's own optical surface.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct OpticsSurfaceInput {
    pub id: String,
    pub expected_revision: u64,
    pub body: String,
    #[serde(default)]
    pub surface: Option<solidcraft_multiphysics::optics::OpticalSurface>,
    /// Back to the default surface.
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.optics.source`: add, change or remove a light source.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct OpticsSourceInput {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    /// Where it is in the design, mm (needed for a new source).
    #[serde(default)]
    pub point_mm: Option<[f64; 3]>,
    /// The way its beam points (needed for a new source).
    #[serde(default)]
    pub direction: Option<[f64; 3]>,
    /// Where the intensity is half the axis's, degrees (default 60: Lambertian).
    #[serde(default)]
    pub half_angle_deg: Option<f64>,
    /// Radiant power, W (default 1).
    #[serde(default)]
    pub power_w: Option<f64>,
    /// Rays it emits (default 100000).
    #[serde(default)]
    pub rays: Option<usize>,
    /// The emitting area's radius, mm (default 0: a point).
    #[serde(default)]
    pub radius_mm: Option<f64>,
    /// lm per W, for lux and candela; 0 clears it.
    #[serde(default)]
    pub luminous_efficacy_lm_per_w: Option<f64>,
    /// Sets how clear bodies with an Abbe number bend the light; 0 clears it.
    #[serde(default)]
    pub wavelength_nm: Option<f64>,
    /// Several colours instead of one wavelength, `[nm, relative power]`; an empty list clears it.
    #[serde(default)]
    pub spectrum: Option<Vec<[f64; 2]>>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.optics.receiver`: add, change or remove a receiver.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct OpticsReceiverInput {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    #[serde(default)]
    pub point_mm: Option<[f64; 3]>,
    /// The way it faces (needed for a new receiver).
    #[serde(default)]
    pub normal: Option<[f64; 3]>,
    /// Its sensitive disc's radius, mm (default 1).
    #[serde(default)]
    pub radius_mm: Option<f64>,
    /// Degrees (default 90).
    #[serde(default)]
    pub half_fov_deg: Option<f64>,
    /// The source whose beam it watches; an empty name clears it.
    #[serde(default)]
    pub paired_source: Option<String>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.optics.detector`: add, change or remove a detector plane.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct OpticsDetectorInput {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    #[serde(default)]
    pub center_mm: Option<[f64; 3]>,
    /// The side light is counted on faces this way (needed for a new plane).
    #[serde(default)]
    pub normal: Option<[f64; 3]>,
    /// The plane's height direction (default the design's z, or y for a plane facing z).
    #[serde(default)]
    pub up: Option<[f64; 3]>,
    #[serde(default)]
    pub width_mm: Option<f64>,
    #[serde(default)]
    pub height_mm: Option<f64>,
    /// Cells across and up (default 50 × 50; at most 65536 over all planes).
    #[serde(default)]
    pub cells: Option<[usize; 2]>,
    #[serde(default)]
    pub two_sided: Option<bool>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.optics.spectrometer`: add, change or remove a spectrum meter.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct OpticsSpectrometerInput {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    #[serde(default)]
    pub center_mm: Option<[f64; 3]>,
    /// The way it faces (needed for a new meter).
    #[serde(default)]
    pub normal: Option<[f64; 3]>,
    /// Measures at a point: its small round opening (default 1). Not with `size_mm`.
    #[serde(default)]
    pub radius_mm: Option<f64>,
    /// Measures over an area: its width and height.
    #[serde(default)]
    pub size_mm: Option<[f64; 2]>,
    /// An area's height direction (default the design's z, or y for one facing z).
    #[serde(default)]
    pub up: Option<[f64; 3]>,
    /// Degrees (default 90).
    #[serde(default)]
    pub half_fov_deg: Option<f64>,
    /// Default 380 to 780.
    #[serde(default)]
    pub range_nm: Option<[f64; 2]>,
    /// Steps of the range (default 80).
    #[serde(default)]
    pub bins: Option<usize>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.optics.camera`: add, change or remove a camera that takes a picture.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct OpticsCameraInput {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    /// Where it is (needed for a new camera).
    #[serde(default)]
    pub eye_mm: Option<[f64; 3]>,
    /// What it looks at (needed for a new camera).
    #[serde(default)]
    pub target_mm: Option<[f64; 3]>,
    /// Default the design's z.
    #[serde(default)]
    pub up: Option<[f64; 3]>,
    /// The picture's full angle from bottom to top, degrees (default 40).
    #[serde(default)]
    pub angle_deg: Option<f64>,
    /// Width and height (default 640 × 480; at most 1.5 million over all cameras).
    #[serde(default)]
    pub pixels: Option<[usize; 2]>,
    /// Rays for each pixel (default 16): more is less grainy and slower.
    #[serde(default)]
    pub samples: Option<usize>,
    /// Rays from the light sources that light the scene (default 400000).
    #[serde(default)]
    pub light_rays: Option<usize>,
    /// How far around a place its light is gathered; 0: a hundredth of the design.
    #[serde(default)]
    pub gather_mm: Option<f64>,
    /// The luminance shown white, cd/m²; 0: the picture's own bright parts.
    #[serde(default)]
    pub white_level: Option<f64>,
    /// Light added to show dark bodies' shapes, over white (default 0.08).
    #[serde(default)]
    pub fill_light: Option<f64>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.optics.room_light`: the light of the room around the design.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct OpticsRoomLightInput {
    pub id: String,
    pub expected_revision: u64,
    /// On any surface in the open, lux (default 500 for a new one).
    #[serde(default)]
    pub illuminance_lux: Option<f64>,
    /// lm per W of its light; 0 goes back to 300.
    #[serde(default)]
    pub luminous_efficacy_lm_per_w: Option<f64>,
    /// Its mean wavelength; 0 goes back to 550.
    #[serde(default)]
    pub wavelength_nm: Option<f64>,
    /// Rays sent back from each detector plane (default 1 000 000).
    #[serde(default)]
    pub rays: Option<usize>,
    /// Bodies that turn fast, such as a fan's rotor (replaces the list).
    #[serde(default)]
    pub spinning: Option<Vec<solidcraft_multiphysics::optics::ModelSpinning>>,
    /// No room light any more.
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.optics.opening`: add, change or remove an opening room light can get in by.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct OpticsOpeningInput {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    #[serde(default)]
    pub center_mm: Option<[f64; 3]>,
    /// Out of the box, towards the room (needed for a new opening).
    #[serde(default)]
    pub normal: Option<[f64; 3]>,
    /// Its height direction (default the design's z, or y for an opening facing z).
    #[serde(default)]
    pub up: Option<[f64; 3]>,
    #[serde(default)]
    pub width_mm: Option<f64>,
    #[serde(default)]
    pub height_mm: Option<f64>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.optics.result`: what an optical run found.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct OpticsResultInput {
    pub id: String,
    /// A kept run of the study; absent: its latest.
    #[serde(default)]
    pub run_id: Option<String>,
    /// Include the detector planes' grids.
    #[serde(default)]
    pub maps: bool,
    /// Include the sample rays.
    #[serde(default)]
    pub rays: bool,
    /// Include the cameras' pixels; without it `pictures` has their sizes only.
    #[serde(default)]
    pub pixels: bool,
}

#[derive(Serialize, JsonSchema)]
pub struct OpticsResultReply {
    pub id: String,
    pub run_id: String,
    pub result: solidcraft_multiphysics::optics::OpticsResult,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub maps: Vec<solidcraft_multiphysics::optics::DetectorMap>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub rays: Vec<solidcraft_multiphysics::optics::RayPath>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub pictures: Vec<solidcraft_multiphysics::optics::Picture>,
}

// ---------------------------------------------------------------- X-rays in a scintillator

/// `multiphysics.scintillator.create`: a study of a CT detector's crystal.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ScintillatorCreate {
    pub name: String,
    /// Absent: a 120 kV tube behind 200 mm of water on 1.4 mm of GOS.
    #[serde(default)]
    pub setup: Option<solidcraft_multiphysics::scintillator::Setup>,
}

/// `multiphysics.scintillator.set`: change parts of the setup; each given part replaces the old.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ScintillatorSet {
    pub id: String,
    pub expected_revision: u64,
    #[serde(default)]
    pub beam: Option<solidcraft_multiphysics::scintillator::Beam>,
    #[serde(default)]
    pub array: Option<solidcraft_multiphysics::scintillator::Array>,
    #[serde(default)]
    pub light: Option<solidcraft_multiphysics::scintillator::Light>,
    /// Room light on the detector's face; 0 lux takes it out.
    #[serde(default)]
    pub stray_light: Option<solidcraft_multiphysics::scintillator::StrayLight>,
    #[serde(default)]
    pub view_ms: Option<f64>,
    #[serde(default)]
    pub photons: Option<usize>,
    #[serde(default)]
    pub light_photons: Option<usize>,
    #[serde(default)]
    pub seed: Option<u64>,
}

/// `multiphysics.scintillator.room_light`: take the room light an optical run found.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ScintillatorRoomLight {
    pub id: String,
    pub expected_revision: u64,
    /// The optical study whose run followed the room's light.
    pub from: String,
    /// A kept run of it; absent: its latest.
    #[serde(default)]
    pub run_id: Option<String>,
    /// The detector plane over the crystals; not needed when the run has one only.
    #[serde(default)]
    pub detector: Option<String>,
    /// The plane's brightest cell instead of its mean.
    #[serde(default)]
    pub peak: bool,
    /// The part that gets through the cover over the crystal (default: as set, or 0.01).
    #[serde(default)]
    pub cover_transmittance: Option<f64>,
}

/// `multiphysics.scintillator.result`: what a run found.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ScintillatorResultInput {
    pub id: String,
    /// A kept run of the study; absent: its latest.
    #[serde(default)]
    pub run_id: Option<String>,
}

#[derive(Serialize, JsonSchema)]
pub struct ScintillatorResultReply {
    pub id: String,
    pub run_id: String,
    pub result: solidcraft_multiphysics::scintillator::ScintillatorResult,
}

// ---------------------------------------------------------------- magnets beside an X-ray tube

/// `multiphysics.xray_tube.create`: a study of electromagnets that steer an X-ray tube's beam.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TubeSteeringCreate {
    pub name: String,
    /// Absent: a 120 kV tube with one magnet opposite its window, tried from -2 to 2 A.
    #[serde(default)]
    pub setup: Option<solidcraft_multiphysics::tube_steering::Setup>,
}

/// `multiphysics.xray_tube.set`: the tube, the opening and the detector; each given part replaces
/// the old.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TubeSteeringSet {
    pub id: String,
    pub expected_revision: u64,
    /// Everything at once; the other parts given change it further.
    #[serde(default)]
    pub setup: Option<solidcraft_multiphysics::tube_steering::Setup>,
    #[serde(default)]
    pub tube: Option<solidcraft_multiphysics::tube_steering::Tube>,
    /// What the X-rays pass: the tube's window or a collimator.
    #[serde(default)]
    pub aperture: Option<solidcraft_multiphysics::tube_steering::Window>,
    #[serde(default)]
    pub detector: Option<solidcraft_multiphysics::tube_steering::Window>,
    /// An even field everywhere, T; all 0 takes it out.
    #[serde(default)]
    pub background_field_t: Option<[f64; 3]>,
    /// The time to change the current over, ms; 0 clears it.
    #[serde(default)]
    pub switch_ms: Option<f64>,
    #[serde(default)]
    pub electrons: Option<usize>,
}

/// `multiphysics.xray_tube.coil`: add, replace or remove an electromagnet.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TubeSteeringCoil {
    pub id: String,
    pub expected_revision: u64,
    /// The coil to replace or remove, or the new one's name.
    pub name: String,
    #[serde(default)]
    pub coil: Option<solidcraft_multiphysics::tube_steering::Coil>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.xray_tube.current`: one current, or the currents to try.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TubeSteeringCurrent {
    pub id: String,
    pub expected_revision: u64,
    /// With `current_a`; not needed when the study has one coil only.
    #[serde(default)]
    pub coil: Option<String>,
    /// The coil's current, A; takes a sweep out.
    #[serde(default)]
    pub current_a: Option<f64>,
    #[serde(default)]
    pub sweep: Option<solidcraft_multiphysics::tube_steering::Sweep>,
}

/// `multiphysics.xray_tube.result`: what a run found.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TubeSteeringResultInput {
    pub id: String,
    /// A kept run of the study; absent: its latest.
    #[serde(default)]
    pub run_id: Option<String>,
}

#[derive(Serialize, JsonSchema)]
pub struct TubeSteeringResultReply {
    pub id: String,
    pub run_id: String,
    pub result: solidcraft_multiphysics::tube_steering::SteeringResult,
}

// ---------------------------------------------------------------- heat in an X-ray tube's anode

/// `multiphysics.xray_anode.create`: a study of the heat in an X-ray tube's anode.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AnodeHeatCreate {
    pub name: String,
    /// Absent: a CT tube's turning anode with a scout and a helical scan, six times over.
    #[serde(default)]
    pub setup: Option<solidcraft_multiphysics::anode_heat::Setup>,
}

/// `multiphysics.xray_anode.set`: the study's settings; each given part replaces the old.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AnodeHeatSet {
    pub id: String,
    pub expected_revision: u64,
    /// Everything at once; the other parts given change it further.
    #[serde(default)]
    pub setup: Option<solidcraft_multiphysics::anode_heat::Setup>,
    #[serde(default)]
    pub anode: Option<solidcraft_multiphysics::anode_heat::Anode>,
    /// Width along the track and length as the beam shows it, metres.
    #[serde(default)]
    pub focal_spot_m: Option<[f64; 2]>,
    #[serde(default)]
    pub housing: Option<solidcraft_multiphysics::anode_heat::Housing>,
    /// Without a housing the anode radiates to the room.
    #[serde(default)]
    pub remove_housing: bool,
    #[serde(default)]
    pub ambient_c: Option<f64>,
    #[serde(default)]
    pub limits: Option<solidcraft_multiphysics::anode_heat::Limits>,
    /// How often the list of exposures is gone through.
    #[serde(default)]
    pub repeats: Option<usize>,
    #[serde(default)]
    pub cooldown_s: Option<f64>,
    #[serde(default)]
    pub backscatter_part: Option<f64>,
    /// The rating chart's times; an empty list leaves the chart out.
    #[serde(default)]
    pub rating_s: Option<Vec<f64>>,
}

/// `multiphysics.xray_anode.exposure`: add, replace or remove an exposure.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AnodeHeatExposure {
    pub id: String,
    pub expected_revision: u64,
    /// The exposure to replace or remove, or the new one's name.
    pub name: String,
    #[serde(default)]
    pub exposure: Option<solidcraft_multiphysics::anode_heat::Exposure>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.xray_anode.result`: what a run found.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AnodeHeatResultInput {
    pub id: String,
    /// A kept run of the study; absent: its latest.
    #[serde(default)]
    pub run_id: Option<String>,
}

#[derive(Serialize, JsonSchema)]
pub struct AnodeHeatResultReply {
    pub id: String,
    pub run_id: String,
    pub result: solidcraft_multiphysics::anode_heat::AnodeResult,
}

// ---------------------------------------------------------------- corroding contacts

/// `multiphysics.corrosion.create`: a study of films and corrosion on contacts and coatings.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CorrosionCreate {
    pub name: String,
    /// Absent: ten years of a slip ring, a plated connector pin and a copper terminal.
    #[serde(default)]
    pub setup: Option<solidcraft_multiphysics::contact_corrosion::Setup>,
}

/// `multiphysics.corrosion.set`: the study's settings; each given part replaces the old.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CorrosionSet {
    pub id: String,
    pub expected_revision: u64,
    /// Everything at once; the other parts given change it further.
    #[serde(default)]
    pub setup: Option<solidcraft_multiphysics::contact_corrosion::Setup>,
    #[serde(default)]
    pub years: Option<f64>,
    #[serde(default)]
    pub contact: Option<solidcraft_multiphysics::contact_corrosion::Contact>,
    #[serde(default)]
    pub remove_contact: bool,
    /// Something else in the air, with your own rates; an empty list clears them.
    #[serde(default)]
    pub other_vapours: Option<Vec<solidcraft_multiphysics::contact_corrosion::Vapour>>,
}

/// `multiphysics.corrosion.period`: add, replace or remove a period of air and use.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CorrosionPeriod {
    pub id: String,
    pub expected_revision: u64,
    /// The period to replace or remove, or the new one's name.
    pub name: String,
    #[serde(default)]
    pub period: Option<solidcraft_multiphysics::contact_corrosion::Period>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.corrosion.surface`: add, replace or remove a surface and its coatings.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CorrosionSurface {
    pub id: String,
    pub expected_revision: u64,
    /// The surface to replace or remove, or the new one's name.
    pub name: String,
    #[serde(default)]
    pub surface: Option<solidcraft_multiphysics::contact_corrosion::Surface>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.corrosion.result`: what a run found.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CorrosionResultInput {
    pub id: String,
    /// A kept run of the study; absent: its latest.
    #[serde(default)]
    pub run_id: Option<String>,
}

#[derive(Serialize, JsonSchema)]
pub struct CorrosionResultReply {
    pub id: String,
    pub run_id: String,
    pub result: solidcraft_multiphysics::contact_corrosion::CorrosionResult,
}

// ---------------------------------------------------------------- vibration of the loaded model

/// `multiphysics.vibration.create`: a vibration study of the loaded model.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VibrationCreate {
    pub name: String,
    /// Bodies of the design; empty or absent means every body.
    #[serde(default)]
    pub bodies: Vec<String>,
    /// A part selection whose bodies the study uses; not with `bodies`.
    #[serde(default)]
    pub selection: Option<String>,
}

/// `multiphysics.vibration.set`: the grid, the number of modes, the damping and the response.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VibrationSet {
    pub id: String,
    pub expected_revision: u64,
    /// The side of a cell, mm; 0: worked out from the bodies.
    #[serde(default)]
    pub cell_mm: Option<f64>,
    /// Resonances to find, 1 to 50.
    #[serde(default)]
    pub modes: Option<usize>,
    /// Damping of every mode as a fraction of critical.
    #[serde(default)]
    pub damping_ratio: Option<f64>,
    /// The response's highest frequency, Hz; 0: worked out from the modes.
    #[serde(default)]
    pub response_stop_hz: Option<f64>,
}

/// `multiphysics.vibration.material`: a body's material, or every other body's.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VibrationMaterialInput {
    pub id: String,
    pub expected_revision: u64,
    /// Absent: the material of bodies without their own.
    #[serde(default)]
    pub body: Option<String>,
    #[serde(default)]
    pub material: Option<solidcraft_multiphysics::vibration::ElasticMaterial>,
    /// Back to the default material.
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.vibration.support`: add, change or remove a support.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VibrationSupportInput {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    #[serde(default)]
    pub hold: Option<solidcraft_multiphysics::vibration::Hold>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.vibration.force`: add, change or remove a force that shakes the model.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VibrationForceInput {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    /// Where it acts in the design, mm (needed for a new force).
    #[serde(default)]
    pub point_mm: Option<[f64; 3]>,
    /// The way it pushes (needed for a new force).
    #[serde(default)]
    pub direction: Option<[f64; 3]>,
    /// N (default 1).
    #[serde(default)]
    pub amplitude_n: Option<f64>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.vibration.probe`: add, change or remove a measuring point.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VibrationProbeInput {
    pub id: String,
    pub expected_revision: u64,
    pub name: String,
    /// Where it is in the design, mm (needed for a new point).
    #[serde(default)]
    pub point_mm: Option<[f64; 3]>,
    /// Measure along this direction; zero or absent: the whole motion.
    #[serde(default)]
    pub direction: Option<[f64; 3]>,
    #[serde(default)]
    pub remove: bool,
}

/// `multiphysics.vibration.result`: what a vibration run found.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VibrationResultInput {
    pub id: String,
    /// A kept run of the study; absent: its latest.
    #[serde(default)]
    pub run_id: Option<String>,
    /// Include each measuring point's response against frequency.
    #[serde(default)]
    pub response: bool,
}

#[derive(Serialize, JsonSchema)]
pub struct VibrationResultReply {
    pub id: String,
    pub run_id: String,
    pub result: solidcraft_multiphysics::vibration::VibrationResult,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub response: Vec<solidcraft_multiphysics::vibration::Response>,
}

// ---------------------------------------------------------------- blowers and their studies

/// `multiphysics.blower.designs`: a blower and the changes tried on it.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BlowerDesigns {
    /// The fan the changes start from; numbers left out take the reference laptop blower's.
    #[serde(default)]
    pub design: solidcraft_multiphysics::blower::BlowerDesign,
}

/// One blower with what follows from its numbers.
#[derive(Serialize, JsonSchema)]
pub struct BlowerChecked {
    #[serde(flatten)]
    pub variant: solidcraft_multiphysics::blower::Variant,
    /// Why it cannot be built; empty when it can.
    pub fault: String,
    /// Width, depth and height, mm.
    pub size_mm: [f64; 3],
    /// Mass times its distance from the axis that the impeller would shake with, g·mm, and its mass, g
    /// (1.3 g/cm³ throughout).
    pub imbalance_g_mm: f64,
    pub impeller_g: f64,
    /// Stress at a blade's root at 4000 rpm with 125 Pa on the blade, MPa.
    pub blade_stress_mpa: f64,
    /// Open inlets together and outlet, mm².
    pub inlet_mm2: f64,
    pub outlet_mm2: f64,
}

#[derive(Serialize, JsonSchema)]
pub struct BlowerDesignsReply {
    pub designs: Vec<BlowerChecked>,
}

/// `multiphysics.blower.build`: a blower as bodies of the model.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BlowerBuild {
    #[serde(default)]
    pub design: solidcraft_multiphysics::blower::BlowerDesign,
    /// Plates over the openings.
    #[serde(default)]
    pub blockage: solidcraft_multiphysics::blower::Blockage,
}

#[derive(Serialize, JsonSchema)]
pub struct BlowerBuilt {
    pub commands: usize,
    pub bodies: Vec<String>,
}

/// `multiphysics.blower.study.create`: a study in a new folder.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BlowerStudyCreate {
    pub directory: String,
    pub name: String,
    /// The fans compared, the original first; absent: the reference blower and every change to it.
    #[serde(default)]
    pub variants: Vec<solidcraft_multiphysics::blower::Variant>,
}

/// `multiphysics.blower.study.status` and others that need only the folder.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BlowerStudyFolder {
    pub directory: String,
}

/// `multiphysics.blower.study.fan`: add a fan to a study.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BlowerStudyFan {
    pub directory: String,
    pub variant: solidcraft_multiphysics::blower::Variant,
}

/// `multiphysics.blower.study.add`: a matrix of runs.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BlowerStudyAdd {
    pub directory: String,
    #[serde(default)]
    pub matrix: solidcraft_multiphysics::blower_study::Matrix,
    #[serde(default)]
    pub settings: solidcraft_multiphysics::blower_study::RunSettings,
}

#[derive(Serialize, JsonSchema)]
pub struct BlowerStudyReply {
    pub directory: String,
    pub plan: solidcraft_multiphysics::blower_study::Plan,
    pub running: bool,
    pub runs: Vec<solidcraft_io::blower_study::RunStatus>,
    /// Cell updates left to do.
    pub work_left: f64,
}

#[derive(Serialize, JsonSchema)]
pub struct BlowerStudyAdded {
    pub added: Vec<String>,
    /// Cell updates the new runs take.
    pub work: f64,
}

/// `multiphysics.blower.study.results`: the finished runs held against each other.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BlowerStudyResults {
    pub directory: String,
    /// Noise rises with this many times ten decibels per decade of speed (default 5).
    #[serde(default)]
    pub noise_exponent: Option<f64>,
}

#[derive(Serialize, JsonSchema)]
pub struct BlowerStudyResultsReply {
    /// The runs' names, one for each row.
    pub runs: Vec<String>,
    pub rows: Vec<solidcraft_multiphysics::blower_study::Row>,
    pub ranked: Vec<solidcraft_multiphysics::blower_study::Ranked>,
    /// Rows no other row beats in noise, flow and power at once.
    pub pareto: Vec<usize>,
}

/// `multiphysics.blower.study.export`: the results as files in a new folder.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BlowerStudyExport {
    pub directory: String,
    /// The new folder.
    pub to: String,
    #[serde(default)]
    pub noise_exponent: Option<f64>,
}

/// `multiphysics.blower.study.spectrum`: the noise of a finished run at one microphone.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BlowerStudySpectrum {
    pub directory: String,
    pub run: String,
    pub microphone: String,
}

#[derive(Serialize, JsonSchema)]
pub struct BlowerSpectrumReply {
    /// Frequency (Hz) and level (dB) up to what the run's grid carries.
    pub points: Vec<[f64; 2]>,
    /// The same as third-octave bands.
    pub bands: Vec<[f64; 2]>,
}

/// `multiphysics.blower.study.field`: a layer of a finished run's field.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BlowerStudyField {
    pub directory: String,
    pub run: String,
    pub field: String,
    /// Share of the domain's height, 0 to 1; 0.5 lies in the blades.
    pub height: f64,
}
