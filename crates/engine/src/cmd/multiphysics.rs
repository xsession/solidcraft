//! Independent study authoring and asynchronous numerical work. No exact CAD geometry changes.
use super::CommandSpec;
use crate::schema::multiphysics::*;
use crate::schema::{TypedContract, output_schema_for};
use crate::{EngineError, Result, Session, multiphysics_jobs::JobSnapshot, params::bad};
use serde::{Serialize, de::DeserializeOwned};
use serde_json::Value;
use solidcraft_multiphysics::{Study, catalog as solver_catalog, preflight, templates};
use std::sync::Arc;

#[path = "multiphysics_acoustics.rs"]
mod acoustics;
#[path = "multiphysics_antenna.rs"]
mod antenna;
#[path = "multiphysics_blower.rs"]
mod blower;
#[path = "multiphysics_model.rs"]
mod model;
#[path = "multiphysics_optics.rs"]
mod optics;
#[path = "multiphysics_parts.rs"]
mod parts;
#[path = "multiphysics_scintillator.rs"]
mod scintillator;
#[path = "multiphysics_anode_heat.rs"]
mod anode_heat;
#[path = "multiphysics_corrosion.rs"]
mod corrosion;
#[path = "multiphysics_tube_steering.rs"]
mod tube_steering;
#[path = "multiphysics_vibration.rs"]
mod vibration;

pub static COMMANDS: &[CommandSpec] = &[
 CommandSpec::new("multiphysics.case.feature.prepare", "Prepare Multiphysics Feature", crate::checked!("multiphysics.case.feature.prepare", prepare_feature))
 .doc_only().noundo().icon("settings").contract(&TypedContract::<FeaturePrepare>::new()).output(output_schema_for::<solidcraft_multiphysics::authoring::PreparedFeature>)
 .params("case, kind: fan|porous|solid_material|goal|global_goal|point_goal|volume_goal|equation_goal|contact_resistance|two_resistor|heat_pipe|thermoelectric_cooler, name (new porous/goal/cooler identifier or existing thermal solid; reserved for singleton fan), replace_fan_patch_conditions?: false. Returns an unapplied reviewable candidate; no document mutation or solver run."),
    CommandSpec::new("multiphysics.case.component.import", "Add Components to Multiphysics Case", crate::checked!("multiphysics.case.component.import", import_components))
        .doc_only().noundo().icon("import").contract(&TypedContract::<ComponentImport>::new()).output(output_schema_for::<solidcraft_multiphysics::case_scene::Imported>)
        .params("case: collocated_flow3d case; bodies: model body names (empty: all); quality?: standard|fine|finest; options: {representation: auto|obstacle|surface, origin_mm?, fit_domain, margin_mm, cell_mm?, replace_parts}. Tessellates the bodies (mm) into grid blocks or surface bodies. Returns an unapplied candidate and the CAD origin used; no document mutation."),
    CommandSpec::new("multiphysics.cad.bodies", "List Bodies for Multiphysics", crate::checked!("multiphysics.cad.bodies", cad_bodies))
        .doc_only().noundo().icon("list").contract(&TypedContract::<Empty>::new()).output(output_schema_for::<CadBodies>)
        .params("No parameters. Names of the current model's bodies, as multiphysics.case.component.import takes them."),
    CommandSpec::new("multiphysics.fans.list", "List Database Fans", crate::checked!("multiphysics.fans.list", fans_list))
        .doc_only().noundo().icon("spun").contract(&TypedContract::<FanList>::new()).output(output_schema_for::<FanListReply>)
        .params("id?: one fan's id; rpm?: also give each curve at this speed by the fan laws (100 to 20000). The engineering database's fans: size, rated speed and pressure-flow curve (m³/s, Pa). Representative curves of their kind, not a maker's data."),
    CommandSpec::new("multiphysics.surface.inspect", "Inspect Multiphysics Surface", crate::checked!("multiphysics.surface.inspect", inspect_surface))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<SurfaceInput>::new()).output(output_schema_for::<solidcraft_multiphysics::mesh_diagnostics::SurfaceReport>)
        .params("mesh: bounded indexed triangle surface. Reports index connectivity only; does not establish watertight geometry or solver readiness."),
    CommandSpec::new("multiphysics.catalog", "Multiphysics Catalogue", crate::checked!("multiphysics.catalog", catalog))
        .doc_only().noundo().icon("list").contract(&TypedContract::<Empty>::new()).output(output_schema_for::<CatalogReply>)
        .params("No parameters. Original 34-profile inventory, 65 bounded Rust case templates and separate host status. Inventory is not execution qualification."),
    CommandSpec::new("multiphysics.study.list", "List Multiphysics Studies", crate::checked!("multiphysics.study.list", list))
        .doc_only().noundo().icon("list").contract(&TypedContract::<Empty>::new()).output(output_schema_for::<ProjectReply>)
        .params("No parameters. Document-owned study and run summaries with case hashes; case payloads, manifests and artifact bytes are omitted."),
    CommandSpec::new("multiphysics.study.create", "Create Multiphysics Study", crate::checked!("multiphysics.study.create", create))
        .doc_only().icon("new").contract(&TypedContract::<Create>::new()).output(output_schema_for::<StudyReply>)
        .params("template: known case id; name: nonblank name; case?: reviewed template-compatible candidate. Creates one saved study atomically in one undo step without CAD-to-mesh conversion or execution."),
    CommandSpec::new("multiphysics.study.update", "Apply Multiphysics Study", crate::checked!("multiphysics.study.update", update))
        .doc_only().icon("settings").contract(&TypedContract::<Update>::new()).output(output_schema_for::<StudyReply>)
        .params("id, expected_revision, name, question, case: bounded JSON object. Atomic Apply; detailed solver schema and physical prerequisites are checked at execution."),
    CommandSpec::new("multiphysics.study.sweep", "Sweep Multiphysics Study", crate::checked!("multiphysics.study.sweep", sweep))
        .doc_only().icon("new").contract(&TypedContract::<Sweep>::new()).output(output_schema_for::<SweepReply>)
        .params("id: source study; pointer: JSON pointer to an existing scalar in its case (not /solver); values: 1..16 values of the same type. Creates one checked study per value in one undo step; nothing runs."),
    CommandSpec::new("multiphysics.study.clone", "Clone Multiphysics Study", crate::checked!("multiphysics.study.clone", clone_study))
        .doc_only().icon("copy").contract(&TypedContract::<CloneStudy>::new()).output(output_schema_for::<CloneReply>)
        .params("id: source study; name: optional (default: \"<name> (copy)\"). Copies the committed case, question and setup into a new study in one undo step; retained runs stay with the source."),
    CommandSpec::new("multiphysics.wizard.enclosure", "Multiphysics Enclosure Wizard", crate::checked!("multiphysics.wizard.enclosure", wizard))
        .doc_only().icon("new").contract(&TypedContract::<Wizard>::new()).output(output_schema_for::<WizardReply>)
        .params("name, question, spec: enclosure size (mm), cooling, ambient (°C), wall convection, components (mm, W) and mesh level 1..5. Creates one study and reports every automatic choice; nothing runs."),
    CommandSpec::new("multiphysics.study.remove", "Remove Multiphysics Study", crate::checked!("multiphysics.study.remove", remove))
        .doc_only().icon("delete").contract(&TypedContract::<StudyId>::new()).output(output_schema_for::<Removed>)
        .params("id. Removes authored study in one undo step. External jobs are retained separately."),
    CommandSpec::new("multiphysics.preflight", "Check Multiphysics Study", crate::checked!("multiphysics.preflight", check))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<StudyId>::new()).output(output_schema_for::<PreflightReply>)
        .params("id. Bounded structural check and separate worker status; not numerical or physical validation."),
    CommandSpec::new("multiphysics.run.start", "Run Multiphysics Case", crate::checked!("multiphysics.run.start", start))
        .doc_only().noundo().icon("play").contract(&TypedContract::<StudyId>::new()).output(output_schema_for::<JobSnapshot>)
        .params("id: committed study. Freezes revision and original input hash; starts injected asynchronous native companion. Refuses missing host and scratch sessions."),
    CommandSpec::new("multiphysics.run.status", "Multiphysics Run Status", crate::checked!("multiphysics.run.status", status))
        .doc_only().noundo().icon("list").contract(&TypedContract::<Empty>::new()).output(output_schema_for::<JobsReply>)
        .params("No parameters. Polls up to eight recent jobs; dataset bytes omitted to keep status replies bounded. Native UI reads shared admitted evidence."),
    CommandSpec::new("multiphysics.run.cancel", "Cancel Multiphysics Run", crate::checked!("multiphysics.run.cancel", cancel))
        .doc_only().noundo().icon("stop").contract(&TypedContract::<JobId>::new()).output(output_schema_for::<JobSnapshot>)
        .params("job_id. Cancelling persists until worker acknowledgement. Late completion after cancellation is discarded."),
    CommandSpec::new("multiphysics.run.keep", "Keep Multiphysics Result", crate::checked!("multiphysics.run.keep", keep))
        .doc_only().icon("save").contract(&TypedContract::<JobId>::new()).output(output_schema_for::<StudyReply>)
        .params("job_id: completed current job. Rechecks document, revision, original case and artifacts; retains portable evidence in one undo step."),
    CommandSpec::new("multiphysics.case.export", "Export Multiphysics Case", crate::checked!("multiphysics.case.export", export_case))
        .doc_only().noundo().icon("export").contract(&TypedContract::<ExportCase>::new()).output(output_schema_for::<Exported>)
        .params("id, path: new filename. Writes committed numerical case through atomic no-replace writer."),
    CommandSpec::new("multiphysics.result.export", "Export Multiphysics Results", crate::checked!("multiphysics.result.export", export_result))
        .doc_only().noundo().icon("export").contract(&TypedContract::<ExportResult>::new()).output(output_schema_for::<Exported>)
        .params("id, run_id, directory: new directory. Original VTU/PVD/CSV/JSON/S2P, case and manifest for ParaView; associations unchanged, no invented .pvsm or units."),
    CommandSpec::new("multiphysics.result.compare", "Compare Two Runs", crate::checked!("multiphysics.result.compare", compare_runs))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<CompareRuns>::new()).output(output_schema_for::<CompareReply>)
        .params("first, second: {id (a study of the model), run_id? (default its latest run with a thermal report)}: two runs of one study (operating points) or of two studies (design variants, such as a clone or a sweep's points); csv? (add the comparison as CSV). Each part of either study, matched by name: its highest temperature in both runs (°C), the change (K), both margins and verdicts, and whether the verdict got worse or better; the largest rise first. Counts of parts warmer, cooler, worse and better (changes under 0.05 K count as none), and the change in total power. Changes nothing."),
    CommandSpec::new("multiphysics.result.convergence", "Mesh Study Convergence", crate::checked!("multiphysics.result.convergence", convergence))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<Convergence>::new()).output(output_schema_for::<ConvergenceReply>)
        .params("fine, medium, coarse: {id (a study of the model), run_id? (default its latest run with a thermal report)}: the same study on three grids, finest first (multiphysics.model.mesh_study makes the two coarser ones). Per part all three report: its highest temperature's rise above the inflow on each grid, the observed order of accuracy, the extrapolated grid-independent value and the fine grid's convergence index (GCI, % of the fine value; Celik et al. 2008), and whether the grids converge monotonically, oscillate, have converged or are not settling yet. Notes a size ratio under 1.3 between neighbouring grids. Changes nothing."),
    CommandSpec::new("multiphysics.module.capture", "Keep Component Setup as Module", crate::checked!("multiphysics.module.capture", model::module_capture))
        .doc_only().icon("save").contract(&TypedContract::<ModuleCapture>::new()).output(output_schema_for::<ModuleReply>)
        .params("id (a study of the model), component (a component definition's name), name? (default \"<component> setup\"; replaces one of the same name), placement? (its occurrences' names joined by /; default the first). Keeps what the study and the part registry give that placement's bodies (material, power, limit, tags, attributes, a highest-temperature goal) and the heat sources on its faces, by the component's own body names, as a module of the design. One undo step."),
    CommandSpec::new("multiphysics.module.apply", "Apply Module to Every Copy", crate::checked!("multiphysics.module.apply", model::module_apply))
        .doc_only().icon("copy").contract(&TypedContract::<ModuleApply>::new()).output(output_schema_for::<ModuleApplied>)
        .params("id, expected_revision, module (name). Gives the module's setup to every placement of its component in the study: materials, tags, attributes, goals and face heat sources, replacing those of the same body or name, so applying twice changes nothing more. Lists bodies a placement does not have. Builds the case again in one undo step."),
    CommandSpec::new("multiphysics.module.list", "List Modules", crate::checked!("multiphysics.module.list", model::module_list))
        .doc_only().noundo().icon("list").contract(&TypedContract::<Empty>::new()).output(output_schema_for::<ModulesReply>)
        .params("No parameters. The design's modules. Changes nothing."),
    CommandSpec::new("multiphysics.module.remove", "Remove Module", crate::checked!("multiphysics.module.remove", model::module_remove))
        .doc_only().icon("delete").contract(&TypedContract::<ModuleName>::new()).output(output_schema_for::<ModulesReply>)
        .params("module (name). Drops it from the design in one undo step; studies it was applied to keep their setup."),
    CommandSpec::new("multiphysics.module.export", "Export Module", crate::checked!("multiphysics.module.export", model::module_export))
        .doc_only().noundo().icon("export").contract(&TypedContract::<ModuleFile>::new()).output(output_schema_for::<Exported>)
        .params("module (name), path (a new .json file): writes the module (solidcraft-multiphysics-module/1) for another design to import. Never overwrites."),
    CommandSpec::new("multiphysics.module.import", "Import Module", crate::checked!("multiphysics.module.import", model::module_import))
        .doc_only().icon("import").contract(&TypedContract::<ModuleFile>::new()).output(output_schema_for::<ModuleReply>)
        .params("path (a module file), module? (a name to keep it under). Checks and keeps it in the design, replacing one of the same name, in one undo step; apply it to a study with multiphysics.module.apply."),
    CommandSpec::new("multiphysics.view.save", "Save Multiphysics Result View", crate::checked!("multiphysics.view.save", view_save))
        .doc_only().icon("camera").contract(&TypedContract::<ViewSave>::new()).output(output_schema_for::<ViewsReply>)
        .params("id (a study); view: {name, camera? {target [mm], yaw, pitch, distance, fov?, roll?} (none: the camera stays where it is when applied), colour_by?: none|material|power|tag|verdict, ghosted?: [body names], plot?: {field (name in the run's field file), axis: 0|1|2, anchor?: layer|part|maximum, layer?, part?, vectors?}, surfaces?, scale?: {map, reversed?, bands?, mark_out_of_range?}, range?: auto|locked|percentile|symmetric, locked_range?: [low, high]}; ghosted_now? (take the parts ghosted now). Keeps the view in the study by name, replacing one of the same name; at most 64. One undo step; runs do not go stale."),
    CommandSpec::new("multiphysics.view.apply", "Apply Multiphysics Result View", crate::checked!("multiphysics.view.apply", view_apply))
        .doc_only().noundo().icon("camera").contract(&TypedContract::<ViewName>::new()).output(output_schema_for::<ViewApplied>)
        .params("id, name. Moves the camera to the view's, ghosts exactly its parts (those the design still has; the rest are listed as missing) and colours the parts by its colour_by from the study's latest run; returns the view so the host sets its cut plot, colour scale and range. View state: not saved, not an undo step."),
    CommandSpec::new("multiphysics.view.list", "List Multiphysics Result Views", crate::checked!("multiphysics.view.list", view_list))
        .doc_only().noundo().icon("list").contract(&TypedContract::<StudyId>::new()).output(output_schema_for::<ViewsReply>)
        .params("id. The study's saved result views. Changes nothing."),
    CommandSpec::new("multiphysics.view.remove", "Remove Multiphysics Result View", crate::checked!("multiphysics.view.remove", view_remove))
        .doc_only().icon("delete").contract(&TypedContract::<ViewName>::new()).output(output_schema_for::<ViewsReply>)
        .params("id, name. Drops the study's view of that name in one undo step."),
    CommandSpec::new("multiphysics.result.report", "Batch Report over Runs", crate::checked!("multiphysics.result.report", report_runs))
        .doc_only().noundo().icon("export").contract(&TypedContract::<ReportRuns>::new()).output(output_schema_for::<ReportReply>)
        .params("id (a study of the model); run_ids? (default every run with a thermal report, oldest first; at most 64); directory? (a new directory: writes report.csv, every part's numbers per run, and report.html, a self-contained page of the runs' summary and each part's highest temperature per run, and run-N.png, each run's parts by verdict, when a picture renderer is installed); inline? (also return the texts). Give directory or inline. A summary per run: total power, hottest part, least margin, pass/warn/fail counts."),
    CommandSpec::new("multiphysics.result.inspect", "Inspect Multiphysics Result", crate::checked!("multiphysics.result.inspect", inspect_result))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<InspectResult>::new()).output(output_schema_for::<ResultInspection>)
        .params("id, run_id, artifact: one retained ASCII VTU/PVD file. Returns bounded geometry, field or collection metadata, without dataset bytes or inferred units."),
    CommandSpec::new("multiphysics.result.query", "Query Multiphysics Result", crate::checked!("multiphysics.result.query", query_result))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<solidcraft_multiphysics::results::QueryRequest>::new()).output(output_schema_for::<solidcraft_multiphysics::results::QueryResponse>)
        .params("id, run_id, query: {kind: probe|min_max|line|integrate|compare|goals|components, ...}. Probes interpolate inside cells and report the nearest cell outside; line samples outside the mesh have no value; integrals are measure weighted; compare needs identical meshes. Every answer carries the run's case hash and a stale flag."),
    CommandSpec::new("multiphysics.parts.group", "Group Parts by Designator", crate::checked!("multiphysics.parts.group", parts::group))
        .doc_only().icon("settings").contract(&TypedContract::<PartsGroup>::new()).output(output_schema_for::<PartsGroupReply>)
        .params("bodies (names) or selection (a part selection's bodies as they are now); neither: every body. A part named by a reference designator (U12, C3, R10_1: one to three letters, one to five digits) gets the kind its letters name as a tag (U, IC: ic; C: capacitor; R: resistor; L: inductor; D: diode; Q: transistor; J, P: connector; Y: crystal; F: fuse; T: transformer; K: relay; SW: switch; LED: led; TP: test_point; FB: ferrite_bead; BT: battery) and its designator as the attribute designator. Other parts are left as they are. One undo step."),
    CommandSpec::new("multiphysics.parts.list", "List Parts and Selections", crate::checked!("multiphysics.parts.list", parts::list))
        .doc_only().noundo().icon("list").contract(&TypedContract::<Empty>::new()).output(output_schema_for::<PartsReply>)
        .params("No parameters. Every body of the design with its tags and attributes, every part selection with the bodies it holds now, and recorded parts the design no longer has."),
    CommandSpec::new("multiphysics.parts.similar", "Find Similar Parts", crate::checked!("multiphysics.parts.similar", parts::similar))
        .noundo().icon("inspect").contract(&TypedContract::<PartsSimilar>::new()).output(output_schema_for::<PartsSimilarReply>)
        .params("body (a part); tolerance_pct? (default 1, at most 50); select? (put them in the design's selection). The parts whose exact volume and bounding-box sides (in any order, so a part turned a quarter turn about an axis counts) each differ from the body's by at most the tolerance, the body among them. Mesh bodies have no exact geometry and are never similar. Not an undo step."),
    CommandSpec::new("multiphysics.parts.table", "Component Table", crate::checked!("multiphysics.parts.table", parts::table))
        .doc_only().noundo().icon("list").contract(&TypedContract::<PartsTable>::new()).output(output_schema_for::<PartsTableReply>)
        .params("id (a study); run_id? (default: the latest run with a thermal report); selection? (only its bodies); all_bodies? (also the design's bodies the study leaves out); csv? (add the table as CSV). One row per body: tags, attributes, conductivity, power (in the body and on its faces), limit, the run's temperatures, margin and pass/warn/fail, with the study's total power and the part with the least margin."),
    CommandSpec::new("multiphysics.parts.tag", "Tag Parts", crate::checked!("multiphysics.parts.tag", parts::tag))
        .doc_only().icon("settings").contract(&TypedContract::<PartsTag>::new()).output(output_schema_for::<PartsReply>)
        .params("bodies (names) or selection (a part selection's bodies as they are now); add_tags?, remove_tags? (single words); attributes? {name: number | text | null (remove)}. volume_mm3 and size_mm are measured and cannot be set. One undo step."),
    CommandSpec::new("multiphysics.parts.check", "Check Study Setup", crate::checked!("multiphysics.parts.check", parts::check))
        .noundo().icon("inspect").contract(&TypedContract::<PartsCheck>::new()).output(output_schema_for::<solidcraft_multiphysics::setup_check::Checklist>)
        .params("id (a study of the model). One line per check (built, fluid, thin_parts, overlap, openings, materials, limits, power, goals) with ok|warn|error, a count, a message and the parts it is about; the fluid lines are the fluid volume check of the built case. Changes nothing."),
    CommandSpec::new("multiphysics.parts.colour", "Colour Parts by Setup", crate::checked!("multiphysics.parts.colour", parts::colour))
        .noundo().icon("appearance").contract(&TypedContract::<PartsColour>::new()).output(output_schema_for::<solidcraft_multiphysics::setup_check::Colouring>)
        .params("by: material (unassigned parts stand out) | power (on a colour map) | tag (first tag) | verdict (the run's pass/warn/fail) | none (their own looks again); id (the study; not with none); run_id? (for verdict). Draws the design's parts in swatches the app colours from its theme, with a legend. View state: not saved, not an undo step."),
    CommandSpec::new("multiphysics.parts.find", "Find Parts", crate::checked!("multiphysics.parts.find", parts::find))
        .noundo().icon("inspect").contract(&TypedContract::<PartsFind>::new()).output(output_schema_for::<PartsFindReply>)
        .params("id (a study); rules: 1 to 16, each a part rule ({rule: tag|not_tag, tag} | {rule: name, pattern} | {rule: attribute, key, compare, value?} | {rule: in_selection, name}) or a result rule ({rule: result, quantity: power_w|limit_c|max_temperature_c|mean_temperature_c|margin_k, compare: eq|ne|lt|le|gt|ge, value} | {rule: verdict, status: pass|warn|fail|no_limit}); a part is found when it meets every rule. run_id? (default the latest with a thermal report); all_bodies?; select? (put them in the design's selection). Not an undo step."),
    CommandSpec::new("multiphysics.parts.ghost", "Ghost Parts", crate::checked!("multiphysics.parts.ghost", parts::ghost))
        .noundo().icon("eye").contract(&TypedContract::<PartsGhost>::new()).output(output_schema_for::<PartsGhostReply>)
        .params("bodies (names) or selection (a part selection's bodies as they are now); ghost?: true (false: solid again); only?: false (true: every other part solid; with no bodies or selection, every part solid). Ghosted parts are drawn see-through and clicks reach what is behind them. View state: not saved, not an undo step."),
    CommandSpec::new("multiphysics.parts.select", "Select Parts", crate::checked!("multiphysics.parts.select", parts::select))
        .noundo().icon("select").contract(&TypedContract::<PartsSelect>::new()).output(output_schema_for::<PartsSelectReply>)
        .params("bodies (names) or selection (a part selection's bodies as they are now; none: clear); add?: false (add to what is selected). Sets the design's selection, the one the Multiphysics tree, the component table and the 3-D view share; hide or isolate it with browser.visibility. Not an undo step."),
    CommandSpec::new("multiphysics.parts.selection", "Part Selection", crate::checked!("multiphysics.parts.selection", parts::selection))
        .doc_only().icon("settings").contract(&TypedContract::<PartsSelection>::new()).output(output_schema_for::<PartsReply>)
        .params("name; members: {kind: saved, bodies: [names]} | {kind: query, rules: [{rule: tag|not_tag, tag} | {rule: name, pattern (* and ?)} | {rule: attribute, key (own or volume_mm3, size_mm), compare: exists|eq|ne|lt|le|gt|ge, value?} | {rule: in_selection, name (an earlier selection)}]} (a part meets every rule); or remove: true. A query is worked out again each time it is used; model studies use one with multiphysics.model.set selection. One undo step."),
    CommandSpec::new("multiphysics.acoustics.create", "New Acoustic Study of the Model", crate::checked!("multiphysics.acoustics.create", acoustics::create))
        .doc_only().icon("new").contract(&TypedContract::<AcousticCreate>::new()).output(output_schema_for::<ModelReply>)
        .params("name; analysis?: external (default: sound around the bodies, with margin_mm of air, default 100) | internal (inside them, an enclosure); bodies? (names; empty: all) or selection?; cell_mm? (cubic cells; default the longest side over 64, within 64³ cells). A study of the loaded model whose companion case is acoustic_fdtd3d (sound in air, 3-D FDTD); add sources and microphones next. In one undo step."),
    CommandSpec::new("multiphysics.acoustics.set", "Change Acoustic Study", crate::checked!("multiphysics.acoustics.set", acoustics::set))
        .doc_only().icon("settings").contract(&TypedContract::<AcousticSet>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision; any of sound_speed_m_per_s (343), density_kg_per_m3 (1.204), duration_s (0.05, at most 10), analysis_start_s (levels and spectra from then on), wall_absorption (0 rigid to 0.99), body_absorption ({body: 0 to 0.99}, replaces), rigid_sides (of left, right, bottom, top, front, back; replaces; the others let sound out), map_frequencies_hz (at most 4; empty: the sources' tone and pulse frequencies), margin_mm, cell_mm (0: automatic). Builds the case again, in one undo step."),
    CommandSpec::new("multiphysics.acoustics.source", "Sound Source", crate::checked!("multiphysics.acoustics.source", acoustics::source))
        .doc_only().icon("settings").contract(&TypedContract::<AcousticSourceInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name; point_mm [x,y,z] (needed for a new one); level_db (free-field level 1 m away, default 90); signal: {kind: tone, frequency_hz} (default 1 kHz) | {kind: noise, low_hz, high_hz, seed?} | {kind: pulse, frequency_hz} (level is its peak; rings the model's resonances) | {kind: sweep, from_hz, to_hz}; delay_s?; or remove: true. At most 8. In one undo step."),
    CommandSpec::new("multiphysics.acoustics.microphone", "Microphone", crate::checked!("multiphysics.acoustics.microphone", acoustics::microphone))
        .doc_only().icon("settings").contract(&TypedContract::<AcousticMicrophoneInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name, point_mm [x,y,z] in the design (adds or moves it); or remove: true. At most 32; each records the pressure at its point at every step. In one undo step."),
    CommandSpec::new("multiphysics.acoustics.result", "Acoustic Result", crate::checked!("multiphysics.acoustics.result", acoustics::result))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<AcousticResultInput>::new()).output(output_schema_for::<AcousticResultReply>)
        .params("id, run_id? (default the latest). Per microphone: rms and peak pressure, SPL, dB(A), a spectrum, third-octave bands and the strongest peaks with bandwidth and Q (after a pulse or sweep these are resonances); the loudest points of the field (design mm) away from the sources and at each map frequency; the frequency the grid resolves up to. The level maps are the run's acoustics.vti and acoustics_bands.vti for cut and surface plots."),
    CommandSpec::new("multiphysics.acoustics.wav", "Save Microphone as WAV", crate::checked!("multiphysics.acoustics.wav", acoustics::wav))
        .doc_only().noundo().icon("export").contract(&TypedContract::<AcousticWavInput>::new()).output(output_schema_for::<AcousticWavReply>)
        .params("id, run_id? (default the latest), microphone, path (a new .wav file); full_scale_pa? (default: the loudest sample at 90 %; give one value for several microphones to compare them by ear). Mono 16-bit PCM at the run's sample rate."),
    CommandSpec::new("multiphysics.antenna.create", "New Antenna Study of the Model", crate::checked!("multiphysics.antenna.create", antenna::create))
        .doc_only().icon("new").contract(&TypedContract::<AntennaCreate>::new()).output(output_schema_for::<ModelReply>)
        .params("name; bodies? (names; empty: all) or selection?; start_hz? (2e9), stop_hz? (3e9); margin_mm? (air around the bodies; 0, the default: a quarter wavelength). A study of the loaded model whose companion case is antenna_fdtd3d (Maxwell's equations in 3-D: antennas, microstrip, shielding, radiated emissions). Bodies are copper until given a material; add ports next. In one undo step."),
    CommandSpec::new("multiphysics.antenna.set", "Change Antenna Study", crate::checked!("multiphysics.antenna.set", antenna::set))
        .doc_only().icon("settings").contract(&TypedContract::<AntennaSet>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision; any of start_hz, stop_hz, points (201), cells_per_wavelength (18, 8 to 60), sheet_mm (metal thinner than this is a sheet; 0: by the wavelength), settle_db (40), field_hz (at most 4: pattern, field maps and heat; empty: mid-band), emission_points (21; 0: none), distance_m (3), power_w (1: what the source can deliver; fields and heat are for it), margin_mm (0: a quarter wavelength). Builds the case again, in one undo step."),
    CommandSpec::new("multiphysics.antenna.material", "Radio Material of Bodies", crate::checked!("multiphysics.antenna.material", antenna::material))
        .doc_only().icon("material").contract(&TypedContract::<AntennaMaterial>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, bodies (names), material: {kind: conductor, conductivity_s_per_m? (5.8e7)} | {kind: dielectric, relative_permittivity, loss_tangent?, conductivity_s_per_m?}; without material: back to copper. In one undo step."),
    CommandSpec::new("multiphysics.antenna.port", "Port of the Antenna Study", crate::checked!("multiphysics.antenna.port", antenna::port))
        .doc_only().icon("settings").contract(&TypedContract::<AntennaPortInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name; from_mm and to_mm [x,y,z] (on two conductors, differing along one axis; needed for a new one); across_mm? [x,y,z] (its width along one other axis, such as the strip's); resistance_ohm? (50); excited? (true: sends a pulse in a run of its own; false: only ends in its resistance); or remove: true. At most 8. In one undo step."),
    CommandSpec::new("multiphysics.antenna.lumped", "Lumped Part of the Antenna Study", crate::checked!("multiphysics.antenna.lumped", antenna::lumped))
        .doc_only().icon("settings").contract(&TypedContract::<AntennaLumpedInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name; from_mm and to_mm [x,y,z] (on two conductors, differing along one axis; needed for a new one); across_mm? [x,y,z] (its width along one other axis); resistance_ohm?, inductance_h?, capacitance_f? (one at least; 0 takes it out); parallel? (false: in series; true: side by side); or remove: true. At most 64. In one undo step."),
    CommandSpec::new("multiphysics.antenna.probe", "Field Probe", crate::checked!("multiphysics.antenna.probe", antenna::probe))
        .doc_only().icon("settings").contract(&TypedContract::<AntennaProbeInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name, point_mm [x,y,z] in the design (adds or moves it); or remove: true. At most 32; each records the electric field at its point over the band. In one undo step."),
    CommandSpec::new("multiphysics.antenna.result", "Antenna Result", crate::checked!("multiphysics.antenna.result", antenna::result))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<AntennaResultInput>::new()).output(output_schema_for::<AntennaResultReply>)
        .params("id, run_id? (default the latest). Scattering parameters over the band and as a Touchstone text (when every port was excited with one resistance), the best match; per field frequency gain, directivity, efficiency, where the beam points and the heat in each body; the field strength at the study's distance over the band; the probes' fields; the grid and whether the run settled. What each lumped part carries, and the resonances found. The field maps are the run's antenna.vti and, finely in the port's layer, antenna_layer.vti. Take the heat into an airflow study with multiphysics.model.light_heat."),
    CommandSpec::new("multiphysics.optics.create", "New Optical Study of the Model", crate::checked!("multiphysics.optics.create", optics::create))
        .doc_only().icon("new").contract(&TypedContract::<OpticsCreate>::new()).output(output_schema_for::<ModelReply>)
        .params("name; bodies? (names; empty: all) or selection?. A study of the loaded model whose companion case is optics_raytrace3d (Monte Carlo rays among the bodies: LED lighting, reflectors, lenses, infrared light curtains); add light sources, receivers and detector planes next. Bodies absorb light until given a surface. In one undo step."),
    CommandSpec::new("multiphysics.optics.set", "Change Optical Study", crate::checked!("multiphysics.optics.set", optics::set))
        .doc_only().icon("settings").contract(&TypedContract::<OpticsSet>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision; any of default_surface (as in multiphysics.optics.surface; default absorb), test_objects (bodies a light curtain must detect, replaces; a second trace without them gives each receiver's clear-path power), max_bounces (50, at most 200), path_rays (sample rays kept to draw, 200, at most 2000), switch_fraction (a paired receiver below this fraction of its clear power is blocked, 0.5), seed. Builds the case again, in one undo step."),
    CommandSpec::new("multiphysics.optics.surface", "Optical Surface", crate::checked!("multiphysics.optics.surface", optics::surface))
        .doc_only().icon("settings").contract(&TypedContract::<OpticsSurfaceInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, body; surface: {kind: absorb} | {kind: mirror, reflectance} (polished or metallised) | {kind: diffuse, reflectance} (white plastic, paint) | {kind: refract, index, absorption_per_m?, abbe_number? (the index, then that at 587.6 nm, changes with colour: PMMA 57, polycarbonate 30, glass 25 to 85)} (clear PMMA 1.49, polycarbonate 1.585, glass 1.52; Fresnel reflection and total internal reflection follow) | {kind: foam, scattering_per_m, absorption_per_m, anisotropy?} (a sponge or felt light gets through: it turns every 1/scattering_per_m on average and fades by absorption_per_m) | {kind: grating, period_nm (DVD 740, CD 1600, Blu-ray 320), grooves ({shape: circular, center_mm, axis} for a disc, {shape: straight, along}), reflectance, depth_nm (a DVD 190), groove_part?, transmits?} (each colour leaves at its own angles); or remove: true (back to the default). In one undo step."),
    CommandSpec::new("multiphysics.optics.source", "Light Source", crate::checked!("multiphysics.optics.source", optics::source))
        .doc_only().icon("settings").contract(&TypedContract::<OpticsSourceInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name; point_mm and direction (needed for a new one); half_angle_deg (where the intensity halves, 0.5 to 89.5, default 60 = Lambertian; a datasheet's viewing angle is twice it); power_w (radiant, default 1); rays (default 100000; at most 4 million over all sources); radius_mm (emitting disc, default 0); luminous_efficacy_lm_per_w (for lux and candela; 0 clears); wavelength_nm (sets how a clear body with an abbe_number bends it; 0 clears) or spectrum [[nm, relative power]]; or remove: true. At most 64. In one undo step."),
    CommandSpec::new("multiphysics.optics.receiver", "Light Receiver", crate::checked!("multiphysics.optics.receiver", optics::receiver))
        .doc_only().icon("settings").contract(&TypedContract::<OpticsReceiverInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name; point_mm and normal (the way it faces; needed for a new one); radius_mm (sensitive disc, default 1); half_fov_deg (default 90); paired_source (the emitter it watches in a light curtain; empty clears); or remove: true. Receivers count light; they do not block it. At most 256. In one undo step."),
    CommandSpec::new("multiphysics.optics.detector", "Detector Plane", crate::checked!("multiphysics.optics.detector", optics::detector))
        .doc_only().icon("settings").contract(&TypedContract::<OpticsDetectorInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name; center_mm, normal (the side light is counted on), width_mm and height_mm (needed for a new one); up (default the design's z, or y for a plane facing z); cells [across, up] (default 50 × 50; at most 65536 over all planes); two_sided; or remove: true. Irradiance (and illuminance) on a grid; it does not block light. At most 8. In one undo step."),
    CommandSpec::new("multiphysics.optics.spectrometer", "Spectrum Meter", crate::checked!("multiphysics.optics.spectrometer", optics::spectrometer))
        .doc_only().icon("settings").contract(&TypedContract::<OpticsSpectrometerInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name; center_mm, normal (the way it faces; needed for a new one); radius_mm (measures at a point, default 1) or size_mm [width, height] (measures over an area) with up?; half_fov_deg (90); range_nm (380 to 780); bins (80); or remove: true. Counts the light that arrives there by wavelength; it blocks nothing. Give the sources a wavelength or a spectrum. At most 32. In one undo step."),
    CommandSpec::new("multiphysics.optics.camera", "Camera Picture", crate::checked!("multiphysics.optics.camera", optics::camera))
        .doc_only().icon("settings").contract(&TypedContract::<OpticsCameraInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name; eye_mm, target_mm (needed for a new one); up (the design's z); angle_deg (40, bottom to top); pixels [640, 480] (at most 1.5 million over all cameras); samples (16 rays a pixel); light_rays (400000); gather_mm (how far light is smoothed; 0: a hundredth of the design); white_level (cd/m² shown white; 0: by the picture); fill_light (0.08, shows dark bodies' shapes); or remove: true. Each run draws the lit design as the camera sees it, with what mirrors, lenses, prisms and gratings do to the light. At most 4. In one undo step."),
    CommandSpec::new("multiphysics.optics.room_light", "Room Light", crate::checked!("multiphysics.optics.room_light", optics::room_light))
        .doc_only().icon("settings").contract(&TypedContract::<OpticsRoomLightInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision; illuminance_lux (on a surface in the open room, default 500); luminous_efficacy_lm_per_w (300; 0: default); wavelength_nm (550; 0: default); rays (sent back from each detector plane, 1000000; at most 50 million over all planes); spinning [{body, center_mm, axis}] (fan rotors, replaces; light meets them at every angle in turn); or remove: true. How much of the light around the design leaks to its detector planes, through fans, intakes, gaps and foam. Add the openings next. In one undo step."),
    CommandSpec::new("multiphysics.optics.opening", "Light Opening", crate::checked!("multiphysics.optics.opening", optics::opening))
        .doc_only().icon("settings").contract(&TypedContract::<OpticsOpeningInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name; center_mm, normal (towards the room), width_mm and height_mm (needed for a new one); up (default the design's z, or y for an opening facing z); or remove: true. A rectangle over an air intake, a fan or a gap: rays are aimed at it, so a small leak is found with fewer, and the light through it is told apart. It blocks nothing. Needs the study's room light. At most 64. In one undo step."),
    CommandSpec::new("multiphysics.optics.result", "Optical Result", crate::checked!("multiphysics.optics.result", optics::result))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<OpticsResultInput>::new()).output(output_schema_for::<OpticsResultReply>)
        .params("id, run_id? (default the latest), maps? (the detector grids), rays? (the sample rays, design mm), pixels? (the cameras' pictures as base64 RGB; else their sizes only). Per spectrum meter W/(m² nm) by wavelength with its noise, peak and mean wavelength, lux, CIE xy, colour temperature and sRGB. Emitted, escaped and lost power; power absorbed per body (its heat); per receiver the power from each source, crosstalk, clear-path power and whether a test object blocks it; per detector plane peak, mean and minimum irradiance (and lux), uniformity and centroid; the far-field intensity (W/sr, and cd) by angle from the axis with the beam angle (half intensity) and field angle (a tenth); per detector plane the room light that leaked in: mean and peak lux, photons, the fraction of the room's, its statistical error, the share by each opening, through each foam and with a clear view of the room."),
    CommandSpec::new("multiphysics.xray_tube.create", "New X-ray Tube Steering Study", crate::checked!("multiphysics.xray_tube.create", tube_steering::create))
        .doc_only().icon("new").contract(&TypedContract::<TubeSteeringCreate>::new()).output(output_schema_for::<StudyReply>)
        .params("name; setup? {tube, coils, sweep?, aperture?, detector?, background_field_t?, switch_ms?, electrons?} (absent: a 120 kV tube with a ferrite-cored magnet opposite its window, tried from -2 to 2 A). Electromagnets beside an X-ray tube bend its electron beam; the focal spot moves on the anode and the X-ray beam through the fixed aperture turns (companion solver xray_tube_steering). Metres, amperes, tesla. It uses no bodies of the model. In one undo step."),
    CommandSpec::new("multiphysics.xray_tube.set", "X-ray Tube Steering Settings", crate::checked!("multiphysics.xray_tube.set", tube_steering::set))
        .doc_only().icon("settings").contract(&TypedContract::<TubeSteeringSet>::new()).output(output_schema_for::<StudyReply>)
        .params("id, expected_revision; any of setup (all of it), tube {tube_kvp, cathode_m, target_m, anode_normal, accelerating_m?, focal_spot_m? [width, length], tube_ma?}, aperture and detector {center_m, normal (towards the focal spot), up, width_m, height_m}, background_field_t [x, y, z] (zeros clear), switch_ms (time to change the current over, gives the voltage it takes; 0 clears), electrons. Each part replaces the old. In one undo step."),
    CommandSpec::new("multiphysics.xray_tube.coil", "Electromagnet beside the X-ray Tube", crate::checked!("multiphysics.xray_tube.coil", tube_steering::coil))
        .doc_only().icon("settings").contract(&TypedContract::<TubeSteeringCoil>::new()).output(output_schema_for::<StudyReply>)
        .params("id, expected_revision, name; coil {name, center_m, axis, turns, inner_radius_m, outer_radius_m, length_m, current_a, core? {radius_m, length_m, relative_permeability?, saturation_t?}, wire_diameter_m?} (replaces the coil of that name or adds one, up to 8), or remove: true. Electrons are pushed at right angles to the beam and the field: a coil on one side moves the focal spot along the other. In one undo step."),
    CommandSpec::new("multiphysics.xray_tube.current", "Current of the Steering Coil", crate::checked!("multiphysics.xray_tube.current", tube_steering::current))
        .doc_only().icon("settings").contract(&TypedContract::<TubeSteeringCurrent>::new()).output(output_schema_for::<StudyReply>)
        .params("id, expected_revision; current_a with coil (its name, not needed with one coil), which takes a sweep out; or sweep {coil?, from, to, steps}: currents tried in one run, A; without coil the values multiply all coils' currents. In one undo step."),
    CommandSpec::new("multiphysics.xray_tube.result", "X-ray Tube Steering Result", crate::checked!("multiphysics.xray_tube.result", tube_steering::result))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<TubeSteeringResultInput>::new()).output(output_schema_for::<TubeSteeringResultReply>)
        .params("id, run_id? (default the latest). For each current the focal spot, its shift across the anode and up its slope, its size, the X-ray beam's direction, its turn in degrees and its shift on the detector, the strongest field and the cores' flux density; for each coil inductance, resistance, heat, and the voltage to hold and to change the current."),
    CommandSpec::new("multiphysics.xray_anode.create", "New X-ray Anode Heat Study", crate::checked!("multiphysics.xray_anode.create", anode_heat::create))
        .doc_only().icon("new").contract(&TypedContract::<AnodeHeatCreate>::new()).output(output_schema_for::<StudyReply>)
        .params("name; setup? {anode, focal_spot_m, housing?, ambient_c?, limits?, exposures, repeats?, cooldown_s?, backscatter_part?, cells?, rating_s?} (absent: a CT tube's 200 mm anode of tungsten on molybdenum on graphite at 150 turns a second, a scout and a helical scan six times over). Heat in an X-ray tube's anode: no bodies of the model, the anode is a disc of layers. Metres, kV, mA, seconds, degrees Celsius."),
    CommandSpec::new("multiphysics.xray_anode.set", "X-ray Anode Heat Settings", crate::checked!("multiphysics.xray_anode.set", anode_heat::set))
        .doc_only().icon("settings").contract(&TypedContract::<AnodeHeatSet>::new()).output(output_schema_for::<StudyReply>)
        .params("id, expected_revision; any of setup (all of it), anode {diameter_m, bore_diameter_m?, track_diameter_m and rotation_hz (both 0: a fixed anode, the spot at its centre), angle_deg, layers [{material (tungsten, molybdenum, graphite, copper), thickness_m, conductivity_w_per_m_k?, density_kg_per_m3?, specific_heat_j_per_kg_k?}] from the side the electrons hit, emissivity_top?, emissivity_bottom?, emissivity_rim? (0.3), start_c?}, focal_spot_m [width along the track, length as the beam shows it], housing {heat_capacity_j_per_k, cooling_w_per_k, bearing_w_per_k?, start_c?} or remove_housing: true (the anode then radiates to the room), ambient_c (25), limits {track_c? (2600), anode_c? (1300), housing_c? (80)}, repeats, cooldown_s, backscatter_part (0 to 0.6), rating_s (the rating chart's times; empty: none)."),
    CommandSpec::new("multiphysics.xray_anode.exposure", "Exposure of the X-ray Tube", crate::checked!("multiphysics.xray_anode.exposure", anode_heat::exposure))
        .doc_only().icon("settings").contract(&TypedContract::<AnodeHeatExposure>::new()).output(output_schema_for::<StudyReply>)
        .params("id, expected_revision, name; exposure {name, kv, ma, seconds, pause_s?} adds it or replaces the one called name; remove: true takes it away. The list is gone through in its order, repeats times."),
    CommandSpec::new("multiphysics.xray_anode.result", "X-ray Anode Heat Result", crate::checked!("multiphysics.xray_anode.result", anode_heat::result))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<AnodeHeatResultInput>::new()).output(output_schema_for::<AnodeHeatResultReply>)
        .params("id, run_id? (default the latest). Over time the focal spot's, the track's, the anode's mean and the housing's temperature and the heat held; for each exposure its power, heat, X-ray part, the rise of a place while the spot passes and its peaks; where a limit was passed (which, when, in which exposure and repeat); the anode's heat capacity, the heat to its limit in joules and heat units, the time to lose half the heat, the rating chart (power for each exposure time, and what limits it) and the cross-section's temperatures at the hottest moment."),
    CommandSpec::new("multiphysics.blower.designs", "Laptop Blower Designs", crate::checked!("multiphysics.blower.designs", blower::designs))
        .doc_only().noundo().icon("spun").contract(&TypedContract::<BlowerDesigns>::new()).output(output_schema_for::<BlowerDesignsReply>)
        .params("design? {impeller_diameter, hub_diameter, blades, blade_thickness, inlet_angle, outlet_angle, spacing_change, spacing_waves, notch_depth, notches, channel_depth, channels, channel_start, blade_skew, housing_height, cover_thickness, cover_gap, wall_thickness, tongue_gap, tongue_radius, tongue_angle, tongue_slant, scroll_start_gap, scroll_gap, dent_depth, wall_texture (dents or grooves), dent_pitch, outlet_y, fin_length, corner_post, inlet_diameter, inlet_step, lower_inlet_diameter, motor_plate_diameter, struts} (mm, degrees; left out: the reference 62 x 67 x 5.6 mm blower's). The fan and each noise-reducing change to it by itself and combined, what each is based on, and its size, balance, blade stress and open areas. Changes nothing."),
    CommandSpec::new("multiphysics.blower.build", "Build Laptop Blower", crate::checked!("multiphysics.blower.build", blower::build))
        .doc_only().icon("spun").contract(&TypedContract::<BlowerBuild>::new()).output(output_schema_for::<BlowerBuilt>)
        .params("design? (as multiphysics.blower.designs), blockage? {inlet, outlet (percent of the opening covered, 0 to 95), pattern: centred|asymmetric|distributed}. Adds the impeller and the housing as solid bodies with their sketches and extrusions, and plates over the blocked share of the openings, in one undo step."),
    CommandSpec::new("multiphysics.blower.study.create", "New Blower Study", crate::checked!("multiphysics.blower.study.create", blower::create))
        .doc_only().noundo().icon("new").contract(&TypedContract::<BlowerStudyCreate>::new()).output(output_schema_for::<BlowerStudyReply>)
        .params("directory (a new folder), name, variants? [{id, name, design}] with the original first (absent: the reference blower and every change to it). A study of blowers' flow, power and noise (companion solver fan_aeroacoustic3d) is a folder: plan.json, cases, runs."),
    CommandSpec::new("multiphysics.blower.study.fan", "Add Fan to Blower Study", crate::checked!("multiphysics.blower.study.fan", blower::fan))
        .doc_only().noundo().icon("plus").contract(&TypedContract::<BlowerStudyFan>::new()).output(output_schema_for::<BlowerStudyReply>)
        .params("directory, variant {id, name, design}. Adds a fan, or replaces one that has no runs yet."),
    CommandSpec::new("multiphysics.blower.study.add", "Add Runs to Blower Study", crate::checked!("multiphysics.blower.study.add", blower::add))
        .doc_only().noundo().icon("plus").contract(&TypedContract::<BlowerStudyAdd>::new()).output(output_schema_for::<BlowerStudyAdded>)
        .params("directory; matrix {variants (ids; empty: all), inlet [percent], outlet [percent], patterns [centred|asymmetric|distributed], rpm [], fin_loss []}: every combination, those the study has are left out; settings {cell_mm, settle_turns, measure_turns, noise (false: flow, pressure and power only, several times faster), fields}. Writes the cases; a running batch takes them up by itself."),
    CommandSpec::new("multiphysics.blower.study.start", "Run Blower Study", crate::checked!("multiphysics.blower.study.start", blower::start))
        .doc_only().noundo().icon("play").contract(&TypedContract::<BlowerStudyFolder>::new()).output(output_schema_for::<BlowerStudyReply>)
        .params("directory. Works through the runs left, one after another, beside the app; it goes on when the app is closed."),
    CommandSpec::new("multiphysics.blower.study.stop", "Stop Blower Study", crate::checked!("multiphysics.blower.study.stop", blower::stop))
        .doc_only().noundo().icon("stop").contract(&TypedContract::<BlowerStudyFolder>::new()).output(output_schema_for::<BlowerStudyReply>)
        .params("directory. Stops the batch; the run it was on starts anew when the study is run again."),
    CommandSpec::new("multiphysics.blower.study.status", "Blower Study Status", crate::checked!("multiphysics.blower.study.status", blower::status))
        .doc_only().noundo().icon("list").contract(&TypedContract::<BlowerStudyFolder>::new()).output(output_schema_for::<BlowerStudyReply>)
        .params("directory. The plan and where each run stands. Changes nothing."),
    CommandSpec::new("multiphysics.blower.study.results", "Blower Study Results", crate::checked!("multiphysics.blower.study.results", blower::results))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<BlowerStudyResults>::new()).output(output_schema_for::<BlowerStudyResultsReply>)
        .params("directory, noise_exponent? (5: noise rises by 50 dB a decade of speed). For each finished run flow, static pressure, torque, power, efficiency, cooling, A-weighted noise at six microphones, blade tones and the run's own checks; the changes ranked by noise at equal flow; the runs no other beats in noise, flow and power."),
    CommandSpec::new("multiphysics.blower.study.spectrum", "Blower Noise Spectrum", crate::checked!("multiphysics.blower.study.spectrum", blower::spectrum))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<BlowerStudySpectrum>::new()).output(output_schema_for::<BlowerSpectrumReply>)
        .params("directory, run (its name), microphone: above the inlet|below|left|right|behind the outlet, aslant|user. Narrow-band spectrum and third-octave bands of a finished run with noise."),
    CommandSpec::new("multiphysics.blower.study.field", "Blower Flow Field", crate::checked!("multiphysics.blower.study.field", blower::field))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<BlowerStudyField>::new()).output(output_schema_for::<solidcraft_io::blower_study::FieldLayer>)
        .params("directory, run (its name), field: speed_m_per_s|pressure_pa|fluctuation_db|turbulent_energy|turbulence_percent_of_tip_speed|vorticity_per_s|q_criterion_per_s2, height (share of the domain's height, 0 to 1). One layer of a run made with fields; null where a body is."),
    CommandSpec::new("multiphysics.blower.study.export", "Export Blower Study", crate::checked!("multiphysics.blower.study.export", blower::export))
        .doc_only().noundo().icon("export").contract(&TypedContract::<BlowerStudyExport>::new()).output(output_schema_for::<Exported>)
        .params("directory, to (a new folder), noise_exponent? (5). Writes results.csv, results.json, spectra.csv, report.html and report.pdf from the finished runs."),
    CommandSpec::new("multiphysics.corrosion.create", "New Contact Corrosion Study", crate::checked!("multiphysics.corrosion.create", corrosion::create))
        .doc_only().icon("new").contract(&TypedContract::<CorrosionCreate>::new()).output(output_schema_for::<StudyReply>)
        .params("name; setup? {years, periods, surfaces, contact?, other_vapours?, pore_creep_ratio?, activation_kj_per_mol?, points?} (absent: ten years of a silver slip ring with its brush, a gold-plated connector pin and a bare copper terminal). Films and corrosion on connectors, slip rings and coated metal by humidity, temperature and the gases in the air (companion solver contact_corrosion). Metres, ppb, newtons. It uses no bodies of the model. In one undo step."),
    CommandSpec::new("multiphysics.corrosion.set", "Contact Corrosion Settings", crate::checked!("multiphysics.corrosion.set", corrosion::set))
        .doc_only().icon("settings").contract(&TypedContract::<CorrosionSet>::new()).output(output_schema_for::<StudyReply>)
        .params("id, expected_revision; any of setup (all of it), years (up to 50), contact {surfaces [a, b], force_n, hardness_pa?, film_broken_m?, film_resistivity_ohm_m?, film_breakdown_v_per_m?, film_wiped_m_per_pass?, heating_k_per_w?, limit_ohm?} or remove_contact: true, other_vapours [{name, ppb, film_m_per_month_per_ppb {metal: rate}}] (replaces). In one undo step."),
    CommandSpec::new("multiphysics.corrosion.period", "Period of Air at the Contacts", crate::checked!("multiphysics.corrosion.period", corrosion::period))
        .doc_only().icon("settings").contract(&TypedContract::<CorrosionPeriod>::new()).output(output_schema_for::<StudyReply>)
        .params("id, expected_revision, name; period {name, days, temperature_c, relative_humidity_pct, air? {h2s_ppb, no2_ppb, so2_ppb, hcl_ppb, o3_ppb, chloride_mg_per_m2_day}, outdoor?, surface_rise_k?, current_a?, passes_per_day?} (replaces the period of that name or adds one), or remove: true. The periods repeat in turn until the years are over. In one undo step."),
    CommandSpec::new("multiphysics.corrosion.surface", "Coated Surface", crate::checked!("multiphysics.corrosion.surface", corrosion::surface))
        .doc_only().icon("settings").contract(&TypedContract::<CorrosionSurface>::new()).output(output_schema_for::<StudyReply>)
        .params("id, expected_revision, name; surface {name, layers [{metal (silver, copper, steel, zinc, aluminium, tin, nickel, palladium, gold), thickness_m (all but the last, the part itself), pores_per_cm2?, rate_factor?}] from the outside in, wear_m_per_pass?} (replaces the surface of that name or adds one), or remove: true. The contact follows a renamed surface and goes with a removed one. In one undo step."),
    CommandSpec::new("multiphysics.corrosion.result", "Contact Corrosion Result", crate::checked!("multiphysics.corrosion.result", corrosion::result))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<CorrosionResultInput>::new()).output(output_schema_for::<CorrosionResultReply>)
        .params("id, run_id? (default the latest). For each period the humidity at the surface, dew, the film silver and copper grow in 30 days and the ISA-71.04 class (G1 mild to GX severe); for each surface the film, the metal lost, the cover by products from pores and when each coating was gone, over the days; for the contact its resistance over the days, the highest, when it passed the limit, its temperature and the galvanic voltage between the two metals."),
    CommandSpec::new("multiphysics.scintillator.create", "New Scintillator Study", crate::checked!("multiphysics.scintillator.create", scintillator::create))
        .doc_only().icon("new").contract(&TypedContract::<ScintillatorCreate>::new()).output(output_schema_for::<StudyReply>)
        .params("name; setup? {beam, array, light?, stray_light?, view_ms?, photons?, light_photons?, seed?} (absent: a 120 kV tube behind 200 mm of water on 1.4 mm GOS pixels of 1 mm). X-rays in a CT detector's crystal pixels (companion solver xray_scintillator). It uses no bodies of the model: one pixel and its neighbours stand for the array. In one undo step."),
    CommandSpec::new("multiphysics.scintillator.set", "Change Scintillator Study", crate::checked!("multiphysics.scintillator.set", scintillator::set))
        .doc_only().icon("settings").contract(&TypedContract::<ScintillatorSet>::new()).output(output_schema_for::<StudyReply>)
        .params("id, expected_revision; any of beam {tube_kvp (20 to 200) or spectrum [[keV, photons]], anode_angle_deg?, half_value_layer_mm_al? (the tube's measured one), filters?, object? (the patient) [{material, thickness_mm}], air_kerma_mgy_per_s? (gives currents and noise)}, array {crystal, thickness_mm, pitch_mm [x,y], septum_mm, septum?}, light {yield_per_kev?, wavelength_nm?, refractive_index?, scattering_per_mm?, absorption_per_mm? (known for gos, csi, cdwo4, lyso), septum_reflectance?, septum_transmittance?, cover_reflectance?, coupling_index?, diode_quantum_efficiency?}, stray_light {illuminance_lux (0 takes it out), luminous_efficacy_lm_per_w?, wavelength_nm?, cover_transmittance?}, view_ms, photons, light_photons, seed. A given part replaces the whole old part. Materials by name or {atoms, density_g_per_cm3}. In one undo step."),
    CommandSpec::new("multiphysics.scintillator.room_light", "Room Light on the Scintillator", crate::checked!("multiphysics.scintillator.room_light", scintillator::room_light))
        .doc_only().icon("settings").contract(&TypedContract::<ScintillatorRoomLight>::new()).output(output_schema_for::<StudyReply>)
        .params("id, expected_revision, from (an optical study with room light and a run), run_id? (default the latest), detector? (its plane over the crystals, when it has several), peak? (the brightest cell instead of the mean), cover_transmittance?. Takes the leaked room light over as the stray light, so the next run puts it against the X-ray signal. Where no ray got in, the upper bound of the leak is taken. In one undo step."),
    CommandSpec::new("multiphysics.scintillator.result", "Scintillator Result", crate::checked!("multiphysics.scintillator.result", scintillator::result))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<ScintillatorResultInput>::new()).output(output_schema_for::<ScintillatorResultReply>)
        .params("id, run_id? (default the latest). The beam's spectrum, mean energy and half-value layer; the energy absorbed by depth and by pixel, fluorescence to neighbours, crosstalk; the light collected by depth; electrons per photon and detective quantum efficiency; with a dose rate the pixel's current, signal and noise per reading; the stray light over the X-ray signal and noise, and the lux that adds a thousandth of the signal."),
    CommandSpec::new("multiphysics.vibration.create", "New Vibration Study of the Model", crate::checked!("multiphysics.vibration.create", vibration::create))
        .doc_only().icon("new").contract(&TypedContract::<VibrationCreate>::new()).output(output_schema_for::<ModelReply>)
        .params("name; bodies? (names; empty: all) or selection?. A study of the loaded model whose companion case is structural_modal3d: the natural frequencies and mode shapes of its bodies (casing walls, brackets, boards) and, with a force and a measuring point, the frequency response. Every body is steel and free until given materials and supports. Bodies that touch are joined. In one undo step."),
    CommandSpec::new("multiphysics.vibration.set", "Change Vibration Study", crate::checked!("multiphysics.vibration.set", vibration::set))
        .doc_only().icon("settings").contract(&TypedContract::<VibrationSet>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision; any of cell_mm (the cubic cells; 0: automatic, about the thinnest wall; a wall should be a whole number of cells thick), modes (resonances to find, 1 to 50, default 10), damping_ratio (fraction of critical, default 0.02, Q = 25), response_stop_hz (the response's highest frequency; 0: 1.2 times the highest mode). Builds the case again, in one undo step."),
    CommandSpec::new("multiphysics.vibration.material", "Vibration Material", crate::checked!("multiphysics.vibration.material", vibration::material))
        .doc_only().icon("settings").contract(&TypedContract::<VibrationMaterialInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision; body? (absent: the material of every body without its own); material: {young_modulus_gpa, poisson_ratio (0 to 0.49), density_kg_per_m3} (steel 200, 0.3, 7850; aluminium 69, 0.33, 2700; ABS 2.2, 0.36, 1050; polycarbonate 2.35, 0.37, 1200; FR-4 22, 0.15, 1850); or body and remove: true. In one undo step."),
    CommandSpec::new("multiphysics.vibration.support", "Vibration Support", crate::checked!("multiphysics.vibration.support", vibration::support))
        .doc_only().icon("settings").contract(&TypedContract::<VibrationSupportInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name; hold: {kind: body, body} (a whole body, such as a screw or a mounting plate) | {kind: box, min_mm, max_mm} (the material in a box of the design, such as around a screw hole); or remove: true. At most 64. In one undo step."),
    CommandSpec::new("multiphysics.vibration.force", "Vibration Force", crate::checked!("multiphysics.vibration.force", vibration::force))
        .doc_only().icon("settings").contract(&TypedContract::<VibrationForceInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name; point_mm and direction (needed for a new one); amplitude_n (default 1); or remove: true. Its frequency sweeps the response's range; a fan or motor's place. At most 16. In one undo step."),
    CommandSpec::new("multiphysics.vibration.probe", "Vibration Measuring Point", crate::checked!("multiphysics.vibration.probe", vibration::probe))
        .doc_only().icon("settings").contract(&TypedContract::<VibrationProbeInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name; point_mm (needed for a new one); direction? (absent or zero: the whole motion); or remove: true. At most 64. In one undo step."),
    CommandSpec::new("multiphysics.vibration.result", "Vibration Result", crate::checked!("multiphysics.vibration.result", vibration::result))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<VibrationResultInput>::new()).output(output_schema_for::<VibrationResultReply>)
        .params("id, run_id? (default the latest), response? (the curves). Per mode: frequency, share of the mass moved along x, y and z, motion per body, the body that moves most and where (design mm); per measuring point the response's peaks with acceleration, displacement and Q; mass, cell size, rigid-body modes and whether the solver converged."),
    CommandSpec::new("multiphysics.model.create", "New Study of the Model", crate::checked!("multiphysics.model.create", model::create))
        .doc_only().icon("new").contract(&TypedContract::<ModelCreate>::new()).output(output_schema_for::<ModelReply>)
        .params("name; template? (a 3-D flow template whose fluid and solver settings it starts from, default flow-channel); analysis?: internal (fluid inside the bodies; the domain is their box and its faces are walls) | external (around them, with margin_mm); bodies? (names; default every body) or selection? (a part selection, worked out again at every build); margin_mm?; cell_mm? (default from the bodies); flow?: {kinematic_viscosity_m2_per_s, density_kg_per_m3, end_time_s, converge_tolerance?} (default air, 1.5e-5 m²/s and 1.2 kg/m³, for 2 s, stopping once the goals settle to 0.1 %; the time step follows from the smallest cell, the inflow speed and the viscosity). Builds the case from the design's bodies in one undo step; nothing runs."),
    CommandSpec::new("multiphysics.model.set", "Change Study of the Model", crate::checked!("multiphysics.model.set", model::set))
        .doc_only().icon("settings").contract(&TypedContract::<ModelSet>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision; any of analysis, bodies, selection (a part selection; \"\" back to bodies), margin_mm, cell_mm (0: automatic), cut_cells (keep the fluid part of the cells the bodies cut; companion 0.14.0), gpu_refine (1 to 16: run the flow on a graphics card, on a lattice that many times finer than the grid, with the study's heat, goals, dust, cut cells, moving parts and conditions on faces; with local refinements the lattice is as fine everywhere as the smallest cell; 0 back to the processor; companion gpu_lattice_flow_v1), mesh_level (1 coarsest to 7 finest, 3 the automatic size; 0 back to automatic; clears a typed cell_mm), flow ({kinematic_viscosity_m2_per_s, density_kg_per_m3, end_time_s, converge_tolerance?, time_step_s?}: the fluid and how long the run simulates; time_step_s in place of the cautious automatic step, so a large, slow device reaches its settled flow within the step limit), porous ([{body, viscous_resistance_per_m2, inertial_resistance_per_m, power_w?}]: bodies taken as porous zones over their exact boxes instead of walls, Darcy and Forchheimer; companion 0.4.0; power_w, with heat on, is the heat the zone gives to the air through it, a finned heat exchanger taken whole, companion 0.19.0; in a rotating region a zone turns with it; replaces the list), internal_fans ([{name, body, direction: +x|-x|+y|-y|+z|-z, curve: [[m3_per_s, pa], ...]}]: bodies whose cells become a fan blowing along the direction by its curve; companion 0.12.0; replaces the list), rotating ([{name, bodies, axis: 0|1|2, rpm, margin_cells?, radii_mm?: [inner, outer]}]: a rotating frame around bodies whose walls turn with it, about the axis through the middle of their box; companion 0.11.0; radii_mm turns only the cells that far from the axis, a rotor ring with a still bore inside and a still housing around it, companion 0.19.0; replaces the list). Builds the case again from the design in one undo step."),
    CommandSpec::new("multiphysics.model.leave_out_small", "Leave Out Small Parts", crate::checked!("multiphysics.model.leave_out_small", model::leave_out_small))
        .doc_only().icon("filter").contract(&TypedContract::<ModelLeaveOutSmall>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, below_mm (> 0). The study keeps its parts whose largest bounding-box side, measured from exact geometry, is at least below_mm: a live part selection \"<study> without small parts\" (its earlier parts and size_mm >= below_mm) that the study then uses; a list of bodies becomes the saved selection \"<study> parts\" first. Calling again with another size replaces the size. Builds the case again in one undo step."),
    CommandSpec::new("multiphysics.model.condition", "Condition on a Model Face", crate::checked!("multiphysics.model.condition", model::condition))
        .doc_only().icon("settings").contract(&TypedContract::<ModelCondition>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name; face: {body, face (its name) | point [x,y,z] mm on it}; role: {kind: inlet, speed_m_per_s} | {kind: outlet, pressure_m2_per_s2} | {kind: wall} | {kind: symmetry}; or remove: true. The face must be planar and lie on the computational domain's boundary (a vent's outer face in an internal study). Builds the case again in one undo step."),
    CommandSpec::new("multiphysics.model.mesh_study", "Make a Mesh Study", crate::checked!("multiphysics.model.mesh_study", model::mesh_study))
        .doc_only().icon("copy").contract(&TypedContract::<StudyId>::new()).output(output_schema_for::<MeshStudyReply>)
        .params("id (a built study of the model): makes the two coarser grids of a mesh study, clones of it named \"<name> · mesh ×1.41\" and \"· mesh ×2\" with its base cells √2 and 2 times as large (local refinements kept), and builds them, in one undo step; nothing runs. Run all three, then multiphysics.result.convergence."),
    CommandSpec::new("multiphysics.model.build", "Rebuild Study from the Model", crate::checked!("multiphysics.model.build", model::build))
        .doc_only().icon("refresh").contract(&TypedContract::<StudyId>::new()).output(output_schema_for::<ModelReply>)
        .params("id. Builds the case again from the design as it is now (after a model edit), in one undo step."),
    CommandSpec::new("multiphysics.model.status", "Study of the Model Status", crate::checked!("multiphysics.model.status", model::status))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<StudyId>::new()).output(output_schema_for::<ModelStatus>)
        .params("id. Whether the study's case was built from the design as it is now, or why it cannot be built."),
    CommandSpec::new("multiphysics.model.refine", "Refine Mesh Around the Model", crate::checked!("multiphysics.model.refine", model::refine))
        .doc_only().icon("mesh_body").contract(&TypedContract::<ModelRefine>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name; body (a body's name) or face: {body, face | point}; factor? 2..4 (default 2); margin_cells? 0..64 (default 1); or remove: true. Splits the cells around the target (local mesh, companion 0.9.0 or later), then fits the time step to the smallest cells. Builds the case again in one undo step."),
    CommandSpec::new("multiphysics.model.goal", "Goal on the Model", crate::checked!("multiphysics.model.goal", model::goal))
        .doc_only().icon("checkpoint").contract(&TypedContract::<ModelGoalInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name (letters, digits, underscores); kind: face_volume_flow | face_mean_pressure (with face: {body, face | point}) | point_pressure (with point_mm) | equation (with expression naming other goals) | body_max_temperature | body_mean_temperature (with body; heat on) | point_temperature (with point_mm; heat on) | global_max_speed | global_mean_speed | global_max_pressure | global_min_pressure | global_mean_pressure (whole fluid; companion 0.16.0) | global_max_fluid_temperature | global_mean_fluid_temperature | global_max_solid_temperature (heat on); or remove: true. A face goal reads the face's condition patch, the domain side it lies on, or a wall patch made on its body. Builds the case again in one undo step."),
    CommandSpec::new("multiphysics.model.heat", "Heat Transfer in the Model Study", crate::checked!("multiphysics.model.heat", model::heat))
        .doc_only().icon("settings").contract(&TypedContract::<ModelHeatSet>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision; any of enabled (heat transfer on or off), inflow_temperature_k, fluid: {specific_heat_j_per_kg_k, conductivity_w_per_m_k} (air by default). With heat on, the bodies conduct heat (conjugate heat transfer) and temperature is solved after the flow; cut cells and inlets or outlets on faces inside the domain are not available with it yet. buoyancy? (natural convection: true for air under the design's gravity, Z up; {gravity_m_per_s2, expansion_per_k, reference_temperature_k?}; false to solve heat on the settled flow; companion 0.6.0). Builds the case again in one undo step."),
    CommandSpec::new("multiphysics.model.material", "Material of Model Bodies", crate::checked!("multiphysics.model.material", model::material))
        .doc_only().icon("material").contract(&TypedContract::<ModelMaterial>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, bodies (names) or selection (its bodies as they are now); conductivity_w_per_m_k (W/(m·K)), power_w? (heat released evenly in each body), density_kg_per_m3?, specific_heat_j_per_kg_k?, max_temperature_k? (a limit reported as a margin); or remove: true. Needs heat on. Bodies without a material conduct like the starter material (1 W/(m·K)). Builds the case again in one undo step."),
    CommandSpec::new("multiphysics.model.light_heat", "Heat of Light in the Model Study", crate::checked!("multiphysics.model.light_heat", model::light_heat))
        .doc_only().icon("material").contract(&TypedContract::<ModelLightHeat>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, from (an optical or an antenna study of the same design with a run), run_id? (default the latest); or remove: true. Adds the light each body absorbed there, or the radio waves' losses in it at the antenna study's first field frequency, to its own power, so an LED's light warms the parts it falls on. Give an LED itself only the power it does not send out as light. The powers are copied: take them again after a new optical run. Needs heat on. Builds the case again in one undo step."),
    CommandSpec::new("multiphysics.model.heat_source", "Heat Source on a Model Face", crate::checked!("multiphysics.model.heat_source", model::heat_source))
        .doc_only().icon("settings").contract(&TypedContract::<ModelHeatSource>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name; face: {body, face | point}; power_w; or remove: true. Needs heat on. The power goes into the body behind the face (companion 0.15.0). Builds the case again in one undo step."),
    CommandSpec::new("multiphysics.model.thermal_face", "Thermal Condition on a Model Face", crate::checked!("multiphysics.model.thermal_face", model::thermal_face))
        .doc_only().icon("settings").contract(&TypedContract::<ModelThermalFace>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, name; face: {body, face | point} (a flat face on the domain boundary); condition: {kind: adiabatic} | {kind: temperature, temperature_k} | {kind: heat_flux, w_per_m2} | {kind: convection, h_w_per_m2_k, ambient_k}; or remove: true. Needs heat on. Builds the case again in one undo step."),
    CommandSpec::new("multiphysics.model.fan", "Fan on a Model Face", crate::checked!("multiphysics.model.fan", model::fan))
        .doc_only().icon("settings").contract(&TypedContract::<ModelFanInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision; face: {body, face | point} (a flat face of the model on the domain boundary, such as a duct's open end); curve: [[volume flow m³/s, pressure rise Pa], …] (2 to 64 points, flow rising, pressure falling); name?; total_pressure? (the curve is total pressure); or remove: true. The fan blows into the domain through that face against an outlet on the domain boundary (fan curve, companion 0.4.0). One fan per study; not with cut cells. Builds the case again in one undo step."),
    CommandSpec::new("multiphysics.model.surroundings", "Surroundings of the Model Study", crate::checked!("multiphysics.model.surroundings", model::surroundings))
        .doc_only().icon("settings").contract(&TypedContract::<ModelSurroundingsInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision; any of breeze_m_per_s (0 for still air), breeze_from: -x|+x|-y|+y (default -x), floor (a wall under the model, default true); or remove: true. For a study of the air around the model (external), Z up: the breeze comes in at its side, leaves at the opposite one, slips along the other two; the top is open, and so is the bottom without a floor. Conditions on faces of the model still win. Builds the case again in one undo step."),
    CommandSpec::new("multiphysics.model.dust", "Dust in the Model Study", crate::checked!("multiphysics.model.dust", model::dust))
        .doc_only().icon("settings").contract(&TypedContract::<ModelDustInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision; any of concentration_mg_per_m3 (all sizes), sizes: [{diameter_um, share}] (default coarse outdoor dust: 1, 2.5, 5, 10, 20 µm), density_kg_per_m3 (default 2000), particles_per_size (default 1000), max_time_s (default 3600), entry: {kind: air} (the air coming in at the domain's sides) | {kind: box, low_mm, high_mm} (air crossing into a box: put its sides inside an enclosure's walls to count what comes in through the openings), or inside_of: a body and inset_mm (that body's box shrunk by the wall, as a box entry); or remove: true. The companion follows the dust through the settled flow to where it lands (companion 0.19.0). Builds the case again in one undo step."),
    CommandSpec::new("multiphysics.model.ion_wind", "Ionic Wind in the Model Study", crate::checked!("multiphysics.model.ion_wind", model::ion_wind))
        .doc_only().icon("settings").contract(&TypedContract::<ModelIonWindInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision; any of emitters: [{body, voltage_kv, wire_diameter_mm}] (thin wires at high voltage that give off ions; drawn as bodies, taken as wires with no cell of their own, the diameter the real wire's), collectors: [{body, voltage_kv?}] (conductors the ions land on, default 0 kV), relative_air_density (Peek's δ, default 1), surface_factor (Peek's m, 0.3 to 1, default 1), grounded_sides: [left|right|bottom|top|front|back] (the others insulate); or remove: true. The companion solves the field with the ions' charge, the corona current from each wire and the push of the ions on the air, and runs the airflow with that push; it reports current, power, thrust and thrust per watt (ion_wind.json) and the field, charge and push (ion_wind.vti) (companion ionic_wind_v1). On the processor only, without cut cells. Builds the case again in one undo step."),
    CommandSpec::new("multiphysics.model.climate", "Climate of the Model Study", crate::checked!("multiphysics.model.climate", model::climate))
        .doc_only().icon("settings").contract(&TypedContract::<ModelClimateInput>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision; conditions: [{name, hours_per_year, ambient_c, dew_point_c, breeze_m_per_s?, dust_mg_per_m3?}] or seasons: [{name, low_c, high_c, dew_point_c, dust_mg_per_m3}] (each a night, morning, afternoon and evening, the warmest at 15:00, a quarter of the season's hours each, breeze and dust following the day); humid_limit_pct? (default 60: the surface humidity at which dust counts as humid); time_step_s? and air_time_s? (the condition studies' time step and air time, default 0.02 and 20 s; their runs write the results alone, no field files, companion 0.19.0); or remove: true. At most 16 conditions, at most 8760 hours. Builds the case again in one undo step."),
    CommandSpec::new("multiphysics.model.climate_studies", "Make the Climate's Studies", crate::checked!("multiphysics.model.climate_studies", model::climate_studies))
        .doc_only().icon("copy").contract(&TypedContract::<StudyId>::new()).output(output_schema_for::<ClimateStudiesReply>)
        .params("id (a study of the model with a climate): makes one study per condition, named \"<study> · <condition>\", each with the air at that condition's temperature (inflow, and natural convection's reference), its breeze and its dust, and builds them, in one undo step; nothing runs. Studies made before for this study are replaced. Run them, then multiphysics.result.climate."),
    CommandSpec::new("multiphysics.result.climate", "Climate Year Summary", crate::checked!("multiphysics.result.climate", model::climate_result))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<ClimateResultInput>::new()).output(output_schema_for::<ClimateResultReply>)
        .params("id (the climate's study); runs?: [{study (id or name), directory (a cfd-solve output folder)}] for conditions not run in this session; directory?: a new folder for climate-parts.csv, climate-deposits.csv (every deposit: place in mm, part, size, g a year, humid hours) and climate.json. Adds the condition studies' runs (each one's kept run, else its latest finished run in this session, kept for the year however many jobs follow, else its folder) over the year by their hours: dust carried in and deposited, each part's dust (g a year), the hours its coldest point is humid or below the dew point, and the hours its dust is humid. Changes nothing."),
    CommandSpec::new("multiphysics.model.adapt", "Adapt Mesh to a Model Result", crate::checked!("multiphysics.model.adapt", model::adapt))
        .doc_only().icon("mesh_body").contract(&TypedContract::<ModelAdapt>::new()).output(output_schema_for::<ModelReply>)
        .params("id, expected_revision, run_id (a kept run of the study); artifact? (default its last flow_*.vtu); field? (default the velocity); fraction? (share of cells with the largest jumps to neighbours, above 0 to 0.5, default 0.1); regions? 1..16 (default 4); factor? 2..4 (default 2); or remove: true. Replaces the study's earlier adaptive refinements (adapt_1, adapt_2, …) with boxes around the clusters of flagged cells, builds the case again in one undo step, and replies with what it found (adapted). Run again to use the finer grid."),
    CommandSpec::new("multiphysics.model.leak", "Find a Leak in the Model", crate::checked!("multiphysics.model.leak", model::leak))
        .doc_only().noundo().icon("inspect").contract(&TypedContract::<ModelLeak>::new()).output(output_schema_for::<ModelLeakReply>)
        .params("id, from, to: two faces of the model, each {body, point: [x,y,z] mm on it}, such as a face inside an enclosure and one outside it. Each end steps half a cell off its face to the fluid side. Returns the shortest path through the fluid cells of the study's built case, or connected: false when no fluid joins them. Use External with a margin so the outside has fluid."),
    CommandSpec::new("multiphysics.study.compare", "Compare Multiphysics Studies", crate::checked!("multiphysics.study.compare", compare_studies))
        .doc_only().noundo().icon("list").contract(&TypedContract::<CompareStudies>::new()).output(output_schema_for::<solidcraft_multiphysics::results::MetricTable>)
        .params("ids: studies to tabulate (empty for all). Returns every manifest metric of each study's latest retained run, aligned by name, for sweep and what-if comparison."),
];

fn parse<T: DeserializeOwned>(params: &Value) -> Result<T> {
    serde_json::from_value(params.clone()).map_err(|e| bad("", e.to_string()))
}
fn reply(value: impl Serialize) -> Result<Value> {
    serde_json::to_value(value).map_err(|e| EngineError::Other(e.to_string()))
}
fn inspect_surface(_session: &mut Session, params: &Value) -> Result<Value> {
    use solidcraft_multiphysics::mesh_diagnostics::{self, MAX_SURFACE_TRIANGLES, MAX_SURFACE_VERTICES};
    let mesh = params.get("mesh").ok_or_else(|| bad("mesh", "surface mesh is required"))?;
    for (field, limit) in [("vertices", MAX_SURFACE_VERTICES), ("triangles", MAX_SURFACE_TRIANGLES)] {
        let values = mesh.get(field).and_then(Value::as_array).ok_or_else(|| bad(field, "expected an array"))?;
        if values.len() > limit {
            return Err(bad(field, "surface exceeds inspection limits"));
        }
    }
    let input: SurfaceInput = parse(params)?;
    reply(mesh_diagnostics::inspect(&input.mesh).map_err(|error| bad("mesh", error.to_string()))?)
}
fn study_reply(study: &Study) -> Result<Value> {
    reply(StudyReply { study: StudyView::try_from(study).map_err(|e| bad("", e.to_string()))? })
}
fn selected(session: &Session, id: &str) -> Result<Study> {
    session.doc.multiphysics.study(id).cloned().ok_or_else(|| bad("", "Multiphysics study not found in this document"))
}
fn catalog(session: &mut Session, params: &Value) -> Result<Value> {
    let _: Empty = parse(params)?;
    reply(CatalogReply {
        catalog: solver_catalog().map_err(|e| bad("", e.to_string()))?,
        templates: templates().map_err(|e| bad("", e.to_string()))?,
        host_available: session.multiphysics_host_available(),
    })
}
fn list(session: &mut Session, params: &Value) -> Result<Value> {
    let _: Empty = parse(params)?;
    reply(ProjectReply { project: ProjectView::try_from(session.doc.multiphysics.as_ref()).map_err(|e| bad("", e.to_string()))? })
}
fn create(session: &mut Session, params: &Value) -> Result<Value> {
    let input: Create = parse(params)?;
    let mut project = session.doc.multiphysics.as_ref().clone();
    // Undo must never allocate an old live identity to a different study.
    project.next_id = project.next_id.max(session.multiphysics_jobs.next_study);
    let mut study = project.create(&input.template, &input.name).map_err(|e| bad("", e.to_string()))?;
    if let Some(case) = input.case {
        if case["solver"] != study.case["solver"] {
            return Err(bad("", "wizard case must use the selected template solver"));
        }
        solidcraft_multiphysics::validate_case(&case).map_err(|e| bad("", e.to_string()))?;
        study = project.update(&study.id, study.revision, &study.name, &study.question, case).map_err(|e| bad("", e.to_string()))?;
    }
    let reply = study_reply(&study)?;
    session.multiphysics_jobs.next_study = project.next_id;
    session.doc_mut().multiphysics = Arc::new(project);
    Ok(reply)
}
fn update(session: &mut Session, params: &Value) -> Result<Value> {
    let input: Update = parse(params)?;
    let mut project = session.doc.multiphysics.as_ref().clone();
    let study = project.update(&input.id, input.expected_revision, &input.name, &input.question, input.case).map_err(|e| bad("", e.to_string()))?;
    if project != *session.doc.multiphysics {
        session.doc_mut().multiphysics = Arc::new(project);
    }
    study_reply(&study)
}
fn sweep(session: &mut Session, params: &Value) -> Result<Value> {
    let input: Sweep = parse(params)?;
    let mut project = session.doc.multiphysics.as_ref().clone();
    project.next_id = project.next_id.max(session.multiphysics_jobs.next_study);
    let studies = project.sweep(&input.id, &input.pointer, &input.values).map_err(|e| bad("", e.to_string()))?;
    let views = studies.iter().map(StudyView::try_from).collect::<std::result::Result<Vec<_>, _>>().map_err(|e| bad("", e.to_string()))?;
    session.multiphysics_jobs.next_study = project.next_id;
    session.doc_mut().multiphysics = Arc::new(project);
    reply(SweepReply { studies: views })
}
fn clone_study(session: &mut Session, params: &Value) -> Result<Value> {
    let input: CloneStudy = parse(params)?;
    let mut project = session.doc.multiphysics.as_ref().clone();
    project.next_id = project.next_id.max(session.multiphysics_jobs.next_study);
    let study = project.clone_study(&input.id, &input.name).map_err(|e| bad("id", e.to_string()))?;
    let view = StudyView::try_from(&study).map_err(|e| bad("", e.to_string()))?;
    session.multiphysics_jobs.next_study = project.next_id;
    session.doc_mut().multiphysics = Arc::new(project);
    reply(CloneReply { study: view })
}
fn wizard(session: &mut Session, params: &Value) -> Result<Value> {
    let input: Wizard = parse(params)?;
    let (case, report) = solidcraft_multiphysics::wizard::enclosure_case(&input.spec).map_err(|e| bad("spec", e.to_string()))?;
    let mut project = session.doc.multiphysics.as_ref().clone();
    project.next_id = project.next_id.max(session.multiphysics_jobs.next_study);
    let study = project.create_from_case(&input.name, &input.question, case).map_err(|e| bad("", e.to_string()))?;
    let view = StudyView::try_from(&study).map_err(|e| bad("", e.to_string()))?;
    session.multiphysics_jobs.next_study = project.next_id;
    session.doc_mut().multiphysics = Arc::new(project);
    reply(WizardReply { study: view, report })
}
fn remove(session: &mut Session, params: &Value) -> Result<Value> {
    let input: StudyId = parse(params)?;
    let mut project = session.doc.multiphysics.as_ref().clone();
    project.remove(&input.id).map_err(|e| bad("", e.to_string()))?;
    session.doc_mut().multiphysics = Arc::new(project);
    reply(Removed { removed: input.id })
}
fn check(session: &mut Session, params: &Value) -> Result<Value> {
    let input: StudyId = parse(params)?;
    let study = selected(session, &input.id)?;
    reply(PreflightReply {
        validation: preflight(&study),
        host_available: session.multiphysics_host_available(),
        execution_scope: "Bounded cfd-solvers-rs 0.2.0 case, independent of CAD; full case schema checked at execution".into(),
    })
}
fn start(session: &mut Session, params: &Value) -> Result<Value> {
    let input: StudyId = parse(params)?;
    if selected(session, &input.id)?.model.is_some() {
        match model::current(session, &input.id)?.1 {
            Ok(true) => {}
            Ok(false) => {
                return Err(bad("id", "the model changed since this study's case was built; rebuild it (multiphysics.model.build) before running"));
            }
            Err(problem) => return Err(bad("id", format!("the study cannot be built from the model: {problem}"))),
        }
    }
    reply(session.start_multiphysics_run(&input.id)?)
}
fn status(session: &mut Session, params: &Value) -> Result<Value> {
    let _: Empty = parse(params)?;
    session.poll_multiphysics_jobs();
    let mut jobs = session.multiphysics_jobs();
    for job in &mut jobs {
        job.evidence = None;
    }
    reply(JobsReply { jobs })
}
fn cancel(session: &mut Session, params: &Value) -> Result<Value> {
    let input: JobId = parse(params)?;
    let mut job = session.cancel_multiphysics_run(&input.job_id)?;
    job.evidence = None;
    reply(job)
}
fn keep(session: &mut Session, params: &Value) -> Result<Value> {
    let input: JobId = parse(params)?;
    session.poll_multiphysics_jobs();
    let job =
        session.multiphysics_jobs().into_iter().find(|j| j.id == input.job_id).ok_or_else(|| bad("", "Numerical job not found in this document"))?;
    if job.stale {
        return Err(bad("", "The study changed; this historical result cannot become current evidence"));
    }
    let evidence = job.evidence.ok_or_else(|| bad("", "Wait for an admitted completed result"))?;
    let mut project = session.doc.multiphysics.as_ref().clone();
    let study = project.attach_evidence(&job.study_id, evidence.as_ref().clone()).map_err(|e| bad("", e.to_string()))?;
    if project != *session.doc.multiphysics {
        session.doc_mut().multiphysics = Arc::new(project);
    }
    study_reply(&study)
}
fn export_case(session: &mut Session, params: &Value) -> Result<Value> {
    let input: ExportCase = parse(params)?;
    let study = selected(session, &input.id)?;
    solidcraft_io::multiphysics::write_case(std::path::Path::new(&input.path), &study).map_err(|e| bad("", e.to_string()))?;
    reply(Exported { files: vec![input.path] })
}
fn export_result(session: &mut Session, params: &Value) -> Result<Value> {
    let input: ExportResult = parse(params)?;
    let study = selected(session, &input.id)?;
    let run = study.runs.iter().find(|r| r.id == input.run_id).ok_or_else(|| bad("", "Select a retained result"))?;
    let files =
        solidcraft_io::multiphysics::write_results(std::path::Path::new(&input.directory), &study, run).map_err(|e| bad("", e.to_string()))?;
    reply(Exported { files })
}
fn report_runs(session: &mut Session, params: &Value) -> Result<Value> {
    let input: ReportRuns = parse(params)?;
    if input.directory.is_none() && !input.inline {
        return Err(bad("directory", "give a new directory to write the report into, or inline: true"));
    }
    let study = selected(session, &input.id)?;
    let state = session.world_state()?;
    let parts = &session.doc.multiphysics.parts;
    let in_study: Vec<String> = match &study.model {
        Some(link) => model::bodies(&state, parts, link)?.iter().map(|b| b.name.clone()).collect(),
        None => vec![],
    };
    let report = solidcraft_multiphysics::report::build(&study, parts, &in_study, &input.run_ids).map_err(|e| bad("run_ids", e.to_string()))?;
    // A picture of each run's parts by verdict, beside a written report, where a renderer is installed.
    let pictures: Vec<Option<(String, Vec<u8>)>> = match (&input.directory, crate::capture::installed()) {
        (Some(_), Some(renderer)) => report
            .tables
            .iter()
            .enumerate()
            .map(|(i, table)| verdict_picture(session, table, &*renderer).map(|png| (format!("run-{}.png", i + 1), png)))
            .collect(),
        _ => vec![None; report.tables.len()],
    };
    let names: Vec<Option<String>> = pictures.iter().map(|p| p.as_ref().map(|(name, _)| name.clone())).collect();
    let (csv, html) = (solidcraft_multiphysics::report::to_csv(&report), solidcraft_multiphysics::report::to_html(&report, &names));
    let files = match &input.directory {
        Some(directory) => {
            let pictures: Vec<(String, Vec<u8>)> = pictures.into_iter().flatten().collect();
            solidcraft_io::multiphysics::write_report(std::path::Path::new(directory), &csv, &html, &pictures)
                .map_err(|e| bad("directory", e.to_string()))?
        }
        None => Vec::new(),
    };
    let (csv, html) = if input.inline { (Some(csv), Some(html)) } else { (None, None) };
    reply(ReportReply { runs: report.runs, files, csv, html })
}
/// Keeps a result view in a study by name (one undo step; the study's revision is unchanged, so
/// its runs stay current).
fn view_save(session: &mut Session, params: &Value) -> Result<Value> {
    let input: ViewSave = parse(params)?;
    let mut view = input.view;
    if input.ghosted_now {
        view.ghosted = session.ghosted_bodies.iter().cloned().collect();
    }
    let mut project = session.doc.multiphysics.as_ref().clone();
    let study = project.studies.iter_mut().find(|s| s.id == input.id).ok_or_else(|| bad("id", "Multiphysics study not found in this document"))?;
    let replaced = solidcraft_multiphysics::result_views::save(study, view).map_err(|e| bad("view", e.to_string()))?;
    let views = study.views.clone();
    session.doc_mut().multiphysics = Arc::new(project);
    reply(ViewsReply { views, replaced: Some(replaced) })
}
/// Puts the session where a saved view was: camera, ghosted parts, colour-by.
fn view_apply(session: &mut Session, params: &Value) -> Result<Value> {
    use solidcraft_multiphysics::setup_check::ColourBy;
    let input: ViewName = parse(params)?;
    let study = session.doc.multiphysics.study(&input.id).ok_or_else(|| bad("id", "Multiphysics study not found in this document"))?;
    let view = solidcraft_multiphysics::result_views::find(study, &input.name).map_err(|e| bad("name", e.to_string()))?.clone();
    let of_model = study.model.is_some();
    let state = session.world_state()?;
    let names: std::collections::HashSet<&str> = state.bodies.iter().map(|b| b.name.as_str()).collect();
    let (kept, missing): (Vec<String>, Vec<String>) = view.ghosted.iter().cloned().partition(|g| names.contains(g.as_str()));
    let mut notes = Vec::new();
    if let Some(c) = &view.camera {
        let home = crate::view::home_camera(session).ok();
        let up = home.as_ref().map(|h| h.up).unwrap_or_default();
        let frame = home.and_then(|h| h.frame);
        let camera = solidcraft_viewport::Camera {
            target: solidcraft_kernel::api::record::Vec3::new(c.target[0], c.target[1], c.target[2]),
            yaw: c.yaw,
            pitch: c.pitch,
            distance: c.distance,
            fov: c.fov,
            roll: c.roll,
            up,
            frame,
        };
        session.camera = Some(camera);
    }
    session.ghosted_bodies = kept.into_iter().collect();
    let ghosted = state.bodies.iter().filter(|b| session.ghosted_bodies.contains(&b.name)).map(|b| b.name.clone()).collect();
    let colouring = if view.colour_by == ColourBy::None {
        session.part_swatches.clear();
        None
    } else if !of_model {
        session.part_swatches.clear();
        notes.push("colour-by needs a study of the model; the parts keep their own looks".into());
        None
    } else {
        match parts::colour_parts(session, &input.id, view.colour_by, None) {
            Ok(colouring) => Some(colouring),
            Err(e) => {
                session.part_swatches.clear();
                notes.push(format!("the parts keep their own looks: {e}"));
                None
            }
        }
    };
    if let Some(plot) = view.plot.as_ref().filter(|p| p.part.as_ref().is_some_and(|part| !names.contains(part.as_str()))) {
        notes.push(format!("the cut plot's part {} is no longer in the design", plot.part.as_deref().unwrap_or_default()));
    }
    session.refresh_display();
    reply(ViewApplied { view, ghosted, missing, colouring, notes })
}
fn view_list(session: &mut Session, params: &Value) -> Result<Value> {
    let input: StudyId = parse(params)?;
    let study = session.doc.multiphysics.study(&input.id).ok_or_else(|| bad("id", "Multiphysics study not found in this document"))?;
    reply(ViewsReply { views: study.views.clone(), replaced: None })
}
fn view_remove(session: &mut Session, params: &Value) -> Result<Value> {
    let input: ViewName = parse(params)?;
    let mut project = session.doc.multiphysics.as_ref().clone();
    let study = project.studies.iter_mut().find(|s| s.id == input.id).ok_or_else(|| bad("id", "Multiphysics study not found in this document"))?;
    solidcraft_multiphysics::result_views::remove(study, &input.name).map_err(|e| bad("name", e.to_string()))?;
    let views = study.views.clone();
    session.doc_mut().multiphysics = Arc::new(project);
    reply(ViewsReply { views, replaced: None })
}
/// Two runs, of one study or of two studies of the model, part by part.
/// One run with a thermal report of a study of the model (`side.run_id`, or the study's latest
/// such run), its study and its component table; errors name `field`.
fn run_table(
    session: &Session,
    side: &CompareSide,
    field: &str,
) -> Result<(solidcraft_multiphysics::Study, solidcraft_multiphysics::RunEvidence, solidcraft_multiphysics::component_table::ComponentTable)> {
    let state = session.world_state()?;
    let parts = &session.doc.multiphysics.parts;
    let study = session.doc.multiphysics.study(&side.id).ok_or_else(|| bad(field, "Multiphysics study not found in this document"))?;
    let Some(link) = &study.model else { return Err(bad(field, "a study of the model has a component table; this study is not one")) };
    let run = match &side.run_id {
        Some(id) => study.runs.iter().find(|r| &r.id == id),
        None => study.runs.iter().rev().find(|r| r.artifacts.iter().any(|a| a.name == "thermal_report.json")),
    };
    let Some(run) = run.filter(|r| r.artifacts.iter().any(|a| a.name == "thermal_report.json")) else {
        return Err(bad(field, format!("study {} has no such run with a thermal report", study.name)));
    };
    let in_study: Vec<String> = model::bodies(&state, parts, link)?.iter().map(|b| b.name.clone()).collect();
    let table =
        solidcraft_multiphysics::component_table::build(study, parts, &in_study, &in_study, Some(&run.id)).map_err(|e| bad(field, e.to_string()))?;
    Ok((study.clone(), run.clone(), table))
}

/// Two runs, of one study or of two studies of the model, part by part.
fn compare_runs(session: &mut Session, params: &Value) -> Result<Value> {
    let input: CompareRuns = parse(params)?;
    let (_, _, first) = run_table(session, &input.first, "first")?;
    let (_, _, second) = run_table(session, &input.second, "second")?;
    let comparison = solidcraft_multiphysics::variants::compare(&first, &second);
    let csv = input.csv.then(|| solidcraft_multiphysics::variants::to_csv(&comparison));
    reply(CompareReply { comparison, csv })
}

/// The same study on three grids: per part, the grid convergence index of its temperature rise.
fn convergence(session: &mut Session, params: &Value) -> Result<Value> {
    use solidcraft_multiphysics::convergence;
    let input: Convergence = parse(params)?;
    let fine = run_table(session, &input.fine, "fine")?;
    let medium = run_table(session, &input.medium, "medium")?;
    let coarse = run_table(session, &input.coarse, "coarse")?;
    let cells_of = |run: &solidcraft_multiphysics::RunEvidence, field: &str| {
        convergence::grid_of(&run.input_case).map(|(_, cells)| cells).ok_or_else(|| bad(field, "the run's case has no grid to count"))
    };
    let cells = [cells_of(&fine.1, "fine")?, cells_of(&medium.1, "medium")?, cells_of(&coarse.1, "coarse")?];
    if !(cells[0] > cells[1] && cells[1] > cells[2]) {
        return Err(bad("fine", "give the runs finest grid first: each needs more cells than the next"));
    }
    let ratios = convergence::ratios(cells).ok_or_else(|| bad("fine", "the grids' cell counts are not usable"))?;
    let inflow_k = fine
        .1
        .input_case
        .pointer("/thermal/inflow_temperature_k")
        .and_then(Value::as_f64)
        .ok_or_else(|| bad("fine", "the fine run has no heat transfer: the mesh study compares the parts' temperatures"))?;
    let mut notes = Vec::new();
    for (pair, ratio) in ["fine to medium", "medium to coarse"].iter().zip(ratios) {
        if ratio < convergence::MIN_RATIO {
            notes.push(format!("the {pair} grids differ by {ratio:.2} in cell size, under the {} the method asks for", convergence::MIN_RATIO));
        }
    }
    for (name, (study, run, _)) in [("fine", &fine), ("medium", &medium), ("coarse", &coarse)] {
        if run.study_revision != study.revision {
            notes.push(format!("the {name} run was made from an earlier setup of {}", study.name));
        }
    }
    let parts = convergence::parts([&fine.2, &medium.2, &coarse.2], cells, inflow_k);
    reply(ConvergenceReply { cells, ratios, inflow_c: inflow_k - 273.15, parts, notes })
}
/// One run's parts in their verdict colours (the study's parts; the others see-through), iso and
/// fitted, as a PNG; none for a design too large to picture or a failed drawing.
fn verdict_picture(
    session: &Session,
    table: &solidcraft_multiphysics::component_table::ComponentTable,
    renderer: &crate::capture::Renderer,
) -> Option<Vec<u8>> {
    use solidcraft_geom::{Aabb3, MeshGeom};
    use solidcraft_viewport::{Camera, Rgb, Scene, SceneMesh, StandardView};
    let world = session.world_state().ok()?;
    let verdicts: std::collections::HashMap<String, Option<solidcraft_multiphysics::results::ComponentStatus>> =
        solidcraft_multiphysics::report::verdicts(table).into_iter().collect();
    let mut scene = Scene::default();
    let mut bounds = Aabb3::EMPTY;
    let mut triangles = 0usize;
    for body in world.bodies.iter().filter(|b| session.body_visible(&b.name)) {
        let mesh = body.mesh();
        triangles = triangles.saturating_add(mesh.triangles.len());
        if triangles > 400_000 {
            return None;
        }
        bounds = bounds.union(&mesh.bounds());
        // A part with a verdict is solid in its colour; one without (no limit, no result, not
        // in the study) is see-through, so an enclosure does not hide the parts inside it.
        let (color, opacity) = match verdicts.get(&body.name) {
            Some(status) => {
                let [r, g, b] = solidcraft_multiphysics::report::verdict_rgb(*status);
                let judged = matches!(status, Some(s) if *s != solidcraft_multiphysics::results::ComponentStatus::NoLimit);
                (Rgb(r, g, b), if judged { 1.0 } else { 0.25 })
            }
            None => (crate::view::colors::BODY, 0.25),
        };
        scene.meshes.push(SceneMesh { opacity, closed: body.is_closed(), ..SceneMesh::solid(mesh, color) });
    }
    if bounds.is_empty() {
        return None;
    }
    let mut camera = Camera::default();
    camera.set_view(StandardView::Iso);
    camera.fit(&solidcraft_render::view_bounds(&bounds));
    scene.radius = (bounds.diagonal() * 0.5).max(camera.half_height()).max(10.);
    scene.background = Some((crate::view::colors::BG_TOP, crate::view::colors::BG_BOTTOM));
    crate::capture::png_with(Some(renderer), &scene, &camera, 960, 640).ok().map(|png| png.bytes)
}
fn query_result(session: &mut Session, params: &Value) -> Result<Value> {
    let input: solidcraft_multiphysics::results::QueryRequest = parse(params)?;
    let answer = solidcraft_multiphysics::results::query(&session.doc.multiphysics, &input).map_err(|error| bad("query", error.to_string()))?;
    reply(answer)
}
fn compare_studies(session: &mut Session, params: &Value) -> Result<Value> {
    let input: CompareStudies = parse(params)?;
    let table =
        solidcraft_multiphysics::results::compare_studies(&session.doc.multiphysics, &input.ids).map_err(|error| bad("ids", error.to_string()))?;
    reply(table)
}
fn inspect_result(session: &mut Session, params: &Value) -> Result<Value> {
    use solidcraft_multiphysics::vtk::{self, Association};
    let input: InspectResult = parse(params)?;
    solidcraft_multiphysics::validate_artifact_name(&input.artifact).map_err(|error| bad("artifact", error.to_string()))?;
    let study = session.doc.multiphysics.study(&input.id).ok_or_else(|| bad("id", "Multiphysics study not found in this document"))?;
    let run = study.runs.iter().find(|run| run.id == input.run_id).ok_or_else(|| bad("run_id", "Select a retained result"))?;
    let artifact = run
        .artifacts
        .iter()
        .find(|artifact| artifact.name == input.artifact)
        .ok_or_else(|| bad("artifact", "Artifact is not retained in this run"))?;
    let content = if vtk::is_field_file(&input.artifact) {
        let grid = vtk::parse_vtu(&artifact.text).map_err(|error| bad("artifact", error.to_string()))?;
        let cell_types = grid.cell_types.iter().copied().collect::<std::collections::BTreeSet<_>>().into_iter().collect();
        ResultInspectionContent::Vtu {
            points: grid.points.len(),
            cells: grid.offsets.len(),
            connectivity_indices: grid.connectivity.len(),
            cell_types,
            fields: grid
                .fields
                .into_iter()
                .map(|field| ResultField {
                    name: field.name,
                    association: match field.association {
                        Association::Point => "point",
                        Association::Cell => "cell",
                    }
                    .into(),
                    data_type: field.data_type,
                    components: field.components,
                    tuples: field.values.len() / field.components,
                })
                .collect(),
        }
    } else if input.artifact.ends_with(".pvd") {
        let frames = vtk::parse_pvd(&artifact.text)
            .map_err(|error| bad("artifact", error.to_string()))?
            .into_iter()
            .map(|frame| {
                let retained = run.artifacts.iter().any(|item| item.name == frame.file);
                ResultFrame { coordinate: frame.coordinate, file: frame.file, part: frame.part, retained }
            })
            .collect();
        ResultInspectionContent::Pvd { frames }
    } else {
        return Err(bad("artifact", "Choose a retained ASCII VTU, VTI or PVD artifact"));
    };
    let hash = solidcraft_multiphysics::case_hash(&study.case).map_err(|error| bad("id", error.to_string()))?;
    reply(ResultInspection {
        id: input.id,
        run_id: input.run_id,
        artifact: input.artifact,
        captured_study_revision: run.study_revision,
        current_study_revision: study.revision,
        case_hash: run.case_hash.clone(),
        stale: run.study_revision != study.revision || run.case_hash != hash,
        content,
    })
}

fn import_components(session: &mut Session, params: &Value) -> Result<Value> {
    let input: ComponentImport = parse(params)?;
    let quality = match input.quality.as_deref() {
        None => solidcraft_io::MeshQuality::default(),
        Some(name) => solidcraft_io::MeshQuality::from_name(name).ok_or_else(|| bad("quality", "quality must be standard, fine or finest"))?,
    };
    let state = session.world_state()?;
    let painted = session.doc.painted(&state);
    let files = solidcraft_io::export_obj(&painted, &input.bodies, "components.mtl", quality).map_err(|e| bad("bodies", e.to_string()))?;
    reply(solidcraft_multiphysics::case_scene::import_components(&input.case, &files.obj, &input.options).map_err(|e| bad("", e.to_string()))?)
}

fn cad_bodies(session: &mut Session, _: &Value) -> Result<Value> {
    let state = session.world_state()?;
    reply(CadBodies { bodies: state.bodies.iter().map(|body| body.name.clone()).collect() })
}

fn fans_list(_: &mut Session, params: &Value) -> Result<Value> {
    use solidcraft_multiphysics::fans;
    let input: FanList = parse(params)?;
    if let Some(id) = &input.id
        && fans::fan(id).is_none()
    {
        return Err(bad("multiphysics.fans.list", format!("there is no fan {id} in the database")));
    }
    if let Some(rpm) = input.rpm
        && !(fans::SPEED_RANGE.0..=fans::SPEED_RANGE.1).contains(&rpm)
    {
        return Err(bad("multiphysics.fans.list", format!("a speed from {} to {} rpm", fans::SPEED_RANGE.0, fans::SPEED_RANGE.1)));
    }
    let entries = fans::FANS
        .iter()
        .filter(|fan| input.id.as_deref().is_none_or(|id| id == fan.id))
        .map(|fan| FanEntry {
            id: fan.id.into(),
            name: fan.name.into(),
            kind: fan.kind.into(),
            diameter_mm: fan.diameter_mm,
            hub_mm: fan.hub_mm,
            rated_rpm: fan.rated_rpm,
            curve: fan.curve.to_vec(),
            rpm: input.rpm,
            curve_at_rpm: input.rpm.and_then(|rpm| fan.curve_at(rpm)),
        })
        .collect();
    reply(FanListReply {
        fans: entries,
        note: "Representative curves of fans of their kind and size, for early studies; not a maker's data. Use the curve of the fan you fit.".into(),
    })
}

fn prepare_feature(_: &mut Session, params: &Value) -> Result<Value> {
    let input: FeaturePrepare = parse(params)?;
    reply(
        solidcraft_multiphysics::authoring::prepare_feature_with_options(&input.case, input.kind, &input.name, input.replace_fan_patch_conditions)
            .map_err(|e| bad("", e.to_string()))?,
    )
}
