use super::*;
use cad_geom::det::DetMath as _;
use serde_json::{Value, json};
use solidcraft_multiphysics::{Artifact, RunEvidence, SOLVER_REVISION, SOLVER_VERSION};
use std::sync::{
    Arc, Mutex,
    atomic::{AtomicUsize, Ordering},
};

#[test]
fn surface_inspection_command_reports_connectivity_and_rejects_bad_indices() {
    let mut session = Session::default();
    let mesh = json!({"vertices":[[0.,0.,0.],[1.,0.,0.],[0.,1.,0.]],"triangles":[[0,1,2]]});
    let report = session.execute("multiphysics.surface.inspect", &json!({"mesh":mesh})).unwrap();
    assert_eq!(report["boundary_edges"], 3);
    assert_eq!(report["indexed_edge_pairing_complete"], false);
    let bad = json!({"vertices":[[0.,0.,0.]],"triangles":[[0,1,2]]});
    assert!(session.execute("multiphysics.surface.inspect", &json!({"mesh":bad})).is_err());
}

#[derive(Default)]
struct FakeHost {
    requests: Arc<Mutex<Vec<FrozenRun>>>,
    outcome: Arc<Mutex<Option<Outcome>>>,
    cancellations: Arc<AtomicUsize>,
    progress: Arc<Mutex<Option<JobProgress>>>,
}
struct FakeJob {
    outcome: Arc<Mutex<Option<Outcome>>>,
    cancellations: Arc<AtomicUsize>,
    progress: Arc<Mutex<Option<JobProgress>>>,
}
impl Host for FakeHost {
    fn start(&self, request: FrozenRun) -> std::result::Result<Box<dyn Job>, String> {
        self.requests.lock().unwrap().push(request);
        Ok(Box::new(FakeJob { outcome: self.outcome.clone(), cancellations: self.cancellations.clone(), progress: self.progress.clone() }))
    }
}
impl Job for FakeJob {
    fn poll(&mut self) -> Option<Outcome> {
        self.outcome.lock().unwrap().take()
    }
    fn cancel(&mut self) {
        self.cancellations.fetch_add(1, Ordering::SeqCst);
    }
    fn progress(&self) -> Option<JobProgress> {
        self.progress.lock().unwrap().clone()
    }
}
fn evidence(request: &FrozenRun) -> RunEvidence {
    let manifest = json!({"schema":"cfd-solvers-rs/run/1","rust_port_version":SOLVER_VERSION,"upstream_revision":SOLVER_REVISION,
        "backend":"native_rust_serial_cpu","complete_clone":false,"execution_completed":true,"solver":request.study.case["solver"],
        "linear_solver_converged":true,"steady_state_converged":null,"metrics":{"residual_rms":0.0},"files":["solution.csv","manifest.json"],"case":request.study.case});
    RunEvidence {
        id: request.id.clone(),
        study_revision: request.study.revision,
        case_hash: request.case_hash.clone(),
        input_case: request.study.case.clone(),
        artifacts: vec![
            Artifact { name: "solution.csv".into(), text: "x_m,potential\n0,0\n0.5,0.25\n1,0\n".into() },
            Artifact { name: "manifest.json".into(), text: serde_json::to_string_pretty(&manifest).unwrap() },
        ],
        manifest,
    }
}
fn create(s: &mut Session) -> String {
    s.execute("multiphysics.study.create", &json!({"template":"poisson1d","name":"Potential study"})).unwrap()["study"]["id"].as_str().unwrap().into()
}
fn update(s: &mut Session, id: &str) {
    let study = s.doc.multiphysics.study(id).unwrap().clone();
    let mut case = study.case;
    case["source"] = json!(3.0);
    s.execute(
        "multiphysics.study.update",
        &json!({"id":id,"expected_revision":study.revision,"name":study.name,"question":"What is the maximum potential?","case":case}),
    )
    .unwrap();
}
fn setup() -> (Session, Arc<FakeHost>, String) {
    let mut s = Session::default();
    let host = Arc::new(FakeHost::default());
    s.set_multiphysics_host(Some(host.clone()));
    let id = create(&mut s);
    (s, host, id)
}
fn complete(s: &mut Session, host: &FakeHost) {
    let request = host.requests.lock().unwrap().last().unwrap().clone();
    *host.outcome.lock().unwrap() = Some(Outcome::Completed(evidence(&request)));
    s.poll_multiphysics_jobs();
}

#[test]
fn authoring_is_atomic_undoable_and_portable_without_geometry_evaluation() {
    let mut s = Session::default();
    let id = create(&mut s);
    let initial = s.doc.clone();
    assert_eq!(s.undo.len(), 1);
    let evaluations = s.evaluations;
    update(&mut s, &id);
    assert_eq!(s.doc.multiphysics.study(&id).unwrap().revision, 2);
    assert_eq!(s.undo.len(), 2);
    assert_eq!(s.evaluations, evaluations);
    let after = s.doc.clone();
    assert!(s.execute("multiphysics.study.update", &json!({"id":id,"expected_revision":1,"name":"stale","question":"","case":{}})).is_err());
    assert_eq!(s.doc, after);
    s.execute("edit.undo", &json!({})).unwrap();
    assert_eq!(s.doc.multiphysics, initial.multiphysics);
    s.execute("edit.redo", &json!({})).unwrap();
    assert_eq!(s.doc.multiphysics, after.multiphysics);
    let packed = solidcraft_io::write_design_container(&s.doc).unwrap();
    assert_eq!(solidcraft_io::read_design(&packed).unwrap().multiphysics, s.doc.multiphysics);
    assert!(solidcraft_doc::Document::from_json(&solidcraft_doc::Document::new("Old").to_json()).unwrap().multiphysics.is_empty());
}
#[test]
fn undo_does_not_reuse_study_identity_and_failed_apply_does_not_create_history() {
    let mut s = Session::default();
    let first = create(&mut s);
    s.execute("edit.undo", &json!({})).unwrap();
    let second = create(&mut s);
    assert_ne!(first, second);
    let before = s.doc.clone();
    let history = s.undo.len();
    assert!(
        s.execute(
            "multiphysics.study.update",
            &json!({"id":second,"expected_revision":1,"name":"valid","question":"","case":{"solver":"poisson1d","elements":10000000}})
        )
        .is_err()
    );
    assert_eq!(s.doc, before);
    assert_eq!(s.undo.len(), history);
}
#[test]
fn results_keep_only_current_evidence_and_artifacts_survive_reopen() {
    let (mut s, host, id) = setup();
    let job = s.execute("multiphysics.run.start", &json!({"id":id})).unwrap();
    assert_eq!(job["state"], "running");
    complete(&mut s, &host);
    assert_eq!(s.multiphysics_jobs()[0].state, "succeeded");
    s.execute("multiphysics.run.keep", &json!({"job_id":job["id"]})).unwrap();
    assert_eq!(s.doc.multiphysics.study(&id).unwrap().runs.len(), 1);
    assert_eq!(solidcraft_io::read_design(&solidcraft_io::write_design_container(&s.doc).unwrap()).unwrap().multiphysics, s.doc.multiphysics);
    update(&mut s, &id);
    assert!(s.multiphysics_jobs()[0].stale);
    assert!(s.execute("multiphysics.run.keep", &json!({"job_id":job["id"]})).is_err());
    assert_eq!(s.doc.multiphysics.study(&id).unwrap().runs.len(), 1);
    // A design opened again counts its runs from one again: the next run still gets a name
    // of its own, so it can be kept beside the one the design holds.
    s.multiphysics_jobs.next_run = 0;
    let again = s.execute("multiphysics.run.start", &json!({"id":id})).unwrap();
    assert_ne!(again["id"], job["id"]);
    complete(&mut s, &host);
    s.execute("multiphysics.run.keep", &json!({"job_id":again["id"]})).unwrap();
    assert_eq!(s.doc.multiphysics.study(&id).unwrap().runs.len(), 2);
}
#[test]
fn running_jobs_report_the_solvers_progress_until_they_end() {
    let (mut s, host, id) = setup();
    s.execute("multiphysics.run.start", &json!({"id":id})).unwrap();
    s.poll_multiphysics_jobs();
    assert_eq!(s.multiphysics_jobs()[0].progress, None);
    let goal = GoalProgress { name: "Outlet flow".into(), value: Some(0.25), unit: "m^3/s".into(), converged: false };
    let progress = JobProgress { step: 40, steps: 200, goals: vec![goal] };
    *host.progress.lock().unwrap() = Some(progress.clone());
    s.poll_multiphysics_jobs();
    assert_eq!(s.multiphysics_jobs()[0].progress, Some(progress));
    complete(&mut s, &host);
    assert_eq!(s.multiphysics_jobs()[0].state, "succeeded");
    assert_eq!(s.multiphysics_jobs()[0].progress, None);
}
#[test]
fn cancellation_rejects_late_completion_and_document_replacement_retires_workers() {
    let (mut s, host, id) = setup();
    let job = s.execute("multiphysics.run.start", &json!({"id":id})).unwrap();
    s.execute("multiphysics.run.cancel", &json!({"job_id":job["id"]})).unwrap();
    assert_eq!(s.multiphysics_jobs()[0].state, "cancelling");
    complete(&mut s, &host);
    assert_eq!(s.multiphysics_jobs()[0].state, "cancelled");
    assert!(s.multiphysics_jobs()[0].evidence.is_none());
    s.execute("multiphysics.run.start", &json!({"id":id})).unwrap();
    let cancelled = host.cancellations.load(Ordering::SeqCst);
    s.execute("file.new", &json!({"name":"Another design"})).unwrap();
    assert!(s.multiphysics_jobs().is_empty());
    assert!(s.multiphysics_host_available());
    assert!(host.cancellations.load(Ordering::SeqCst) > cancelled);
}
#[test]
fn forged_worker_identity_and_changed_study_never_attach() {
    let (mut s, host, id) = setup();
    s.execute("multiphysics.run.start", &json!({"id":id})).unwrap();
    let request = host.requests.lock().unwrap().last().unwrap().clone();
    let mut forged = evidence(&request);
    forged.id = "other-worker".into();
    *host.outcome.lock().unwrap() = Some(Outcome::Completed(forged));
    s.poll_multiphysics_jobs();
    assert_eq!(s.multiphysics_jobs()[0].state, "failed");
    assert!(s.multiphysics_jobs()[0].evidence.is_none());
    s.execute("multiphysics.run.start", &json!({"id":id})).unwrap();
    update(&mut s, &id);
    complete(&mut s, &host);
    let last = s.multiphysics_jobs().pop().unwrap();
    assert!(last.stale);
    assert!(s.execute("multiphysics.run.keep", &json!({"job_id":last.id})).is_err());
}
#[test]
fn exports_respect_agent_scope_and_preserve_historical_inputs() {
    let (mut s, host, id) = setup();
    let job = s.execute("multiphysics.run.start", &json!({"id":id})).unwrap();
    let original = host.requests.lock().unwrap().last().unwrap().study.case.clone();
    complete(&mut s, &host);
    s.execute("multiphysics.run.keep", &json!({"job_id":job["id"]})).unwrap();
    update(&mut s, &id);
    let base = std::env::temp_dir().join(format!("solidcraft-mp-export-{}-{}", std::process::id(), s.uid));
    std::fs::create_dir_all(base.join("allowed")).unwrap();
    solidcraft_io::vfs::scoped(Some(solidcraft_io::vfs::PathScope::new([base.join("allowed")])), || {
        assert!(s.execute("multiphysics.case.export", &json!({"id":id,"path":base.join("outside.json")})).is_err());
        let output = base.join("allowed/result");
        s.execute("multiphysics.result.export", &json!({"id":id,"run_id":job["id"],"directory":output})).unwrap();
        let back: Value = serde_json::from_slice(&std::fs::read(output.join("case.json")).unwrap()).unwrap();
        assert_eq!(back, original);
        assert!(output.join("manifest.json").is_file());
        assert!(output.join("solution.csv").is_file());
        assert!(!output.join("state.pvsm").exists());
        assert!(s.execute("multiphysics.result.export", &json!({"id":id,"run_id":job["id"],"directory":output})).is_err());
    });
    std::fs::remove_dir_all(base).unwrap();
}
#[test]
fn missing_companion_and_scratch_sessions_cannot_launch_work() {
    let mut s = Session::default();
    let id = create(&mut s);
    assert!(s.execute("multiphysics.run.start", &json!({"id":id})).is_err());
    let host = Arc::new(FakeHost::default());
    s.set_multiphysics_host(Some(host.clone()));
    assert!(s.scratch().execute("multiphysics.run.start", &json!({"id":id})).is_err());
    assert!(host.requests.lock().unwrap().is_empty());
}

#[test]
fn command_replies_keep_authoring_and_run_metadata_without_dataset_bytes() {
    let (mut session, host, id) = setup();
    let job = session.execute("multiphysics.run.start", &json!({"id":id})).unwrap();
    complete(&mut session, &host);
    let kept = session.execute("multiphysics.run.keep", &json!({"job_id":job["id"]})).unwrap();
    assert_eq!(kept["study"]["id"], id);
    assert_eq!(kept["study"]["case"]["solver"], "poisson1d");
    let retained = &kept["study"]["runs"][0];
    assert_eq!(retained["id"], job["id"]);
    assert_eq!(retained["artifact_count"], 2);
    assert_eq!(retained["execution_completed"], true);
    assert_eq!(retained["linear_solver_converged"], true);
    assert!(retained["steady_state_converged"].is_null());
    assert_eq!(retained["stale"], false);
    assert!(retained.get("manifest").is_none());
    assert!(retained.get("artifacts").is_none());
    assert!(!serde_json::to_string(&kept).unwrap().contains("0.5,0.25"));
    let listing = session.execute("multiphysics.study.list", &json!({})).unwrap();
    let listed = &listing["project"]["studies"][0];
    assert_eq!(listed["name"], "Potential study");
    assert_eq!(listed["solver"], "poisson1d");
    assert_eq!(listed["case_hash"].as_str().unwrap().len(), 64);
    assert!(listed.get("case").is_none());
    assert_eq!(listed["runs"][0]["artifact_count"], 2);
    assert!(!serde_json::to_string(&listing).unwrap().contains("0.5,0.25"));
    update(&mut session, &id);
    let listing = session.execute("multiphysics.study.list", &json!({})).unwrap();
    assert_eq!(listing["project"]["studies"][0]["runs"][0]["stale"], true);
}

#[test]
fn retained_result_inspection_reports_original_field_associations_without_dataset_bytes() {
    let (mut session, host, id) = setup();
    let job = session.execute("multiphysics.run.start", &json!({"id":id})).unwrap();
    let request = host.requests.lock().unwrap().last().unwrap().clone();
    let mut run = evidence(&request);
    let vtu = r#"<VTKFile type="UnstructuredGrid"><UnstructuredGrid><Piece NumberOfPoints="2" NumberOfCells="1"><PointData><DataArray type="Float64" Name="potential" format="ascii">0 0.25</DataArray></PointData><CellData><DataArray type="Float64" Name="flux" NumberOfComponents="2" format="ascii">2 3</DataArray></CellData><Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">0 0 0 1 0 0</DataArray></Points><Cells><DataArray type="Int64" Name="connectivity" format="ascii">0 1</DataArray><DataArray type="Int64" Name="offsets" format="ascii">2</DataArray><DataArray type="UInt8" Name="types" format="ascii">3</DataArray></Cells></Piece></UnstructuredGrid></VTKFile>"#;
    let pvd = r#"<VTKFile type="Collection"><Collection><DataSet timestep="2.5" part="0" file="solution.vtu"/><DataSet timestep="3.5" part="1" file="missing.vtu"/></Collection></VTKFile>"#;
    run.artifacts.push(Artifact { name: "solution.vtu".into(), text: vtu.into() });
    run.artifacts.push(Artifact { name: "series.pvd".into(), text: pvd.into() });
    run.artifacts.push(Artifact { name: "invalid.vtu".into(), text: "<invalid/>".into() });
    // Sound levels and mode shapes come as image data.
    let vti = r#"<VTKFile type="ImageData"><ImageData WholeExtent="0 2 0 1 0 1" Origin="0 0 0" Spacing="1 1 1"><Piece Extent="0 2 0 1 0 1"><CellData><DataArray type="Float32" Name="mode_1" format="ascii">0.5 1</DataArray></CellData></Piece></ImageData></VTKFile>"#;
    run.artifacts.push(Artifact { name: "modes.vti".into(), text: vti.into() });
    run.manifest["files"] = json!(["solution.csv", "manifest.json", "solution.vtu", "series.pvd", "invalid.vtu", "modes.vti"]);
    run.artifacts.iter_mut().find(|artifact| artifact.name == "manifest.json").unwrap().text = serde_json::to_string_pretty(&run.manifest).unwrap();
    *host.outcome.lock().unwrap() = Some(Outcome::Completed(run));
    session.poll_multiphysics_jobs();
    session.execute("multiphysics.run.keep", &json!({"job_id":job["id"]})).unwrap();
    let history = session.undo.len();
    let inspect = |artifact: &str| json!({"id":id,"run_id":job["id"],"artifact":artifact});
    let grid = session.execute("multiphysics.result.inspect", &inspect("solution.vtu")).unwrap();
    assert_eq!(grid["content"]["format"], "vtu");
    assert_eq!(grid["content"]["points"], 2);
    assert_eq!(grid["content"]["cells"], 1);
    assert_eq!(grid["content"]["cell_types"], json!([3]));
    assert_eq!(grid["content"]["fields"][0]["association"], "point");
    assert_eq!(grid["content"]["fields"][1]["association"], "cell");
    assert_eq!(grid["content"]["fields"][1]["components"], 2);
    assert_eq!(grid["content"]["fields"][1]["tuples"], 1);
    assert!(grid["content"]["fields"][0].get("values").is_none());
    assert!(grid["content"]["fields"][0].get("units").is_none());
    let image = session.execute("multiphysics.result.inspect", &inspect("modes.vti")).unwrap();
    assert_eq!(image["content"]["cells"], 2);
    assert_eq!(image["content"]["fields"][0]["name"], "mode_1");
    let collection = session.execute("multiphysics.result.inspect", &inspect("series.pvd")).unwrap();
    assert_eq!(collection["content"]["frames"][0]["coordinate"], 2.5);
    assert_eq!(collection["content"]["frames"][0]["retained"], true);
    assert_eq!(collection["content"]["frames"][1]["retained"], false);
    assert!(session.execute("multiphysics.result.inspect", &inspect("invalid.vtu")).is_err());
    assert!(session.execute("multiphysics.result.inspect", &inspect("solution.csv")).is_err());
    assert!(session.execute("multiphysics.result.inspect", &inspect("missing.vtu")).is_err());
    assert_eq!(session.undo.len(), history, "inspection is read-only");
    update(&mut session, &id);
    let historical = session.execute("multiphysics.result.inspect", &inspect("solution.vtu")).unwrap();
    assert_eq!(historical["stale"], true);
    assert_eq!(historical["captured_study_revision"], request.study.revision);
}

#[test]
fn newer_design_keeps_unknown_numerical_evidence_while_current_format_rejects_it() {
    let (mut session, host, id) = setup();
    session.execute("multiphysics.run.start", &json!({"id":id})).unwrap();
    let request = host.requests.lock().unwrap().last().unwrap().clone();
    let mut future = evidence(&request);
    future.manifest["rust_port_version"] = json!("99.0.0");
    let manifest = serde_json::to_string_pretty(&future.manifest).unwrap();
    future.artifacts.iter_mut().find(|artifact| artifact.name == "manifest.json").unwrap().text = manifest;
    let mut raw = serde_json::to_value(session.doc.as_ref()).unwrap();
    raw["name"] = json!("CAD with future numerical evidence");
    raw["params"] = json!([{"name":"part_length","expr":"10","unit":"mm","model":false}]);
    raw["multiphysics"]["studies"][0]["runs"] = json!([future]);
    let original_section = raw["multiphysics"].clone();
    assert!(solidcraft_doc::Document::from_json(&serde_json::to_string(&raw).unwrap()).is_err());
    raw["format"] = json!("solidcraft/9999");
    let opened = solidcraft_doc::Document::from_json(&serde_json::to_string(&raw).unwrap()).unwrap();
    assert!(opened.multiphysics.is_empty());
    assert_eq!(opened.name, "CAD with future numerical evidence");
    assert_eq!(opened.params[0].name, "part_length");
    assert_eq!(opened.params[0].expr, "10");
    assert!(opened.newer_file.as_ref().unwrap().warnings().iter().any(|warning| warning.contains("multiphysics")));
    assert_eq!(serde_json::from_str::<Value>(&opened.to_json()).unwrap()["multiphysics"], original_section);
    let container = solidcraft_io::write_design_container(&opened).unwrap();
    let reopened = solidcraft_io::read_design(&container).unwrap();
    assert!(reopened.multiphysics.is_empty());
    assert_eq!(reopened.name, opened.name);
    assert_eq!(reopened.params, opened.params);
    assert_eq!(serde_json::from_str::<Value>(&reopened.to_json()).unwrap()["multiphysics"], original_section);
}

#[test]
fn reference_feature_prepare_and_wizard_creation_preserve_atomic_history() {
    let mut s = Session::default();
    let case = solidcraft_multiphysics::Project::default().create("flow-channel", "Base").unwrap().case;
    let document = s.doc.clone();
    let undo = s.undo.len();
    let prepared = s.execute("multiphysics.case.feature.prepare", &json!({"case":case,"kind":"porous","name":"filter"})).unwrap();
    assert!(Arc::ptr_eq(&document, &s.doc));
    assert_eq!(s.undo.len(), undo);
    assert!(s.multiphysics_jobs().is_empty());
    let mut invalid = case.clone();
    invalid["mesh"]["dimensions"] = json!([u64::MAX, u64::MAX, 2]);
    for rejected in [invalid, json!({"solver":"poisson1d","cells":8})] {
        assert!(s.execute("multiphysics.study.create", &json!({"template":"flow-channel","name":"Rejected","case":rejected})).is_err());
        assert_eq!(*s.doc, *document);
        assert_eq!(s.undo.len(), undo);
    }
    let reply = s.execute("multiphysics.study.create", &json!({"template":"flow-channel","name":"Reviewed","case":prepared["case"]})).unwrap();
    assert_eq!(reply["study"]["id"], "mp-study-1", "failed creation must not allocate identities");
    assert_eq!(s.doc.multiphysics.studies[0].case, prepared["case"]);
    assert_eq!(s.undo.len(), undo + 1);
    s.execute("edit.undo", &json!({})).unwrap();
    assert!(s.doc.multiphysics.studies.is_empty());
    s.execute("edit.redo", &json!({})).unwrap();
    assert_eq!(s.doc.multiphysics.studies[0].case, prepared["case"]);
    let saved = solidcraft_io::write_design_container(&s.doc).unwrap();
    let reopened = solidcraft_io::read_design(&saved).unwrap();
    assert_eq!(reopened.multiphysics, s.doc.multiphysics);
}

/// The engineering database's fans come with their curves, at a speed asked for by the fan
/// laws; an unknown fan or a speed out of range is refused, and the design is not touched.
#[test]
fn database_fans_are_listed_with_their_curves_at_the_speed_asked() {
    let mut s = Session::default();
    let all = s.execute("multiphysics.fans.list", &json!({})).unwrap();
    assert!(all["fans"].as_array().is_some_and(|fans| fans.len() >= 2), "{all}");
    let one = s.execute("multiphysics.fans.list", &json!({"id":"axial_300_industrial","rpm":1400})).unwrap();
    let fan = &one["fans"][0];
    assert_eq!(one["fans"].as_array().map(Vec::len), Some(1));
    let (rated, half) = (fan["curve"][1].clone(), fan["curve_at_rpm"][1].clone());
    let at = |v: &Value, i: usize| v[i].as_f64().unwrap_or(f64::NAN);
    assert!((at(&half, 0) - at(&rated, 0) / 2.0).abs() < 1e-12 && (at(&half, 1) - at(&rated, 1) / 4.0).abs() < 1e-9, "{fan}");
    for bad in [json!({"id":"no_such_fan"}), json!({"rpm":0}), json!({"rpm":1e9}), json!({"size":3})] {
        assert!(s.execute("multiphysics.fans.list", &bad).is_err(), "{bad}");
    }
    assert!(s.undo.is_empty());
}

#[test]
fn cad_bodies_become_case_parts_without_touching_the_document() {
    let mut s = Session::default();
    s.execute("solid.box", &json!({"length":20,"width":10,"height":10})).unwrap();
    let names = s.execute("multiphysics.cad.bodies", &json!({})).unwrap()["bodies"].clone();
    let body = names[0].as_str().unwrap().to_string();
    let case = solidcraft_multiphysics::Project::default().create("flow-channel", "Base").unwrap().case;
    let document = s.doc.clone();
    let undo = s.undo.len();
    let reply = s
        .execute(
            "multiphysics.case.component.import",
            &json!({"case":case,"bodies":[body],"options":{"fit_domain":true,"margin_mm":10.0,"cell_mm":5.0}}),
        )
        .unwrap();
    assert!(Arc::ptr_eq(&document, &s.doc));
    assert_eq!(s.undo.len(), undo);
    assert_eq!(reply["edit"]["issues"], json!([]), "{reply}");
    // A box is a grid block; 20 × 10 × 10 mm plus 10 mm each side in 5 mm cells.
    assert_eq!(reply["parts"][0][1], "obstacle");
    let dimensions: Vec<u64> = serde_json::from_value(reply["edit"]["case"]["mesh"]["dimensions"].clone()).unwrap();
    let mut sorted = dimensions.clone();
    sorted.sort();
    assert_eq!(sorted, [6, 6, 8]);
    assert_eq!(reply["edit"]["case"]["obstacles"][0]["min"], json!([2, 2, 2]));
    assert_eq!(reply["edit"]["case"]["obstacles"][0]["max"], json!(dimensions.iter().map(|n| n - 2).collect::<Vec<_>>()));
    assert!(s.execute("multiphysics.case.component.import", &json!({"case":case,"bodies":["missing"]})).is_err());
}

/// A square duct along x: 100 mm long, 40 × 40 mm outside, 4 mm walls, open at both ends.
fn duct_session() -> Session {
    let mut s = Session::default();
    s.execute("solid.box", &json!({"length":100,"width":40,"height":40,"center":[50,20,20],"body_name":"Duct"})).unwrap();
    s.execute("solid.box", &json!({"length":120,"width":32,"height":32,"center":[50,20,20],"operation":"cut"})).unwrap();
    s
}

#[test]
fn a_study_of_the_model_builds_from_the_design_and_follows_its_edits() {
    let mut s = duct_session();
    let reply = s.execute("multiphysics.model.create", &json!({"name":"Duct flow","cell_mm":4.0})).unwrap();
    let id = reply["study"]["id"].as_str().unwrap().to_string();
    // The domain is the duct's exact box in 4 mm cells, and its 4 mm walls are one cell each,
    // so the grid holds the duct's 100 × (40² − 32²) = 57 600 mm³ exactly.
    assert_eq!(reply["study"]["case"]["mesh"]["dimensions"], json!([25, 10, 10]), "{reply}");
    assert!((reply["solid_fraction"].as_f64().unwrap() - 1.0).abs() < 1e-6, "{reply}");
    assert_eq!(reply["study"]["model"]["analysis"], "internal");
    let revision = |s: &Session| s.doc.multiphysics.study(&id).unwrap().revision;
    // Conditions go on the duct's end faces, picked by a point on each.
    let inlet = json!({"id":id,"expected_revision":revision(&s),"name":"Inlet","face":{"body":"Duct","point":[0.0,20.0,2.0]},"role":{"kind":"inlet","speed_m_per_s":0.5}});
    s.execute("multiphysics.model.condition", &inlet).unwrap();
    let outlet = json!({"id":id,"expected_revision":revision(&s),"name":"Outlet","face":{"body":"Duct","point":[100.0,20.0,2.0]},"role":{"kind":"outlet","pressure_m2_per_s2":0.0}});
    let reply = s.execute("multiphysics.model.condition", &outlet).unwrap();
    assert_eq!(reply["placed"], json!([["Inlet", "left"], ["Outlet", "right"]]), "{reply}");
    assert_eq!(reply["notes"], json!([]), "{reply}");
    // A face inside the domain (the channel's wall at y = 4 mm) becomes a patch on the duct
    // itself: exactly its triangles, every one on that plane.
    let inside = json!({"id":id,"expected_revision":revision(&s),"name":"Side","face":{"body":"Duct","point":[50.0,4.0,20.0]},"role":{"kind":"outlet","pressure_m2_per_s2":0.0}});
    let side = s.execute("multiphysics.model.condition", &inside).unwrap();
    assert_eq!(side["placed"][2], json!(["Side", "Side"]), "{side}");
    let condition = &side["study"]["case"]["face_conditions"][0];
    assert_eq!(condition["body"], "Duct");
    let body = side["study"]["case"]["bodies"].as_array().unwrap().iter().find(|b| b["name"] == "Duct").unwrap().clone();
    let triangles = condition["triangles"].as_array().unwrap();
    assert!(!triangles.is_empty());
    for t in triangles {
        for v in body["triangles"][t.as_u64().unwrap() as usize].as_array().unwrap() {
            // Case coordinates are metres from the domain origin at the duct's corner.
            let y = body["vertices"][v.as_u64().unwrap() as usize][1].as_f64().unwrap();
            assert!((y - 0.004).abs() < 1e-9, "triangle {t} leaves the face: y = {y}");
        }
    }
    // Remove it again: the two end conditions stay.
    let remove = json!({"id":id,"expected_revision":revision(&s),"name":"Side","remove":true});
    assert_eq!(s.execute("multiphysics.model.condition", &remove).unwrap()["placed"], reply["placed"]);
    // The case matches the model; editing the design makes it out of date and Run refuses.
    assert_eq!(s.execute("multiphysics.model.status", &json!({"id":id})).unwrap()["current"], true);
    s.execute("solid.box", &json!({"length":10,"width":10,"height":10,"center":[50,60,20],"operation":"new","body_name":"Block"})).unwrap();
    let status = s.execute("multiphysics.model.status", &json!({"id":id})).unwrap();
    assert_eq!(status["current"], false, "{status}");
    let why = s.execute("multiphysics.run.start", &json!({"id":id})).unwrap_err().to_string();
    assert!(why.contains("model changed"), "{why}");
    // Building again takes the new body in (the box now reaches y = 65 mm) and is undoable.
    let rebuilt = s.execute("multiphysics.model.build", &json!({"id":id})).unwrap();
    assert_eq!(s.execute("multiphysics.model.status", &json!({"id":id})).unwrap()["current"], true);
    assert_ne!(rebuilt["study"]["case"]["mesh"], reply["study"]["case"]["mesh"]);
    s.execute("edit.undo", &json!({})).unwrap();
    assert_eq!(s.doc.multiphysics.study(&id).unwrap().case, reply["study"]["case"]);
    // The link and its conditions survive saving and reopening.
    let reopened = solidcraft_doc::Document::from_json(&s.doc.to_json()).unwrap();
    assert_eq!(reopened.multiphysics, s.doc.multiphysics);
}

#[test]
fn a_study_of_the_model_needs_solid_bodies_and_named_faces() {
    let mut s = Session::default();
    let why = s.execute("multiphysics.model.create", &json!({"name":"Empty"})).unwrap_err().to_string();
    assert!(why.contains("no bodies"), "{why}");
    assert!(s.doc.multiphysics.studies.is_empty());
    let mut s = duct_session();
    let why = s.execute("multiphysics.model.create", &json!({"name":"Missing","bodies":["Nope"]})).unwrap_err().to_string();
    assert!(why.contains("no body called Nope"), "{why}");
    assert!(s.doc.multiphysics.studies.is_empty());
    let id = s.execute("multiphysics.model.create", &json!({"name":"Duct","cell_mm":4.0})).unwrap()["study"]["id"].as_str().unwrap().to_string();
    let revision = s.doc.multiphysics.study(&id).unwrap().revision;
    let far = json!({"id":id,"expected_revision":revision,"name":"In","face":{"body":"Duct","point":[0.0,20.0,500.0]},"role":{"kind":"wall"}});
    let why = s.execute("multiphysics.model.condition", &far).unwrap_err().to_string();
    assert!(why.contains("pick a point on the face"), "{why}");
    let plain = s.execute("multiphysics.study.create", &json!({"template":"flow-channel","name":"Plain"})).unwrap()["study"]["id"]
        .as_str()
        .unwrap()
        .to_string();
    let why = s.execute("multiphysics.model.build", &json!({"id":plain})).unwrap_err().to_string();
    assert!(why.contains("not a study of the loaded model"), "{why}");
}

#[test]
fn a_leak_path_finds_the_open_ends_of_a_duct_and_none_once_they_are_capped() {
    let mut s = duct_session();
    let reply = s.execute("multiphysics.model.create", &json!({"name":"Leak","analysis":"external","margin_mm":12.0,"cell_mm":4.0})).unwrap();
    let id = reply["study"]["id"].as_str().unwrap().to_string();
    // From the channel's wall (y = 4 mm, inside) to the duct's outer wall (y = 0, outside):
    // the fluid joins them round the open ends, so the path leaves through x < 0 or x > 100.
    let leak = json!({"id":id,"from":{"body":"Duct","point":[50.0,4.0,20.0]},"to":{"body":"Duct","point":[50.0,0.0,20.0]}});
    let found = s.execute("multiphysics.model.leak", &leak).unwrap();
    assert_eq!(found["connected"], true, "{found}");
    let path = found["path_mm"].as_array().unwrap();
    assert!(
        path.iter().any(|p| {
            let x = p[0].as_f64().unwrap();
            !(0.0..=100.0).contains(&x)
        }),
        "{found}"
    );
    // The start is half a cell off the inner wall, on the channel side, not through the wall.
    assert!(path[0][1].as_f64().unwrap() > 4.0, "{found}");
    // Cap both ends with 4 mm plates: the inside is sealed.
    for x in [-2.0, 102.0] {
        s.execute("solid.box", &json!({"length":4,"width":40,"height":40,"center":[x,20,20],"operation":"new"})).unwrap();
    }
    let reply = s.execute("multiphysics.model.build", &json!({"id":id})).unwrap();
    assert_eq!(reply["issues"], json!([]), "{reply}");
    let sealed = s.execute("multiphysics.model.leak", &leak).unwrap();
    assert_eq!(sealed["connected"], false, "{sealed}");
}

#[test]
fn a_study_of_the_model_refines_around_faces_and_monitors_goals_on_them() {
    let mut s = duct_session();
    let id = s.execute("multiphysics.model.create", &json!({"name":"Goals","cell_mm":4.0})).unwrap()["study"]["id"].as_str().unwrap().to_string();
    let revision = |s: &Session| s.doc.multiphysics.study(&id).unwrap().revision;
    let face = |point: [f64; 3]| json!({"body":"Duct","point":point});
    for (name, point, role) in [
        ("Inlet", [0.0, 20.0, 2.0], json!({"kind":"inlet","speed_m_per_s":0.05})),
        ("Outlet", [100.0, 20.0, 2.0], json!({"kind":"outlet","pressure_m2_per_s2":0.0})),
    ] {
        s.execute("multiphysics.model.condition", &json!({"id":id,"expected_revision":revision(&s),"name":name,"face":face(point),"role":role}))
            .unwrap();
    }
    // Smaller cells along the channel's wall at y = 4 mm: its two y cells split (10 → 12), the
    // wall's whole length (25 → 50) and its 8 z cells from 4 to 36 mm (10 → 18).
    let refined = s
        .execute(
            "multiphysics.model.refine",
            &json!({"id":id,"expected_revision":revision(&s),"name":"Wall","face":face([50.0, 4.0, 20.0]),"factor":2,"margin_cells":0.0}),
        )
        .unwrap();
    assert_eq!(refined["study"]["case"]["mesh"]["dimensions"], json!([50, 12, 18]), "{refined}");
    // Goals on the inlet's face, on the wall (no condition there) and at a point, and their sum.
    for goal in [
        json!({"name":"inflow","kind":"face_volume_flow","face":face([0.0, 20.0, 2.0])}),
        json!({"name":"wall_p","kind":"face_mean_pressure","face":face([50.0, 4.0, 20.0])}),
        json!({"name":"mid_p","kind":"point_pressure","point_mm":[50.0, 20.0, 20.0]}),
        json!({"name":"both","kind":"equation","expression":"wall_p + mid_p"}),
    ] {
        let mut params = goal;
        params["id"] = json!(id);
        params["expected_revision"] = json!(revision(&s));
        s.execute("multiphysics.model.goal", &params).unwrap();
    }
    let case = s.doc.multiphysics.study(&id).unwrap().case.clone();
    let target = |name: &str| case["goals"].as_array().unwrap().iter().find(|g| g["name"] == name).map(|g| g["target"].clone());
    assert_eq!(target("inflow"), Some(json!("left")));
    assert_eq!(target("wall_p"), Some(json!("goal_wall_p")));
    assert_eq!(case["face_conditions"][0]["name"], "goal_wall_p");
    // The point is in case metres from the domain origin at the duct's corner.
    let mid = case["goals"].as_array().unwrap().iter().find(|g| g["name"] == "mid_p").unwrap()["point"].clone();
    assert_eq!(mid, json!([0.05, 0.02, 0.02]));
    // Removing the refinement goes back to the uniform 4 mm grid.
    let back = s.execute("multiphysics.model.refine", &json!({"id":id,"expected_revision":revision(&s),"name":"Wall","remove":true})).unwrap();
    assert_eq!(back["study"]["case"]["mesh"]["dimensions"], json!([25, 10, 10]));
    assert_eq!(back["study"]["case"]["mesh"].get("coordinates"), None);
}

#[test]
fn a_study_of_the_model_carries_heat_on_its_bodies_and_faces() {
    let mut s = duct_session();
    let id = s.execute("multiphysics.model.create", &json!({"name":"Heat","cell_mm":4.0})).unwrap()["study"]["id"].as_str().unwrap().to_string();
    let revision = |s: &Session| s.doc.multiphysics.study(&id).unwrap().revision;
    let face = |point: [f64; 3]| json!({"body":"Duct","point":point});
    for (name, point, role) in [
        ("Inlet", [0.0, 20.0, 2.0], json!({"kind":"inlet","speed_m_per_s":0.05})),
        ("Outlet", [100.0, 20.0, 2.0], json!({"kind":"outlet","pressure_m2_per_s2":0.0})),
    ] {
        s.execute("multiphysics.model.condition", &json!({"id":id,"expected_revision":revision(&s),"name":name,"face":face(point),"role":role}))
            .unwrap();
    }
    // Materials need heat on.
    let early = json!({"id":id,"expected_revision":revision(&s),"bodies":["Duct"],"conductivity_w_per_m_k":200.0});
    assert!(s.execute("multiphysics.model.material", &early).unwrap_err().to_string().contains("heat transfer on"));
    let on =
        s.execute("multiphysics.model.heat", &json!({"id":id,"expected_revision":revision(&s),"enabled":true,"inflow_temperature_k":300.0})).unwrap();
    // The duct has no material yet: the starter one, with a note.
    assert_eq!(on["study"]["case"]["thermal"]["solids"][0]["conductivity_w_per_m_k"], json!([1.0, 1.0, 1.0]), "{on}");
    assert!(on["notes"].as_array().unwrap().iter().any(|n| n.as_str().unwrap().contains("starter material")), "{on}");
    let material = json!({"id":id,"expected_revision":revision(&s),"bodies":["Duct"],"conductivity_w_per_m_k":200.0,"power_w":1.0});
    s.execute("multiphysics.model.material", &material).unwrap();
    // 5 W on the channel's wall at y = 4 mm, and the inlet's end face held at 310 K.
    let source = json!({"id":id,"expected_revision":revision(&s),"name":"Heater","face":face([50.0, 4.0, 20.0]),"power_w":5.0});
    s.execute("multiphysics.model.heat_source", &source).unwrap();
    let hot = json!({"id":id,"expected_revision":revision(&s),"name":"Hot inlet","face":face([0.0, 20.0, 2.0]),"condition":{"kind":"temperature","temperature_k":310.0}});
    s.execute("multiphysics.model.thermal_face", &hot).unwrap();
    let goal = json!({"id":id,"expected_revision":revision(&s),"name":"duct_max","kind":"body_max_temperature","body":"Duct"});
    let reply = s.execute("multiphysics.model.goal", &goal).unwrap();
    let case = &reply["study"]["case"];
    assert_eq!(case["thermal"]["inflow_temperature_k"], json!(300.0));
    assert_eq!(case["thermal"]["solids"], json!([{"obstacle":"Duct","conductivity_w_per_m_k":[200.0,200.0,200.0],"power_w":1.0}]));
    assert_eq!(case["thermal"]["boundaries"], json!([{"patch":"left","condition":{"kind":"temperature","temperature_k":310.0}}]));
    let heater = &case["thermal"]["face_sources"][0];
    assert_eq!((heater["name"].clone(), heater["body"].clone(), heater["power_w"].clone()), (json!("Heater"), json!("Duct"), json!(5.0)));
    // The source covers exactly the wall's triangles: every one on the plane y = 4 mm.
    let body = case["bodies"].as_array().unwrap().iter().find(|b| b["name"] == "Duct").unwrap().clone();
    for t in heater["triangles"].as_array().unwrap() {
        for v in body["triangles"][t.as_u64().unwrap() as usize].as_array().unwrap() {
            let y = body["vertices"][v.as_u64().unwrap() as usize][1].as_f64().unwrap();
            assert!((y - 0.004).abs() < 1e-9, "triangle {t} leaves the face: y = {y}");
        }
    }
    assert_eq!(case["goals"][0], json!({"name":"duct_max","kind":"solid_max_temperature","target":"Duct"}));
    if let Ok(path) = std::env::var("SC_DUMP_HEATED_ENGINE") {
        let _ = std::fs::write(path, case.to_string());
    }
    // A thermal condition on a face inside the domain is refused with the reason.
    let inside = json!({"id":id,"expected_revision":revision(&s),"name":"Wall","face":face([50.0, 4.0, 20.0]),"condition":{"kind":"adiabatic"}});
    assert!(s.execute("multiphysics.model.thermal_face", &inside).unwrap_err().to_string().contains("domain boundary"));
    // Heat off: the thermal block and the temperature goal go; the run then watches the fluid's
    // mean speed to stop once it settles (the study's flow settings).
    let off = s.execute("multiphysics.model.heat", &json!({"id":id,"expected_revision":revision(&s),"enabled":false})).unwrap();
    assert_eq!(off["study"]["case"].get("thermal"), None);
    assert_eq!(off["study"]["case"]["goals"], json!([{"name":"settle_mean_speed","kind":"global_mean_speed"}]));
    assert_eq!(off["link"].get("heat"), None);
}

/// A grid of `n` cells of `cell` metres with a velocity along x of 0 below cell `step` and 1
/// m/s from it on, as the companion writes a flow field.
fn step_vtu(n: [usize; 3], cell: f64, step: usize) -> String {
    let (mut points, mut connectivity, mut offsets, mut velocity) = (String::new(), String::new(), String::new(), String::new());
    let mut count = 0;
    for k in 0..n[2] {
        for j in 0..n[1] {
            for i in 0..n[0] {
                for (dx, dy, dz) in [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)] {
                    points.push_str(&format!("{} {} {} ", (i + dx) as f64 * cell, (j + dy) as f64 * cell, (k + dz) as f64 * cell));
                }
                for v in 0..8 {
                    connectivity.push_str(&format!("{} ", count * 8 + v));
                }
                count += 1;
                offsets.push_str(&format!("{} ", count * 8));
                velocity.push_str(if i < step { "0 0 0 " } else { "1 0 0 " });
            }
        }
    }
    format!(
        r#"<?xml version="1.0"?><VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian"><UnstructuredGrid><Piece NumberOfPoints="{}" NumberOfCells="{count}"><CellData><DataArray type="Float64" Name="velocity_m_per_s" NumberOfComponents="3" format="ascii">{velocity}</DataArray></CellData><Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">{points}</DataArray></Points><Cells><DataArray type="Int64" Name="connectivity" format="ascii">{connectivity}</DataArray><DataArray type="Int64" Name="offsets" format="ascii">{offsets}</DataArray><DataArray type="UInt8" Name="types" format="ascii">{}</DataArray></Cells></Piece></UnstructuredGrid></VTKFile>"#,
        count * 8,
        "12 ".repeat(count)
    )
}

#[test]
fn a_study_of_the_model_takes_a_mesh_level_and_adapts_to_a_run() {
    let mut s = duct_session();
    let id = s.execute("multiphysics.model.create", &json!({"name":"Adapt","cell_mm":4.0})).unwrap()["study"]["id"].as_str().unwrap().to_string();
    let revision = |s: &Session| s.doc.multiphysics.study(&id).unwrap().revision;
    let dimensions = |reply: &Value| reply["study"]["case"]["mesh"]["dimensions"].clone();
    // A level clears the typed 4 mm cells: level 1 is coarser than the automatic level 3, which
    // makes the duct's 4 mm walls two cells thick (50 × 20 × 20); level 5 is finer, up to the
    // cell limit.
    let level3 = s.execute("multiphysics.model.set", &json!({"id":id,"expected_revision":revision(&s),"mesh_level":3})).unwrap();
    assert_eq!(level3["link"].get("cell_mm"), None);
    assert_eq!(dimensions(&level3), json!([50, 20, 20]));
    let count = |d: Value| d.as_array().unwrap().iter().map(|n| n.as_u64().unwrap()).product::<u64>();
    let level1 = s.execute("multiphysics.model.set", &json!({"id":id,"expected_revision":revision(&s),"mesh_level":1})).unwrap();
    assert!(count(dimensions(&level3)) > 5 * count(dimensions(&level1)), "{} {}", dimensions(&level1), dimensions(&level3));
    let level5 = s.execute("multiphysics.model.set", &json!({"id":id,"expected_revision":revision(&s),"mesh_level":5})).unwrap();
    let fine = count(dimensions(&level5));
    assert!(fine > count(dimensions(&level3)) && fine <= 32_768, "{}", dimensions(&level5));
    // Back to 4 mm cells, then keep a run whose velocity steps up at x = 48 mm.
    let reply = s.execute("multiphysics.model.set", &json!({"id":id,"expected_revision":revision(&s),"cell_mm":4.0})).unwrap();
    assert_eq!(dimensions(&reply), json!([25, 10, 10]));
    let study = s.doc.multiphysics.study(&id).unwrap().clone();
    let capabilities: Vec<&str> = solidcraft_multiphysics::airflow::requirements(&study.case).iter().map(|r| r.capability).collect();
    let manifest = json!({"schema":"cfd-solvers-rs/run/1","rust_port_version":SOLVER_VERSION,"upstream_revision":SOLVER_REVISION,
        "backend":"native_rust_serial_cpu","complete_clone":false,"execution_completed":true,"solver":"collocated_flow3d",
        "linear_solver_converged":null,"steady_state_converged":null,"capabilities":capabilities,"metrics":{"wall_time_s":0.01},
        "files":["flow_000010.vtu","manifest.json"],"case":study.case});
    let run = RunEvidence {
        id: "first".into(),
        study_revision: study.revision,
        case_hash: solidcraft_multiphysics::case_hash(&study.case).unwrap(),
        input_case: study.case.clone(),
        artifacts: vec![
            Artifact { name: "flow_000010.vtu".into(), text: step_vtu([25, 10, 10], 0.004, 12) },
            Artifact { name: "manifest.json".into(), text: manifest.to_string() },
        ],
        manifest,
    };
    let mut project = s.doc.multiphysics.as_ref().clone();
    project.attach_evidence(&id, run).unwrap();
    s.doc_mut().multiphysics = Arc::new(project);
    let adapted = s.execute("multiphysics.model.adapt", &json!({"id":id,"expected_revision":revision(&s),"run_id":"first"})).unwrap();
    // The cells on both sides of the step, x from 44 to 52 mm, through the whole section.
    assert_eq!(adapted["adapted"]["flagged"], json!(200), "{}", adapted["adapted"]);
    let regions: Vec<[[f64; 3]; 2]> = serde_json::from_value(adapted["adapted"]["regions_mm"].clone()).unwrap();
    assert_eq!(regions.len(), 1);
    for (got, want) in regions[0].iter().flatten().zip([44.0, 0.0, 0.0, 52.0, 40.0, 40.0]) {
        assert!((got - want).abs() < 1e-9, "{regions:?}");
    }
    assert_eq!(adapted["link"]["refinements"][0]["name"], "adapt_1");
    // Those two x cells split in two; y and z split everywhere the box reaches (all of them).
    assert_eq!(dimensions(&adapted), json!([27, 20, 20]));
    // Adapting again replaces the earlier boxes; remove takes them away.
    let again = s.execute("multiphysics.model.adapt", &json!({"id":id,"expected_revision":revision(&s),"run_id":"first","factor":3})).unwrap();
    assert_eq!(again["link"]["refinements"].as_array().unwrap().len(), 1);
    let removed = s.execute("multiphysics.model.adapt", &json!({"id":id,"expected_revision":revision(&s),"run_id":"first","remove":true})).unwrap();
    assert_eq!(dimensions(&removed), json!([25, 10, 10]));
    assert!(s.execute("multiphysics.model.adapt", &json!({"id":id,"expected_revision":revision(&s),"run_id":"nope"})).is_err());
    // A batch report reads the runs that kept a thermal report: one here, the duct at 61.85 °C.
    let thermal = r#"{"components":[{"name":"Duct","power_w":2,"min_temperature_k":300,"mean_temperature_k":320,"max_temperature_k":335,"limit_k":null,"margin_k":null,"status":"no_limit"}]}"#;
    let study = s.doc.multiphysics.study(&id).unwrap().clone();
    let mut manifest = study.runs[0].manifest.clone();
    manifest["files"] = json!(["flow_000010.vtu", "manifest.json", "thermal_report.json"]);
    manifest["case"] = study.case.clone();
    let mut hot = study.runs[0].clone();
    hot.id = "hot".into();
    hot.study_revision = study.revision;
    hot.case_hash = solidcraft_multiphysics::case_hash(&study.case).unwrap();
    hot.input_case = study.case.clone();
    hot.artifacts.retain(|a| a.name != "manifest.json");
    hot.artifacts.push(Artifact { name: "manifest.json".into(), text: manifest.to_string() });
    hot.artifacts.push(Artifact { name: "thermal_report.json".into(), text: thermal.into() });
    hot.manifest = manifest;
    let mut project = s.doc.multiphysics.as_ref().clone();
    project.attach_evidence(&id, hot).unwrap();
    s.doc_mut().multiphysics = Arc::new(project);
    assert!(s.execute("multiphysics.result.report", &json!({"id":id})).is_err(), "a directory or inline");
    let inline = s.execute("multiphysics.result.report", &json!({"id":id,"inline":true})).unwrap();
    assert_eq!(inline["runs"].as_array().unwrap().len(), 1, "{inline}");
    assert_eq!((inline["runs"][0]["run"].clone(), inline["runs"][0]["hottest"].clone()), (json!("hot"), json!("Duct")));
    assert!(inline["csv"].as_str().unwrap().contains("\nhot,Duct,"), "{inline}");
    assert!(inline["html"].as_str().unwrap().starts_with("<!DOCTYPE html>"));
    let directory = std::env::temp_dir().join(format!("solidcraft-report-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&directory);
    // With a renderer installed (the app's, the CLI's), each run's parts are pictured by verdict.
    crate::capture::install_test_renderer();
    let written = s.execute("multiphysics.result.report", &json!({"id":id,"directory":directory.to_string_lossy()})).unwrap();
    assert_eq!(written["files"], json!(["report.csv", "report.html", "run-1.png"]));
    assert!(std::fs::read(directory.join("run-1.png")).unwrap().starts_with(b"\x89PNG"));
    assert!(std::fs::read_to_string(directory.join("report.html")).unwrap().contains("<img src=\"run-1.png\" alt=\"hot\""));
    assert!(written.get("csv").is_none(), "not inline: the reply stays small");
    assert!(std::fs::read_to_string(directory.join("report.csv")).unwrap().starts_with("run,body,"));
    assert!(s.execute("multiphysics.result.report", &json!({"id":id,"directory":directory.to_string_lossy()})).is_err(), "a new directory only");
    let _ = std::fs::remove_dir_all(&directory);
    assert!(s.execute("multiphysics.result.report", &json!({"id":id,"inline":true,"run_ids":["first"]})).unwrap()["runs"][0]["hottest"].is_null());
    // Two runs compared part by part: a hotter run, 10 K warmer, against the first with a report.
    let study = s.doc.multiphysics.study(&id).unwrap().clone();
    let mut hotter = study.runs.iter().find(|r| r.id == "hot").unwrap().clone();
    hotter.id = "hotter".into();
    for artifact in &mut hotter.artifacts {
        if artifact.name == "thermal_report.json" {
            artifact.text = thermal.replace("\"max_temperature_k\":335", "\"max_temperature_k\":345");
        }
    }
    let mut project = s.doc.multiphysics.as_ref().clone();
    project.attach_evidence(&id, hotter).unwrap();
    s.doc_mut().multiphysics = Arc::new(project);
    let compared = s.execute("multiphysics.result.compare", &json!({"first":{"id":id,"run_id":"hot"},"second":{"id":id},"csv":true})).unwrap();
    let comparison = &compared["comparison"];
    assert_eq!((comparison["first"]["run"].clone(), comparison["second"]["run"].clone()), (json!("hot"), json!("hotter")), "{compared}");
    assert_eq!(comparison["rows"][0]["body"], "Duct");
    assert!((comparison["rows"][0]["delta_k"].as_f64().unwrap() - 10.0).abs() < 1e-9, "{compared}");
    assert_eq!((comparison["warmer"].clone(), comparison["worse"].clone()), (json!(1), json!(0)));
    assert!(compared["csv"].as_str().unwrap().contains("\nDuct,61.85,71.85,10,"), "{compared}");
    // A run without a thermal report, or none at all, has nothing to compare.
    let first_run = json!({"first":{"id":id,"run_id":"first"},"second":{"id":id}});
    assert!(s.execute("multiphysics.result.compare", &first_run).unwrap_err().to_string().contains("thermal report"));
    assert!(s.execute("multiphysics.result.compare", &json!({"first":{"id":"nope"},"second":{"id":id}})).is_err());
    // A mesh study: two clones with base cells √2 and 2 times as large, built, in one undo step.
    // Heat on, with a 25 °C inflow, so the parts' temperature rises are compared.
    let revision = s.doc.multiphysics.study(&id).unwrap().revision;
    s.execute("multiphysics.model.heat", &json!({"id":id,"expected_revision":revision,"enabled":true,"inflow_temperature_k":298.15})).unwrap();
    let made = s.execute("multiphysics.model.mesh_study", &json!({"id":id})).unwrap();
    let ids: Vec<String> = made["studies"].as_array().unwrap().iter().map(|v| v.as_str().unwrap().to_string()).collect();
    assert_eq!(ids[0], id);
    let cells: Vec<f64> = made["cells"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
    assert!(cells[0] > cells[1] && cells[1] > cells[2], "{made}");
    let sizes: Vec<f64> = made["cell_mm"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
    assert!(sizes[1] > 1.3 * sizes[0] && sizes[2] > 1.3 * sizes[1], "{made}");
    assert!(s.doc.multiphysics.study(&ids[2]).unwrap().name.ends_with(" · mesh ×2"));
    // Whole cells: each grid's size is still at least 1.35 times the finer one's.
    assert!((cells[0] / cells[1]).det_cbrt() >= 1.35 && (cells[1] / cells[2]).det_cbrt() >= 1.35, "{made}");
    // The duct's rise above the 25 °C inflow, second order in the grids' size h ∝ N^(-1/3):
    // 30 K + 5 K (h/h_fine)², which the mesh study extrapolates back to 30 K.
    let rise = |n: f64| 30.0 + 5.0 * (cells[0] / n).det_powf(2.0 / 3.0);
    for (study_id, max_k) in ids.iter().zip(cells.iter().map(|n| 298.15 + rise(*n))) {
        let study = s.doc.multiphysics.study(study_id).unwrap().clone();
        let mut run = s.doc.multiphysics.study(&id).unwrap().runs.iter().find(|r| r.id == "hot").unwrap().clone();
        run.id = "grid".into();
        run.study_revision = study.revision;
        run.case_hash = solidcraft_multiphysics::case_hash(&study.case).unwrap();
        run.input_case = study.case.clone();
        run.manifest["case"] = study.case.clone();
        let capabilities: Vec<&str> = solidcraft_multiphysics::airflow::requirements(&study.case).iter().map(|r| r.capability).collect();
        run.manifest["capabilities"] = json!(capabilities);
        for artifact in &mut run.artifacts {
            match artifact.name.as_str() {
                "thermal_report.json" => artifact.text = thermal.replace("\"max_temperature_k\":335", &format!("\"max_temperature_k\":{max_k}")),
                "manifest.json" => artifact.text = run.manifest.to_string(),
                _ => {}
            }
        }
        let mut project = s.doc.multiphysics.as_ref().clone();
        project.attach_evidence(study_id, run).unwrap();
        s.doc_mut().multiphysics = Arc::new(project);
    }
    let side = |i: usize| json!({"id": ids[i]});
    let reply = s.execute("multiphysics.result.convergence", &json!({"fine":side(0),"medium":side(1),"coarse":side(2)})).unwrap();
    let duct = &reply["parts"][0];
    assert_eq!(duct["body"], "Duct", "{reply}");
    let estimate = &duct["estimate"];
    assert_eq!(estimate["behaviour"], "monotonic", "{reply}");
    assert!((estimate["order"].as_f64().unwrap() - 2.0).abs() < 1e-6, "{reply}");
    assert!((estimate["extrapolated"].as_f64().unwrap() - 30.0).abs() < 1e-6, "{reply}");
    // GCI = 1.25 · |(φ1 − φ2)/φ1| / (r21² − 1) %.
    let r21 = (cells[0] / cells[1]).det_cbrt();
    let gci = 1.25 * ((rise(cells[0]) - rise(cells[1])) / rise(cells[0])).abs() / (r21 * r21 - 1.0) * 100.0;
    assert!((estimate["gci_percent"].as_f64().unwrap() - gci).abs() < 1e-6, "{reply}");
    assert!(reply["notes"].as_array().unwrap().is_empty(), "{reply}");
    assert!(s.execute("multiphysics.result.convergence", &json!({"fine":side(2),"medium":side(1),"coarse":side(0)})).is_err(), "finest first");
}

#[test]
fn a_study_of_the_model_takes_a_fan_and_global_goals() {
    let mut s = duct_session();
    let id = s.execute("multiphysics.model.create", &json!({"name":"Fan","cell_mm":4.0})).unwrap()["study"]["id"].as_str().unwrap().to_string();
    let revision = |s: &Session| s.doc.multiphysics.study(&id).unwrap().revision;
    let face = |point: [f64; 3]| json!({"body":"Duct","point":point});
    let outlet = json!({"id":id,"expected_revision":revision(&s),"name":"Outlet","face":face([100.0, 20.0, 2.0]),"role":{"kind":"outlet","pressure_m2_per_s2":0.0}});
    s.execute("multiphysics.model.condition", &outlet).unwrap();
    // The fan on the duct's other end blows against the outlet.
    let fan = json!({"id":id,"expected_revision":revision(&s),"face":face([0.0, 20.0, 2.0]),"curve":[[0.0, 4.0], [4e-4, 3.0], [1e-3, 0.0]]});
    let reply = s.execute("multiphysics.model.fan", &fan).unwrap();
    let case = &reply["study"]["case"];
    assert_eq!((case["fan"]["patch"].clone(), case["fan"]["reference_patch"].clone()), (json!("left"), json!("right")), "{case}");
    for (name, kind) in [("v_max", "global_max_speed"), ("p_mean", "global_mean_pressure")] {
        s.execute("multiphysics.model.goal", &json!({"id":id,"expected_revision":revision(&s),"name":name,"kind":kind})).unwrap();
    }
    let case = s.doc.multiphysics.study(&id).unwrap().case.clone();
    assert_eq!(case["goals"], json!([{"name":"v_max","kind":"global_max_speed"},{"name":"p_mean","kind":"global_mean_pressure"}]));
    if let Ok(path) = std::env::var("SC_DUMP_FAN") {
        let _ = std::fs::write(path, case.to_string());
    }
    // A fan on a face inside the domain is refused; remove takes it away.
    let inside = json!({"id":id,"expected_revision":revision(&s),"face":face([50.0, 4.0, 20.0]),"curve":[[0.0, 4.0], [1e-3, 0.0]]});
    assert!(s.execute("multiphysics.model.fan", &inside).unwrap_err().to_string().contains("domain boundary"));
    let removed = s.execute("multiphysics.model.fan", &json!({"id":id,"expected_revision":revision(&s),"remove":true})).unwrap();
    assert_eq!(removed["study"]["case"].get("fan"), None);
}

#[test]
fn part_selections_follow_tags_and_a_study_of_one_follows_the_design() {
    let mut s = Session::default();
    // Two 10 mm cubes and a 4 mm one, apart.
    for (name, x, side) in [("U1", 0.0, 10.0), ("U2", 30.0, 10.0), ("C1", 60.0, 4.0)] {
        s.execute("solid.box", &json!({"length":side,"width":side,"height":side,"center":[x,0,0],"operation":"new","body_name":name})).unwrap();
    }
    let undo = s.undo.len();
    let tagged = s.execute("multiphysics.parts.tag", &json!({"bodies":["U1","U2"],"add_tags":["power"],"attributes":{"power_w":2.5}})).unwrap();
    assert_eq!(s.undo.len(), undo + 1);
    let u1 = tagged["parts"].as_array().unwrap().iter().find(|p| p["body"] == "U1").unwrap().clone();
    assert_eq!((u1["tags"].clone(), u1["attributes"].clone()), (json!(["power"]), json!({"power_w":2.5})), "{tagged}");
    // A live query on the tag, and one on exact size: the 4 mm cube is under 5 mm.
    let query = |rules: Value| json!({"name":"q","members":{"kind":"query","rules":rules}});
    let mut power = query(json!([{"rule":"tag","tag":"power"}]));
    power["name"] = json!("Power parts");
    s.execute("multiphysics.parts.selection", &power).unwrap();
    let mut small = query(json!([{"rule":"attribute","key":"size_mm","compare":"lt","value":5.0}]));
    small["name"] = json!("Small");
    let listed = s.execute("multiphysics.parts.selection", &small).unwrap();
    assert_eq!(listed["selections"][0]["bodies"], json!(["U1", "U2"]), "{listed}");
    assert_eq!(listed["selections"][1]["bodies"], json!(["C1"]), "{listed}");
    // A study of the selection builds from its two bodies, and follows a retag on rebuild.
    let reply = s
        .execute("multiphysics.model.create", &json!({"name":"Power","analysis":"external","margin_mm":10.0,"cell_mm":5.0,"selection":"Power parts"}))
        .unwrap();
    let id = reply["study"]["id"].as_str().unwrap().to_string();
    s.execute("multiphysics.parts.tag", &json!({"bodies":["C1"],"add_tags":["power"]})).unwrap();
    assert_eq!(s.execute("multiphysics.model.status", &json!({"id":id})).unwrap()["current"], false);
    let rebuilt = s.execute("multiphysics.model.build", &json!({"id":id})).unwrap();
    assert_eq!(rebuilt["study"]["model"]["selection"], "Power parts");
    // C1 at x = 60 mm now widens the domain.
    assert_ne!(rebuilt["study"]["case"]["mesh"], reply["study"]["case"]["mesh"], "{rebuilt}");
    // A selection a study uses cannot be removed; size_mm cannot be set; unknown bodies are refused.
    assert!(s.execute("multiphysics.parts.selection", &json!({"name":"Power parts","remove":true})).is_err());
    assert!(s.execute("multiphysics.parts.tag", &json!({"bodies":["U1"],"attributes":{"size_mm":1.0}})).is_err());
    assert!(s.execute("multiphysics.parts.tag", &json!({"bodies":["nope"],"add_tags":["x"]})).is_err());
    // The component table: 2 W in each of the three power parts, before any run.
    let revision = s.doc.multiphysics.study(&id).unwrap().revision;
    s.execute("multiphysics.model.heat", &json!({"id":id,"expected_revision":revision,"enabled":true})).unwrap();
    let revision = s.doc.multiphysics.study(&id).unwrap().revision;
    let material = json!({"id":id,"expected_revision":revision,"selection":"Power parts","conductivity_w_per_m_k":150.0,"power_w":2.0,"max_temperature_k":358.0});
    s.execute("multiphysics.model.material", &material).unwrap();
    let table = s.execute("multiphysics.parts.table", &json!({"id":id,"csv":true})).unwrap();
    assert_eq!(table["table"]["total_power_w"], json!(6.0), "{table}");
    assert_eq!(table["table"]["run"], Value::Null);
    let rows = table["table"]["rows"].as_array().unwrap();
    assert_eq!(rows.iter().map(|r| r["body"].as_str().unwrap()).collect::<Vec<_>>(), ["U1", "U2", "C1"]);
    assert_eq!((rows[0]["attributes"]["power_w"].clone(), rows[0]["limit_k"].clone()), (json!(2.5), json!(358.0)));
    assert!(table["csv"].as_str().unwrap().starts_with("body,in_study,tags,"), "{table}");
    let small = s.execute("multiphysics.parts.table", &json!({"id":id,"selection":"Small"})).unwrap();
    assert_eq!(small["table"]["rows"].as_array().unwrap().len(), 1);
    assert!(s.execute("multiphysics.parts.table", &json!({"id":id,"run_id":"missing"})).is_err());
    // Linked selection: a part selection becomes the design's selection, the one the tree, the
    // table and the 3-D view show; selecting is not an undo step.
    let undo = s.undo.len();
    let picked = s.execute("multiphysics.parts.select", &json!({"selection":"Small"})).unwrap();
    assert_eq!(picked["selected"], json!(["C1"]), "{picked}");
    let picked = s.execute("multiphysics.parts.select", &json!({"bodies":["U2"],"add":true})).unwrap();
    assert_eq!(picked["selected"], json!(["U2", "C1"]), "in the design's order: {picked}");
    assert_eq!(s.selection, vec![crate::Sel::Body { name: "C1".into() }, crate::Sel::Body { name: "U2".into() }]);
    assert!(s.execute("multiphysics.parts.select", &json!({"bodies":["nope"]})).is_err());
    assert!(s.execute("multiphysics.parts.select", &json!({"bodies":["U1"],"selection":"Small"})).is_err());
    assert_eq!(s.execute("multiphysics.parts.select", &json!({})).unwrap()["selected"], json!([]));
    // Ghosting is view state: see-through parts, not saved and not undone.
    let ghosted = s.execute("multiphysics.parts.ghost", &json!({"selection":"Power parts"})).unwrap();
    assert_eq!(ghosted["ghosted"], json!(["U1", "U2", "C1"]), "{ghosted}");
    let ghosted = s.execute("multiphysics.parts.ghost", &json!({"bodies":["U2"],"ghost":false})).unwrap();
    assert_eq!(ghosted["ghosted"], json!(["U1", "C1"]));
    let ghosted = s.execute("multiphysics.parts.ghost", &json!({"bodies":["U2"],"only":true})).unwrap();
    assert_eq!(ghosted["ghosted"], json!(["U2"]), "only: every other part solid");
    assert!(s.execute("multiphysics.parts.ghost", &json!({})).is_err(), "nothing named and not only");
    assert_eq!(s.undo.len(), undo);
    assert!(!s.doc.to_json().contains("ghost"), "not saved");
    assert_eq!(s.execute("multiphysics.parts.ghost", &json!({"only":true})).unwrap()["ghosted"], json!([]));
    // The checklist and colour-by: the three power parts have a material, so none stands out;
    // colours are view state, like ghosting.
    let list = s.execute("multiphysics.parts.check", &json!({"id":id})).unwrap();
    let line = |check: &str| list["checks"].as_array().unwrap().iter().find(|c| c["check"] == check).cloned().unwrap();
    assert_eq!(line("materials")["status"], "ok", "{list}");
    assert_eq!(line("power")["count"], 6, "{list}");
    assert_eq!(line("goals")["status"], "warn");
    assert!(s.execute("multiphysics.parts.check", &json!({"id":"missing"})).is_err());
    let coloured = s.execute("multiphysics.parts.colour", &json!({"id":id,"by":"material"})).unwrap();
    assert_eq!(coloured["legend"], json!([{"swatch":{"kind":"good"},"label":"assigned","count":3}]), "{coloured}");
    assert_eq!(s.part_swatches.len(), 3);
    let by_power = s.execute("multiphysics.parts.colour", &json!({"id":id,"by":"power"})).unwrap();
    assert_eq!(by_power["max"], json!(2.0));
    assert!(s.execute("multiphysics.parts.colour", &json!({"by":"tag"})).is_err(), "a study is needed");
    s.execute("multiphysics.parts.colour", &json!({"by":"none"})).unwrap();
    assert!(s.part_swatches.is_empty());
    // Find stacks rules on setup and results: the power parts of at least 2 W that are tagged.
    let found = s
        .execute(
            "multiphysics.parts.find",
            &json!({"id":id,"rules":[{"rule":"tag","tag":"power"},{"rule":"result","quantity":"power_w","compare":"ge","value":2.0}],"select":true}),
        )
        .unwrap();
    assert_eq!((found["found"].clone(), found["run"].clone()), (json!(["U1", "U2", "C1"]), Value::Null), "{found}");
    assert_eq!(s.selection.len(), 3);
    let small =
        s.execute("multiphysics.parts.find", &json!({"id":id,"rules":[{"rule":"attribute","key":"size_mm","compare":"lt","value":5.0}]})).unwrap();
    assert_eq!(small["found"], json!(["C1"]), "measured from exact geometry: {small}");
    // A rule on results needs a run; hostile rules are refused.
    assert!(s.execute("multiphysics.parts.find", &json!({"id":id,"rules":[{"rule":"verdict","status":"fail"}]})).is_err());
    assert!(s.execute("multiphysics.parts.find", &json!({"id":id,"rules":[]})).is_err());
    assert!(s.execute("multiphysics.parts.find", &json!({"id":id,"rules":[{"rule":"bogus"}]})).is_err());
    assert_eq!(s.undo.len(), undo);
    // Everything survives saving and reopening.
    let reopened = solidcraft_doc::Document::from_json(&s.doc.to_json()).unwrap();
    assert_eq!(reopened.multiphysics, s.doc.multiphysics);
    // Grouping by designator: U1 and U2 are ICs and C1 a capacitor, each keeping its designator.
    let before = s.undo.len();
    let grouped = s.execute("multiphysics.parts.group", &json!({})).unwrap();
    let kinds: Vec<(&str, &str)> =
        grouped["grouped"].as_array().unwrap().iter().map(|g| (g["body"].as_str().unwrap(), g["class"].as_str().unwrap())).collect();
    assert_eq!(kinds, [("U1", "ic"), ("U2", "ic"), ("C1", "capacitor")], "{grouped}");
    assert_eq!(s.undo.len(), before + 1, "one undo step");
    let listed = s.execute("multiphysics.parts.list", &json!({})).unwrap();
    let c1 = listed["parts"].as_array().unwrap().iter().find(|p| p["body"] == "C1").unwrap().clone();
    assert_eq!((c1["tags"].clone(), c1["attributes"]["designator"].clone()), (json!(["capacitor", "power"]), json!("C1")), "{c1}");
    assert!(s.execute("multiphysics.parts.group", &json!({"bodies":["Nope"]})).is_err());
    // Similar parts, from exact volumes and boxes: the two 10 mm cubes, not the 4 mm one.
    let alike = s.execute("multiphysics.parts.similar", &json!({"body":"U2","select":true})).unwrap();
    assert_eq!(alike["similar"], json!(["U1", "U2"]), "{alike}");
    assert_eq!(s.selection.len(), 2);
    assert_eq!(s.execute("multiphysics.parts.similar", &json!({"body":"C1"})).unwrap()["similar"], json!(["C1"]));
    for bad in [json!({"body":"Nope"}), json!({"body":"U1","tolerance_pct":-1.0}), json!({"body":"U1","tolerance_pct":51.0})] {
        assert!(s.execute("multiphysics.parts.similar", &bad).is_err(), "{bad}");
    }
    // Leaving out small parts: the study keeps its parts of at least 5 mm, by a query of its own
    // that a second size replaces (not stacks on); a size no part reaches changes nothing.
    let revision = |s: &Session| s.doc.multiphysics.study(&id).unwrap().revision;
    let in_study = |s: &mut Session| {
        let table = s.execute("multiphysics.parts.table", &json!({"id":id})).unwrap();
        table["table"]["rows"].as_array().unwrap().iter().map(|r| r["body"].as_str().unwrap().to_string()).collect::<Vec<_>>()
    };
    let before = s.undo.len();
    let r = revision(&s);
    s.execute("multiphysics.model.leave_out_small", &json!({"id":id,"expected_revision":r,"below_mm":5.0})).unwrap();
    assert_eq!(s.undo.len(), before + 1, "one undo step");
    assert_eq!(in_study(&mut s), ["U1", "U2"]);
    let own = s.doc.multiphysics.parts.selection("Power without small parts").unwrap().members.clone();
    let rules = json!([{"rule":"in_selection","name":"Power parts"},{"rule":"attribute","key":"size_mm","compare":"ge","value":5.0}]);
    assert_eq!(serde_json::to_value(&own).unwrap()["rules"], rules);
    let r = revision(&s);
    s.execute("multiphysics.model.leave_out_small", &json!({"id":id,"expected_revision":r,"below_mm":3.0})).unwrap();
    assert_eq!(in_study(&mut s), ["U1", "U2", "C1"]);
    let own = serde_json::to_value(&s.doc.multiphysics.parts.selection("Power without small parts").unwrap().members).unwrap();
    assert_eq!(own["rules"].as_array().unwrap().len(), 2, "the size replaced, not stacked: {own}");
    let kept = s.doc.multiphysics.clone();
    let r = revision(&s);
    assert!(s.execute("multiphysics.model.leave_out_small", &json!({"id":id,"expected_revision":r,"below_mm":50.0})).is_err());
    assert_eq!(s.doc.multiphysics, kept, "no part is 50 mm: nothing changes");
    for bad in [json!(0.0), json!(-1.0), json!(2.0e6)] {
        assert!(s.execute("multiphysics.model.leave_out_small", &json!({"id":id,"expected_revision":r,"below_mm":bad})).is_err(), "{bad}");
    }
    assert!(s.execute("multiphysics.model.leave_out_small", &json!({"id":id,"expected_revision":r + 1,"below_mm":1.0})).is_err());
}

/// A saved result view keeps the camera, colour-by, ghosting and cut plot by name, survives a
/// save and reopen, is undone like any edit, and applying it puts the view back, skipping parts
/// the design no longer has.
#[test]
fn a_result_view_is_saved_with_the_study_and_puts_the_view_back() {
    let mut s = duct_session();
    s.execute("solid.box", &json!({"length":10,"width":10,"height":4,"center":[50,20,6],"body_name":"Chip"})).unwrap();
    let id = s.execute("multiphysics.model.create", &json!({"name":"Views","cell_mm":4.0})).unwrap()["study"]["id"].as_str().unwrap().to_string();
    let revision = s.doc.multiphysics.study(&id).unwrap().revision;
    s.execute("multiphysics.parts.ghost", &json!({"bodies":["Duct"]})).unwrap();
    let view = json!({"name":"Chip from above","camera":{"target":[50,20,6],"yaw":0.3,"pitch":1.2,"distance":250},
        "colour_by":"material","plot":{"field":"temperature","axis":2,"anchor":"part","part":"Chip"},
        "range":"locked","locked_range":[20,80]});
    let undo = s.undo.len();
    let saved = s.execute("multiphysics.view.save", &json!({"id":id,"view":view,"ghosted_now":true})).unwrap();
    assert_eq!((saved["replaced"].clone(), saved["views"][0]["ghosted"].clone()), (json!(false), json!(["Duct"])), "{saved}");
    assert_eq!(s.undo.len(), undo + 1, "one undo step");
    assert_eq!(s.doc.multiphysics.study(&id).unwrap().revision, revision, "a view is not setup: runs stay current");
    let packed = solidcraft_io::write_design_container(&s.doc).unwrap();
    assert_eq!(solidcraft_io::read_design(&packed).unwrap().multiphysics, s.doc.multiphysics);
    // Bad views are refused and change nothing.
    let before = s.doc.clone();
    assert!(s.execute("multiphysics.view.save", &json!({"id":id,"view":{"name":"x","plot":{"field":"t","axis":5}}})).is_err());
    assert!(s.execute("multiphysics.view.save", &json!({"id":"nope","view":{"name":"x"}})).is_err());
    assert_eq!(s.doc, before);
    // Somewhere else: nothing ghosted, plain colours, another camera.
    s.execute("multiphysics.parts.ghost", &json!({"only":true})).unwrap();
    s.camera = None;
    let applied = s.execute("multiphysics.view.apply", &json!({"id":id,"name":"Chip from above"})).unwrap();
    assert_eq!(applied["ghosted"], json!(["Duct"]), "{applied}");
    assert_eq!(applied["missing"], json!([]));
    assert_eq!(applied["colouring"]["by"], "material", "{applied}");
    assert_eq!(applied["view"]["plot"]["part"], "Chip");
    let camera = s.camera.expect("the view's camera");
    assert!((camera.pitch - 1.2).abs() < 1e-12 && (camera.distance - 250.0).abs() < 1e-12);
    assert!(s.ghosted_bodies.contains("Duct") && !s.part_swatches.is_empty());
    assert_eq!(s.execute("multiphysics.view.list", &json!({"id":id})).unwrap()["views"].as_array().unwrap().len(), 1);
    // The same name replaces it; a removed part is skipped and said so.
    let replaced = s.execute("multiphysics.view.save", &json!({"id":id,"view":{"name":"Chip from above","ghosted":["Gone","Duct"]}})).unwrap();
    assert_eq!(replaced["replaced"], true);
    let applied = s.execute("multiphysics.view.apply", &json!({"id":id,"name":"Chip from above"})).unwrap();
    assert_eq!((applied["ghosted"].clone(), applied["missing"].clone()), (json!(["Duct"]), json!(["Gone"])), "{applied}");
    assert!(s.part_swatches.is_empty(), "colour_by none: the parts' own looks");
    // Removed in one undo step, and undo brings it back.
    s.execute("multiphysics.view.remove", &json!({"id":id,"name":"Chip from above"})).unwrap();
    assert!(s.doc.multiphysics.study(&id).unwrap().views.is_empty());
    assert!(s.execute("multiphysics.view.apply", &json!({"id":id,"name":"Chip from above"})).is_err());
    s.execute("edit.undo", &json!({})).unwrap();
    assert_eq!(s.doc.multiphysics.study(&id).unwrap().views.len(), 1);
    // A clone of the study takes its views.
    let clone = s.execute("multiphysics.study.clone", &json!({"id":id})).unwrap();
    let clone_id = clone["study"]["id"].as_str().unwrap();
    assert_eq!(s.doc.multiphysics.study(clone_id).unwrap().views.len(), 1);
}

/// A board's setup kept as a module from its first copy and given to both: the second copy's
/// chip gets the same material, power, limit, tag and goal; through a file it reaches another
/// design too.
#[test]
fn a_module_sets_up_every_copy_of_a_component_and_travels_by_file() {
    let mut s = duct_session();
    s.execute("component.create", &json!({"name": "Board"})).unwrap();
    s.execute("solid.box", &json!({"length":40,"width":20,"height":2,"corner":[20,10,10],"body_name":"PCB"})).unwrap();
    s.execute("solid.box", &json!({"length":8,"width":8,"height":3,"corner":[36,16,12],"body_name":"U1"})).unwrap();
    s.execute("component.activate", &json!({"component": 0})).unwrap();
    s.execute("occurrence.copy", &json!({"component": "Board", "translate": [0, 0, 12]})).unwrap();
    let bodies: Vec<String> = serde_json::from_value(s.execute("multiphysics.cad.bodies", &json!({})).unwrap()["bodies"].clone()).unwrap();
    // The copies' bodies are named by their placement: "U1", "U1 (Board:2)".
    let chips: Vec<&String> = bodies.iter().filter(|b| b.starts_with("U1")).collect();
    assert_eq!(chips.len(), 2, "{bodies:?}");
    let id = s.execute("multiphysics.model.create", &json!({"name":"Boards","cell_mm":2.0})).unwrap()["study"]["id"].as_str().unwrap().to_string();
    let revision = |s: &Session| s.doc.multiphysics.study(&id).unwrap().revision;
    s.execute("multiphysics.model.heat", &json!({"id":id,"expected_revision":revision(&s),"enabled":true})).unwrap();
    // Set up the first copy only.
    let first = chips[0].clone();
    s.execute(
        "multiphysics.model.material",
        &json!({"id":id,"expected_revision":revision(&s),"bodies":[first],"conductivity_w_per_m_k":150.0,"power_w":0.5,"max_temperature_k":358.15}),
    )
    .unwrap();
    s.execute("multiphysics.parts.tag", &json!({"bodies":[first],"add_tags":["ic"]})).unwrap();
    s.execute(
        "multiphysics.model.goal",
        &json!({"id":id,"expected_revision":revision(&s),"name":"first_chip","kind":"body_max_temperature","body":first}),
    )
    .unwrap();
    let kept = s.execute("multiphysics.module.capture", &json!({"id":id,"component":"Board"})).unwrap();
    assert_eq!(kept["module"]["name"], "Board setup");
    assert_eq!(kept["module"]["bodies"][0]["body"], "U1", "named as the board names it: {kept}");
    assert_eq!(kept["placements"].as_array().unwrap().len(), 2, "{kept}");
    // Given to both copies in one undo step.
    let undo = s.undo.len();
    let applied = s.execute("multiphysics.module.apply", &json!({"id":id,"expected_revision":revision(&s),"module":"Board setup"})).unwrap();
    assert_eq!((applied["placements"].clone(), applied["bodies"].clone(), applied["missing"].clone()), (json!(2), json!(2), json!([])), "{applied}");
    assert_eq!(s.undo.len(), undo + 1);
    let study = s.doc.multiphysics.study(&id).unwrap().clone();
    let heat = study.model.as_ref().and_then(|l| l.heat.clone()).unwrap();
    for chip in &chips {
        let row = heat.materials.iter().find(|m| &&m.body == chip).unwrap_or_else(|| panic!("{chip}: {:?}", heat.materials));
        assert_eq!((row.power_w, row.max_temperature_k), (0.5, Some(358.15)));
        assert!(s.doc.multiphysics.parts.parts[*chip].tags.contains("ic"));
    }
    assert_eq!(study.model.as_ref().unwrap().goals.len(), 3, "the study's own goal and one per copy");
    // To a file and into a fresh design.
    let scratch = std::env::temp_dir().join(format!("sc-module-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&scratch);
    std::fs::create_dir_all(&scratch).unwrap();
    let path = scratch.join("board.json");
    s.execute("multiphysics.module.export", &json!({"module":"Board setup","path":path.to_string_lossy()})).unwrap();
    assert!(s.execute("multiphysics.module.export", &json!({"module":"Board setup","path":path.to_string_lossy()})).is_err(), "never overwrites");
    let mut other = Session::default();
    let imported = other.execute("multiphysics.module.import", &json!({"path":path.to_string_lossy(),"module":"From file"})).unwrap();
    assert_eq!(imported["module"]["component"], "Board");
    assert_eq!(other.execute("multiphysics.module.list", &json!({})).unwrap()["modules"][0]["name"], "From file");
    // No such component in the other design: applying says so.
    let other_id = {
        other.execute("solid.box", &json!({"length":10,"width":10,"height":10,"body_name":"Block"})).unwrap();
        other.execute("multiphysics.model.create", &json!({"name":"Other","cell_mm":2.0})).unwrap()["study"]["id"].as_str().unwrap().to_string()
    };
    let r = other.doc.multiphysics.study(&other_id).unwrap().revision;
    assert!(
        other
            .execute("multiphysics.module.apply", &json!({"id":other_id,"expected_revision":r,"module":"From file"}))
            .unwrap_err()
            .to_string()
            .contains("no component")
    );
    s.execute("multiphysics.module.remove", &json!({"module":"Board setup"})).unwrap();
    assert!(s.doc.multiphysics.modules.is_empty());
    let _ = std::fs::remove_dir_all(&scratch);
}

/// A brick in the duct made porous: it is no longer a wall the grid cuts out but a porous block
/// over the cells in its box; dropping the list makes it a wall again.
#[test]
fn a_body_made_porous_is_a_block_of_cells_not_a_wall() {
    let mut s = duct_session();
    s.execute("solid.box", &json!({"length":20,"width":24,"height":24,"corner":[40,8,8],"body_name":"Brick"})).unwrap();
    let id = s.execute("multiphysics.model.create", &json!({"name":"Porous","cell_mm":4.0})).unwrap()["study"]["id"].as_str().unwrap().to_string();
    let revision = |s: &Session| s.doc.multiphysics.study(&id).unwrap().revision;
    let porous = json!([{"body":"Brick","viscous_resistance_per_m2":1e6,"inertial_resistance_per_m":20.0}]);
    let reply = s.execute("multiphysics.model.set", &json!({"id":id,"expected_revision":revision(&s),"porous":porous})).unwrap();
    let case = &reply["study"]["case"];
    // 4 mm cells: centres 42…58 along x (cells 10 to 14), 10…30 along y and z (2 to 7).
    assert_eq!(case["porous_blocks"][0]["min"], json!([10, 2, 2]), "{}", case["porous_blocks"]);
    assert_eq!(case["porous_blocks"][0]["max"], json!([15, 8, 8]));
    assert!(case["bodies"].as_array().unwrap().iter().all(|b| b["name"] != "Brick"), "not a wall");
    // The duct alone is solid: the brick's volume is not counted as solid the grid lost.
    assert!((reply["solid_fraction"].as_f64().unwrap() - 1.0).abs() < 1e-6, "{}", reply["solid_fraction"]);
    let reply = s.execute("multiphysics.model.set", &json!({"id":id,"expected_revision":revision(&s),"porous":[]})).unwrap();
    assert!(reply["study"]["case"].get("porous_blocks").is_none());
    assert!(reply["study"]["case"]["bodies"].as_array().unwrap().iter().any(|b| b["name"] == "Brick"));
    let unknown = json!([{"body":"Nothing","viscous_resistance_per_m2":1.0,"inertial_resistance_per_m":0.0}]);
    assert!(s.execute("multiphysics.model.set", &json!({"id":id,"expected_revision":revision(&s),"porous":unknown})).is_err());
}

/// A wire above a plate in the duct, by commands: the case carries both electrodes in volts and
/// metres with the wire lumped; bodies the design lacks, electrodes on the same side and stray
/// parameters are refused; removing them takes the block out of the case.
#[test]
fn ionic_wind_electrodes_go_into_the_case_and_come_out_again() {
    let mut s = duct_session();
    s.execute("solid.box", &json!({"length":1,"width":32,"height":1,"corner":[50,4,28],"operation":"new","body_name":"Wire"})).unwrap();
    s.execute("solid.box", &json!({"length":12,"width":32,"height":4,"corner":[44,4,8],"operation":"new","body_name":"Plate"})).unwrap();
    let id = s.execute("multiphysics.model.create", &json!({"name":"Thruster","cell_mm":4.0})).unwrap()["study"]["id"].as_str().unwrap().to_string();
    let revision = |s: &Session| s.doc.multiphysics.study(&id).unwrap().revision;
    let wire = json!([{"body":"Wire","voltage_kv":12.0,"wire_diameter_mm":0.1}]);
    let plate = json!([{"body":"Plate"}]);
    let reply =
        s.execute("multiphysics.model.ion_wind", &json!({"id":id,"expected_revision":revision(&s),"emitters":wire,"collectors":plate})).unwrap();
    let ions = &reply["study"]["case"]["ion_wind"];
    assert_eq!(ions["emitters"][0]["body"], "Wire", "{ions}");
    assert!((ions["emitters"][0]["voltage_v"].as_f64().unwrap() - 12000.0).abs() < 1e-6, "{ions}");
    assert!((ions["emitters"][0]["wire_diameter_m"].as_f64().unwrap() - 1e-4).abs() < 1e-12, "{ions}");
    assert_eq!(ions["collectors"][0]["body"], "Plate", "{ions}");
    for bad in [
        json!({"id":id,"expected_revision":revision(&s),"emitters":[{"body":"Nothing","voltage_kv":12.0,"wire_diameter_mm":0.1}]}),
        json!({"id":id,"expected_revision":revision(&s),"collectors":[{"body":"Plate","voltage_kv":12.0}]}),
        json!({"id":id,"expected_revision":revision(&s),"grounded_sides":["below"]}),
        json!({"id":id,"expected_revision":revision(&s),"volts":3}),
    ] {
        assert!(s.execute("multiphysics.model.ion_wind", &bad).is_err(), "{bad}");
    }
    let reply = s.execute("multiphysics.model.ion_wind", &json!({"id":id,"expected_revision":revision(&s),"remove":true})).unwrap();
    assert!(reply["study"]["case"].get("ion_wind").is_none() && reply["study"]["model"].get("ion_wind").is_none(), "{reply}");
}

/// The environment of a study of the model, end to end by commands: the air around the duct,
/// dust counted inside it, a year of two seasons, one study per condition, and the year added up
/// from run folders on disk.
#[test]
fn a_climate_year_is_set_up_split_into_studies_and_added_up() {
    let mut s = duct_session();
    let reply = s.execute("multiphysics.model.create", &json!({"name":"Duct year","cell_mm":4.0})).unwrap();
    let id = reply["study"]["id"].as_str().unwrap().to_string();
    let revision = |s: &Session, id: &str| s.doc.multiphysics.study(id).unwrap().revision;
    // The flow goes to the graphics card, on a lattice twice as fine, and back to the processor.
    let reply = s.execute("multiphysics.model.set", &json!({"id":id,"expected_revision":revision(&s, &id),"gpu_refine":2})).unwrap();
    assert_eq!((&reply["study"]["model"]["gpu_refine"], &reply["study"]["case"]["gpu"]), (&json!(2), &json!({"refine":2})), "{reply}");
    assert!(s.execute("multiphysics.model.set", &json!({"id":id,"expected_revision":revision(&s, &id),"gpu_refine":17})).is_err());
    let reply = s.execute("multiphysics.model.set", &json!({"id":id,"expected_revision":revision(&s, &id),"gpu_refine":0})).unwrap();
    assert!(reply["study"]["model"].get("gpu_refine").is_none() && reply["study"]["case"].get("gpu").is_none(), "{reply}");
    // Surroundings belong to studies of the air around the model.
    let breeze = json!({"id":id,"expected_revision":revision(&s, &id),"breeze_m_per_s":0.2});
    assert!(s.execute("multiphysics.model.surroundings", &breeze).unwrap_err().to_string().contains("external"));
    s.execute(
        "multiphysics.model.set",
        &json!({"id":id,"expected_revision":revision(&s, &id),"analysis":"external","margin_mm":8.0,"close_thin_walls":true}),
    )
    .unwrap();
    s.execute("multiphysics.model.heat", &json!({"id":id,"expected_revision":revision(&s, &id),"enabled":true,"buoyancy":true})).unwrap();
    let reply = s.execute("multiphysics.model.surroundings", &json!({"id":id,"expected_revision":revision(&s, &id),"breeze_m_per_s":0.2})).unwrap();
    assert_eq!(reply["study"]["model"]["surroundings"]["breeze_from"], "-x", "{reply}");
    // Dust counted where it comes into the duct: its box less its 4 mm walls.
    let reply = s
        .execute(
            "multiphysics.model.dust",
            &json!({"id":id,"expected_revision":revision(&s, &id),"concentration_mg_per_m3":0.5,"inside_of":"Duct","inset_mm":4.0}),
        )
        .unwrap();
    assert_eq!(reply["study"]["model"]["dust"]["entry"], json!({"kind":"box","low_mm":[4.0,4.0,4.0],"high_mm":[96.0,36.0,36.0]}), "{reply}");
    assert_eq!(reply["study"]["case"]["dust"]["release"], "box");
    let too_thick = json!({"id":id,"expected_revision":revision(&s, &id),"inside_of":"Duct","inset_mm":30.0});
    assert!(s.execute("multiphysics.model.dust", &too_thick).is_err());
    // No condition studies before a climate, and no summary before them.
    assert!(s.execute("multiphysics.model.climate_studies", &json!({"id":id})).is_err());
    let seasons = json!([
        {"name":"winter","low_c":-4.0,"high_c":3.0,"dew_point_c":-5.0,"dust_mg_per_m3":0.1},
        {"name":"summer","low_c":14.0,"high_c":30.0,"dew_point_c":13.0,"dust_mg_per_m3":0.8}]);
    let reply = s.execute("multiphysics.model.climate", &json!({"id":id,"expected_revision":revision(&s, &id),"seasons":seasons})).unwrap();
    let conditions = reply["study"]["model"]["climate"]["conditions"].as_array().unwrap().clone();
    assert_eq!(conditions.len(), 8);
    assert!(s.execute("multiphysics.result.climate", &json!({"id":id})).unwrap_err().to_string().contains("condition studies"));
    let made = s.execute("multiphysics.model.climate_studies", &json!({"id":id})).unwrap();
    let studies: Vec<String> = made["studies"].as_array().unwrap().iter().map(|v| v.as_str().unwrap().to_string()).collect();
    assert_eq!(studies.len(), 8);
    // The summer afternoon's study: 30 °C air, its breeze and dust.
    let afternoon = studies[6].clone();
    let study = s.doc.multiphysics.study(&afternoon).unwrap().clone();
    assert_eq!(study.name, "Duct year · summer afternoon");
    // Built from the model as it is: a condition study can run.
    assert_eq!(s.execute("multiphysics.model.status", &json!({"id": afternoon})).unwrap()["current"], true);
    assert!((study.case["thermal"]["inflow_temperature_k"].as_f64().unwrap() - 303.15).abs() < 1e-9);
    assert_eq!(study.case["velocity_boundaries"].as_array().unwrap().iter().find(|r| r["patch"] == "left").unwrap()["value"]["x"], 0.25);
    // Making them again replaces them rather than adding more.
    s.execute("multiphysics.model.climate_studies", &json!({"id":id})).unwrap();
    assert_eq!(s.doc.multiphysics.studies.len(), 9);
    let studies: Vec<String> = s.doc.multiphysics.studies.iter().skip(1).map(|st| st.id.clone()).collect();
    // One run folder, for the summer afternoon: a deposit on the duct at 1e-12 kg/s, the duct's
    // coldest point at 31 °C.
    let folder = std::env::temp_dir().join(format!("solidcraft-climate-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&folder);
    std::fs::create_dir_all(&folder).unwrap();
    std::fs::write(folder.join("manifest.json"), "{}").unwrap();
    std::fs::write(folder.join("thermal_report.json"), r#"{"components":[{"name":"Duct","min_temperature_k":304.15,"max_temperature_k":305.15}]}"#)
        .unwrap();
    std::fs::write(folder.join("dust_deposition.json"), r#"{"amount_unit":"kg/s","entering":2e-12,"deposited":1e-12}"#).unwrap();
    std::fs::write(
        folder.join("dust_deposits.csv"),
        "class,diameter_m,x_m,y_m,z_m,target,amount,surface_temperature_k,time_s\n0,1e-5,0.01,0.01,0.01,Duct,1e-12,304.15,3\n",
    )
    .unwrap();
    let out = folder.join("summary");
    let summer = s.doc.multiphysics.study(&studies[6]).unwrap().name.clone();
    let runs = json!([{"study": summer, "directory": folder.to_string_lossy()}]);
    let reply = s.execute("multiphysics.result.climate", &json!({"id":id,"runs":runs,"directory":out.to_string_lossy()})).unwrap();
    let hours = 365.0 / 2.0 * 6.0;
    assert!((reply["dust_in_g_per_year"].as_f64().unwrap() - 2e-12 * hours * 3.6e6).abs() < 1e-15, "{reply}");
    assert_eq!(reply["missing"].as_array().unwrap().len(), 7);
    let duct = reply["parts"].as_array().unwrap().iter().find(|p| p["body"] == "Duct").unwrap();
    assert!((duct["dust_g_per_year"].as_f64().unwrap() - 1e-12 * hours * 3.6e6).abs() < 1e-15);
    // 13 °C dew point on a 31 °C surface: 33 %, not humid.
    assert_eq!(duct["humid_hours"], 0.0);
    assert_eq!(reply["files"], json!(["climate-parts.csv", "climate-deposits.csv", "climate.json"]));
    // The deposit's place is in the design's millimetres: the domain's corner plus 10 mm.
    let deposits = std::fs::read_to_string(out.join("climate-deposits.csv")).unwrap();
    assert!(deposits.lines().nth(1).unwrap().starts_with("2.000,2.000,2.000,Duct,"), "{deposits}");
    let _ = std::fs::remove_dir_all(&folder);
}

#[test]
fn an_acoustic_study_places_sources_and_microphones_around_the_model() {
    let mut s = duct_session();
    let reply = s.execute("multiphysics.acoustics.create", &json!({"name":"Duct noise","margin_mm":40.0})).unwrap();
    let id = reply["study"]["id"].as_str().unwrap().to_string();
    let case = &reply["study"]["case"];
    assert_eq!(case["solver"], "acoustic_fdtd3d", "{reply}");
    // 180 × 120 × 120 mm of air: 64 cells along x, within 64³.
    assert_eq!(case["dimensions"][0], 64, "{reply}");
    assert_eq!(case["bodies"][0]["name"], "Duct", "{reply}");
    let revision = |s: &Session| s.doc.multiphysics.study(&id).unwrap().revision;
    let r = revision(&s);
    let reply = s
        .execute(
            "multiphysics.acoustics.source",
            &json!({"id":id,"expected_revision":r,"name":"fan","point_mm":[-20.0,20.0,20.0],"signal":{"kind":"tone","frequency_hz":2000.0}}),
        )
        .unwrap();
    // Points in metres from the domain's low corner (-40, -40, -40) mm.
    assert_eq!(reply["study"]["case"]["sources"][0]["position_m"], json!([0.02, 0.06, 0.06]), "{reply}");
    assert_eq!(reply["study"]["case"]["map_frequencies_hz"], json!([2000.0]), "{reply}");
    let r = revision(&s);
    s.execute("multiphysics.acoustics.microphone", &json!({"id":id,"expected_revision":r,"name":"exit","point_mm":[120.0,20.0,20.0]})).unwrap();
    let r = revision(&s);
    let reply = s.execute("multiphysics.acoustics.set", &json!({"id":id,"expected_revision":r,"duration_s":0.02,"wall_absorption":0.2})).unwrap();
    assert_eq!(reply["study"]["model"]["acoustics"]["microphones"][0]["name"], "exit", "{reply}");
    assert_eq!(reply["study"]["case"]["duration_s"], 0.02, "{reply}");
    // Refusals: a stale revision, an unknown name, a point outside the air, no run yet.
    let r = revision(&s);
    assert!(s.execute("multiphysics.acoustics.microphone", &json!({"id":id,"expected_revision":r - 1,"name":"b","point_mm":[0,0,0]})).is_err());
    assert!(s.execute("multiphysics.acoustics.microphone", &json!({"id":id,"expected_revision":r,"name":"nope","remove":true})).is_err());
    assert!(s.execute("multiphysics.acoustics.set", &json!({"id":id,"expected_revision":r,"wall_absorption":1.5})).is_err());
    assert!(s.execute("multiphysics.acoustics.result", &json!({"id":id})).is_err());
    assert!(s.execute("multiphysics.acoustics.wav", &json!({"id":id,"microphone":"exit","path":"exit.wav"})).is_err());
    let r = revision(&s);
    s.execute("multiphysics.acoustics.microphone", &json!({"id":id,"expected_revision":r,"name":"exit","remove":true})).unwrap();
    assert!(s.doc.multiphysics.study(&id).unwrap().model.as_ref().unwrap().acoustics.as_ref().unwrap().microphones.is_empty());
    // A flow study of the model is not an acoustic one.
    let flow =
        s.execute("multiphysics.model.create", &json!({"name":"Duct flow","cell_mm":4.0})).unwrap()["study"]["id"].as_str().unwrap().to_string();
    let r = s.doc.multiphysics.study(&flow).unwrap().revision;
    let why =
        s.execute("multiphysics.acoustics.source", &json!({"id":flow,"expected_revision":r,"name":"x","point_mm":[0,0,0]})).unwrap_err().to_string();
    assert!(why.contains("not an acoustic study"), "{why}");
}

#[test]
fn an_antenna_study_takes_materials_ports_and_probes_and_warms_an_airflow_study() {
    let mut s = duct_session();
    let reply = s.execute("multiphysics.antenna.create", &json!({"name":"Duct radio","start_hz":1e9,"stop_hz":2e9})).unwrap();
    let id = reply["study"]["id"].as_str().unwrap().to_string();
    let case = &reply["study"]["case"];
    assert_eq!(case["solver"], "antenna_fdtd3d", "{reply}");
    // The design's body, copper until told otherwise; the template's own are gone.
    assert_eq!(case["bodies"].as_array().unwrap().len(), 1, "{reply}");
    assert_eq!(case["materials"]["Duct"]["kind"], "conductor", "{reply}");
    assert_eq!(case["ports"], json!([]), "{reply}");
    let revision = |s: &Session| s.doc.multiphysics.study(&id).unwrap().revision;
    let r = revision(&s);
    let reply = s
        .execute("multiphysics.antenna.material", &json!({"id":id,"expected_revision":r,"bodies":["Duct"],"material":{"kind":"dielectric","relative_permittivity":3.0,"loss_tangent":0.01}}))
        .unwrap();
    assert_eq!(reply["study"]["case"]["materials"]["Duct"]["relative_permittivity"], 3.0, "{reply}");
    let r = revision(&s);
    let reply = s
        .execute(
            "multiphysics.antenna.port",
            &json!({"id":id,"expected_revision":r,"name":"feed","from_mm":[10.0,0.0,0.0],"to_mm":[10.0,0.0,2.0],"across_mm":[0.0,1.0,0.0]}),
        )
        .unwrap();
    assert_eq!(reply["study"]["case"]["ports"][0]["to_m"], json!([0.01, 0.0, 0.002]), "{reply}");
    assert_eq!(reply["study"]["case"]["ports"][0]["resistance_ohm"], 50.0, "{reply}");
    let r = revision(&s);
    s.execute("multiphysics.antenna.probe", &json!({"id":id,"expected_revision":r,"name":"near","point_mm":[50.0,60.0,20.0]})).unwrap();
    let r = revision(&s);
    let reply = s.execute("multiphysics.antenna.set", &json!({"id":id,"expected_revision":r,"field_hz":[1.5e9],"power_w":2.0,"margin_mm":40.0})).unwrap();
    assert_eq!(reply["study"]["case"]["margin_m"], 0.04, "{reply}");
    assert_eq!(reply["study"]["case"]["power_w"], 2.0, "{reply}");
    // A lumped part: added, given another value, taken out.
    let r = revision(&s);
    let part = json!({"id":id,"expected_revision":r,"name":"C1","from_mm":[20.0,0.0,0.0],"to_mm":[20.0,0.0,2.0],"across_mm":[0.0,0.5,0.0],"capacitance_f":1e-12});
    let reply = s.execute("multiphysics.antenna.lumped", &part).unwrap();
    assert_eq!(reply["study"]["case"]["lumped"][0]["to_m"], json!([0.02, 0.0, 0.002]), "{reply}");
    assert_eq!(reply["study"]["case"]["lumped"][0]["capacitance_f"], json!(1e-12), "{reply}");
    let r = revision(&s);
    let reply =
        s.execute("multiphysics.antenna.lumped", &json!({"id":id,"expected_revision":r,"name":"C1","resistance_ohm":2.0,"capacitance_f":0.0})).unwrap();
    assert_eq!(reply["study"]["case"]["lumped"][0]["resistance_ohm"], 2.0, "{reply}");
    assert!(reply["study"]["case"]["lumped"][0].get("capacitance_f").is_none(), "{reply}");
    let r = revision(&s);
    assert!(s.execute("multiphysics.antenna.lumped", &json!({"id":id,"expected_revision":r,"name":"C1","resistance_ohm":0.0})).is_err());
    let reply = s.execute("multiphysics.antenna.lumped", &json!({"id":id,"expected_revision":r,"name":"C1","remove":true})).unwrap();
    assert!(reply["study"]["case"].get("lumped").is_none(), "{reply}");
    // Refusals: a stale revision, an unknown body, a slanted port, a field outside the band, no run.
    let r = revision(&s);
    assert!(s.execute("multiphysics.antenna.probe", &json!({"id":id,"expected_revision":r - 1,"name":"b","point_mm":[0,0,0]})).is_err());
    assert!(s.execute("multiphysics.antenna.material", &json!({"id":id,"expected_revision":r,"bodies":["nope"]})).is_err());
    assert!(s.execute("multiphysics.antenna.port", &json!({"id":id,"expected_revision":r,"name":"x","from_mm":[0,0,0],"to_mm":[1,0,1]})).is_err());
    assert!(s.execute("multiphysics.antenna.set", &json!({"id":id,"expected_revision":r,"field_hz":[5e9]})).is_err());
    assert!(s.execute("multiphysics.antenna.result", &json!({"id":id})).is_err());
    // An airflow study asks it for heat only once it has a run.
    let flow =
        s.execute("multiphysics.model.create", &json!({"name":"Duct flow","cell_mm":4.0})).unwrap()["study"]["id"].as_str().unwrap().to_string();
    let r = s.doc.multiphysics.study(&flow).unwrap().revision;
    s.execute("multiphysics.model.heat", &json!({"id":flow,"expected_revision":r,"enabled":true})).unwrap();
    let r = s.doc.multiphysics.study(&flow).unwrap().revision;
    let why = s.execute("multiphysics.model.light_heat", &json!({"id":flow,"expected_revision":r,"from":id})).unwrap_err().to_string();
    assert!(why.contains("no run yet"), "{why}");
    let why = s.execute("multiphysics.antenna.set", &json!({"id":flow,"expected_revision":r,"power_w":1.0})).unwrap_err().to_string();
    assert!(why.contains("not an antenna study"), "{why}");
}

#[test]
fn an_optical_study_places_emitters_receivers_and_detectors_around_the_model() {
    let mut s = duct_session();
    let reply = s.execute("multiphysics.optics.create", &json!({"name":"Duct curtain"})).unwrap();
    let id = reply["study"]["id"].as_str().unwrap().to_string();
    let case = &reply["study"]["case"];
    assert_eq!(case["solver"], "optics_raytrace3d", "{reply}");
    // The design's body, in metres from the design's origin; the template's own are gone.
    assert_eq!(case["bodies"].as_array().unwrap().len(), 1, "{reply}");
    assert_eq!(case["bodies"][0]["name"], "Duct", "{reply}");
    assert_eq!(case["default_surface"], json!({"kind": "absorb"}), "{reply}");
    let revision = |s: &Session| s.doc.multiphysics.study(&id).unwrap().revision;
    let r = revision(&s);
    let reply = s
        .execute(
            "multiphysics.optics.source",
            &json!({"id":id,"expected_revision":r,"name":"ir","point_mm":[-50.0,20.0,20.0],"direction":[1,0,0],"half_angle_deg":5.0,"power_w":0.01,"rays":2000,"wavelength_nm":940.0}),
        )
        .unwrap();
    assert_eq!(reply["study"]["case"]["sources"][0]["position_m"], json!([-0.05, 0.02, 0.02]), "{reply}");
    assert_eq!(reply["study"]["case"]["sources"][0]["wavelength_nm"], json!(940.0), "{reply}");
    let r = revision(&s);
    s.execute(
        "multiphysics.optics.receiver",
        &json!({"id":id,"expected_revision":r,"name":"rx","point_mm":[150.0,20.0,20.0],"normal":[-1,0,0],"radius_mm":2.0,"paired_source":"ir"}),
    )
    .unwrap();
    let r = revision(&s);
    let reply = s
        .execute("multiphysics.optics.detector", &json!({"id":id,"expected_revision":r,"name":"wall","center_mm":[160.0,20.0,20.0],"normal":[-1,0,0],"width_mm":80.0,"height_mm":60.0,"cells":[16,12]}))
        .unwrap();
    // Facing along x, its height runs along the design's z.
    assert_eq!(reply["study"]["case"]["detectors"][0]["up"], json!([0.0, 0.0, 1.0]), "{reply}");
    assert_eq!(reply["study"]["case"]["detectors"][0]["width_m"], json!(0.08), "{reply}");
    let r = revision(&s);
    s.execute("multiphysics.optics.surface", &json!({"id":id,"expected_revision":r,"body":"Duct","surface":{"kind":"mirror","reflectance":0.9}}))
        .unwrap();
    let r = revision(&s);
    let reply = s.execute("multiphysics.optics.set", &json!({"id":id,"expected_revision":r,"test_objects":["Duct"],"max_bounces":20})).unwrap();
    let case = &reply["study"]["case"];
    assert_eq!(case["surfaces"]["Duct"], json!({"kind":"mirror","reflectance":0.9}), "{reply}");
    assert_eq!(case["test_objects"], json!(["Duct"]), "{reply}");
    assert_eq!(case["receivers"][0]["paired_source"], "ir", "{reply}");
    assert_eq!(case["max_bounces"], 20, "{reply}");
    // Refusals: a stale revision, an unknown name, bad values, no run yet.
    let r = revision(&s);
    assert!(
        s.execute("multiphysics.optics.receiver", &json!({"id":id,"expected_revision":r - 1,"name":"b","point_mm":[0,0,0],"normal":[1,0,0]}))
            .is_err()
    );
    assert!(s.execute("multiphysics.optics.detector", &json!({"id":id,"expected_revision":r,"name":"nope","remove":true})).is_err());
    assert!(
        s.execute("multiphysics.optics.surface", &json!({"id":id,"expected_revision":r,"body":"Duct","surface":{"kind":"refract","index":0.5}}))
            .is_err()
    );
    assert!(s.execute("multiphysics.optics.source", &json!({"id":id,"expected_revision":r,"name":"new","point_mm":[0,0,0]})).is_err());
    assert!(s.execute("multiphysics.optics.receiver", &json!({"id":id,"expected_revision":r,"name":"rx","paired_source":"ghost"})).is_err());
    assert!(s.execute("multiphysics.optics.result", &json!({"id":id})).is_err());
    // The room's light: its openings need it, its rotor must be a body of the study.
    let r = revision(&s);
    let intake =
        json!({"id":id,"expected_revision":r,"name":"intake","center_mm":[0.0,20.0,20.0],"normal":[-1,0,0],"width_mm":40.0,"height_mm":30.0});
    assert!(s.execute("multiphysics.optics.opening", &intake).is_err());
    s.execute(
        "multiphysics.optics.room_light",
        &json!({"id":id,"expected_revision":r,"rays":20000,"spinning":[{"body":"Duct","center_mm":[0,20,20],"axis":[1,0,0]}]}),
    )
    .unwrap();
    let mut intake = intake;
    intake["expected_revision"] = json!(revision(&s));
    let reply = s.execute("multiphysics.optics.opening", &intake).unwrap();
    let room = &reply["study"]["case"]["room_light"];
    assert_eq!((&room["illuminance_lux"], &room["openings"][0]["up"]), (&json!(500.0), &json!([0.0, 0.0, 1.0])), "{reply}");
    assert_eq!(room["spinning"][0]["body"], "Duct", "{reply}");
    let r = revision(&s);
    let foam = json!({"kind":"foam","scattering_per_m":800.0,"absorption_per_m":50.0});
    let reply = s.execute("multiphysics.optics.surface", &json!({"id":id,"expected_revision":r,"body":"Duct","surface":foam})).unwrap();
    assert_eq!(reply["study"]["case"]["surfaces"]["Duct"]["kind"], "foam", "{reply}");
    // Removing the emitter leaves its receiver watching nothing.
    let r = revision(&s);
    s.execute("multiphysics.optics.source", &json!({"id":id,"expected_revision":r,"name":"ir","remove":true})).unwrap();
    let link = s.doc.multiphysics.study(&id).unwrap().model.clone().unwrap();
    assert!(link.optics.as_ref().unwrap().sources.is_empty() && link.optics.as_ref().unwrap().receivers[0].paired_source.is_none());
    // Neither an acoustic nor a flow study is an optical one, nor the other way round.
    let r = revision(&s);
    let why = s
        .execute("multiphysics.acoustics.microphone", &json!({"id":id,"expected_revision":r,"name":"m","point_mm":[0,0,0]}))
        .unwrap_err()
        .to_string();
    assert!(why.contains("not an acoustic study"), "{why}");
    let flow =
        s.execute("multiphysics.model.create", &json!({"name":"Duct flow","cell_mm":4.0})).unwrap()["study"]["id"].as_str().unwrap().to_string();
    let r = s.doc.multiphysics.study(&flow).unwrap().revision;
    let why = s
        .execute("multiphysics.optics.source", &json!({"id":flow,"expected_revision":r,"name":"x","point_mm":[0,0,0],"direction":[1,0,0]}))
        .unwrap_err()
        .to_string();
    assert!(why.contains("not an optical study"), "{why}");
}

#[test]
fn an_optical_study_takes_a_discs_grooves_spectrum_meters_and_cameras() {
    let mut s = duct_session();
    let reply = s.execute("multiphysics.optics.create", &json!({"name":"Disc"})).unwrap();
    let id = reply["study"]["id"].as_str().unwrap().to_string();
    let run = |s: &mut Session, command: &str, mut params: serde_json::Value| {
        params["id"] = json!(id);
        params["expected_revision"] = json!(s.doc.multiphysics.study(&id).unwrap().revision);
        s.execute(&format!("multiphysics.optics.{command}"), &params)
    };
    let disc = json!({"kind":"grating","period_nm":740.0,"grooves":{"shape":"circular","center_mm":[50,20,40],"axis":[0,0,1]},"reflectance":0.8,"depth_nm":190.0});
    let reply = run(&mut s, "surface", json!({"body":"Duct","surface":disc})).unwrap();
    assert_eq!(reply["study"]["case"]["surfaces"]["Duct"]["grooves"]["center_m"], json!([0.05, 0.02, 0.04]), "{reply}");
    // A point, then the same meter over an area.
    let reply = run(&mut s, "spectrometer", json!({"name":"wall","center_mm":[0,0,200],"normal":[0,0,-1]})).unwrap();
    assert_eq!(reply["study"]["case"]["spectrometers"][0]["radius_m"], json!(0.001), "{reply}");
    let reply = run(&mut s, "spectrometer", json!({"name":"wall","size_mm":[20,10],"range_nm":[400,700]})).unwrap();
    let meter = &reply["study"]["case"]["spectrometers"][0];
    assert_eq!((&meter["area_m"], meter.get("radius_m"), &meter["range_nm"]), (&json!([0.02, 0.01]), None, &json!([400.0, 700.0])), "{reply}");
    run(&mut s, "camera", json!({"name":"eye","eye_mm":[300,0,200],"target_mm":[50,20,20],"white_level":9.0})).unwrap();
    let reply = run(&mut s, "camera", json!({"name":"eye","pixels":[320,200],"white_level":0.0})).unwrap();
    let camera = &reply["study"]["case"]["cameras"][0];
    assert_eq!((&camera["pixels"], &camera["eye_m"], camera.get("white_level")), (&json!([320, 200]), &json!([0.3, 0.0, 0.2]), None), "{reply}");
    for (command, params) in [
        ("surface", json!({"body":"Duct","surface":{"kind":"grating","period_nm":1.0,"grooves":{"shape":"straight","along":[1,0,0]},"reflectance":1.0,"depth_nm":0.0}})),
        ("spectrometer", json!({"name":"new","center_mm":[0,0,0]})),
        ("spectrometer", json!({"name":"wall","size_mm":[20,10],"radius_mm":1.0})),
        ("spectrometer", json!({"name":"ghost","remove":true})),
        ("camera", json!({"name":"new","eye_mm":[0,0,0]})),
        ("camera", json!({"name":"eye","pixels":[4000,4000]})),
    ] {
        assert!(run(&mut s, command, params.clone()).is_err(), "{command} {params}");
    }
    run(&mut s, "spectrometer", json!({"name":"wall","remove":true})).unwrap();
    let reply = run(&mut s, "camera", json!({"name":"eye","remove":true})).unwrap();
    assert!(reply["study"]["case"].get("cameras").is_none() && reply["study"]["case"].get("spectrometers").is_none(), "{reply}");
}

#[test]
fn a_scintillator_study_is_set_up_and_takes_only_an_optical_runs_room_light() {
    let mut s = duct_session();
    let reply = s.execute("multiphysics.scintillator.create", &json!({"name":"GOS pixel"})).unwrap();
    let id = reply["study"]["id"].as_str().unwrap().to_string();
    assert_eq!(reply["study"]["case"]["solver"], "xray_scintillator", "{reply}");
    let revision = |s: &Session| s.doc.multiphysics.study(&id).unwrap().revision;
    let r = revision(&s);
    let array = json!({"crystal":"cdwo4","thickness_mm":2.0,"pitch_mm":[1.2,1.0],"septum_mm":0.1});
    let reply = s
        .execute("multiphysics.scintillator.set", &json!({"id":id,"expected_revision":r,"array":array,"stray_light":{"illuminance_lux":0.0}}))
        .unwrap();
    let case = &reply["study"]["case"];
    assert_eq!((&case["array"]["crystal"], case.get("stray_light")), (&json!("cdwo4"), None), "{reply}");
    assert_eq!(case["beam"]["tube_kvp"], json!(120.0), "{reply}");
    // Refusals: a stale revision, an unknown material, no run yet, a study of another kind.
    assert!(s.execute("multiphysics.scintillator.set", &json!({"id":id,"expected_revision":r,"view_ms":1.0})).is_err());
    let r = revision(&s);
    let cheese = json!({"crystal":"cheese","thickness_mm":2.0,"pitch_mm":[1.2,1.0],"septum_mm":0.1});
    assert!(s.execute("multiphysics.scintillator.set", &json!({"id":id,"expected_revision":r,"array":cheese})).is_err());
    assert!(s.execute("multiphysics.scintillator.result", &json!({"id":id})).is_err());
    let why = s.execute("multiphysics.scintillator.room_light", &json!({"id":id,"expected_revision":r,"from":id})).unwrap_err().to_string();
    assert!(why.contains("not an optical study"), "{why}");
    let box_light = s.execute("multiphysics.optics.create", &json!({"name":"Box"})).unwrap()["study"]["id"].as_str().unwrap().to_string();
    let why = s.execute("multiphysics.scintillator.room_light", &json!({"id":id,"expected_revision":r,"from":box_light})).unwrap_err().to_string();
    assert!(why.contains("no run yet"), "{why}");
    let r = s.doc.multiphysics.study(&box_light).unwrap().revision;
    assert!(s.execute("multiphysics.scintillator.set", &json!({"id":box_light,"expected_revision":r,"view_ms":1.0})).is_err());
}

#[test]
fn an_x_ray_tubes_magnets_and_currents_are_set() {
    let mut s = duct_session();
    let reply = s.execute("multiphysics.xray_tube.create", &json!({"name":"Tube"})).unwrap();
    let id = reply["study"]["id"].as_str().unwrap().to_string();
    assert_eq!(reply["study"]["case"]["solver"], "xray_tube_steering", "{reply}");
    let revision = |s: &Session| s.doc.multiphysics.study(&id).unwrap().revision;
    let run = |s: &mut Session, command: &str, mut params: serde_json::Value| {
        params["id"] = json!(id);
        params["expected_revision"] = json!(s.doc.multiphysics.study(&id).unwrap().revision);
        s.execute(command, &params)
    };
    // One current for the only coil, and the sweep is gone.
    let reply = run(&mut s, "multiphysics.xray_tube.current", json!({"current_a":1.5})).unwrap();
    let case = &reply["study"]["case"];
    assert_eq!((&case["coils"][0]["current_a"], case.get("sweep")), (&json!(1.5), None), "{reply}");
    let mut second = case["coils"][0].clone();
    second["name"] = json!("Side");
    second["axis"] = json!([1.0, 0.0, 0.0]);
    let reply = run(&mut s, "multiphysics.xray_tube.coil", json!({"name":"Side","coil":second})).unwrap();
    assert_eq!(reply["study"]["case"]["coils"].as_array().unwrap().len(), 2, "{reply}");
    run(&mut s, "multiphysics.xray_tube.current", json!({"sweep":{"coil":"Side","from":-1.0,"to":1.0,"steps":3}})).unwrap();
    // A renamed coil stays the one that is swept; a removed one takes the sweep with it.
    second["name"] = json!("Flank");
    let reply = run(&mut s, "multiphysics.xray_tube.coil", json!({"name":"Side","coil":second})).unwrap();
    assert_eq!(reply["study"]["case"]["sweep"]["coil"], "Flank", "{reply}");
    let reply = run(&mut s, "multiphysics.xray_tube.coil", json!({"name":"Flank","remove":true})).unwrap();
    assert!(reply["study"]["case"].get("sweep").is_none(), "{reply}");
    let reply = run(&mut s, "multiphysics.xray_tube.set", json!({"switch_ms":0.0,"electrons":50})).unwrap();
    let case = &reply["study"]["case"];
    assert_eq!((case.get("switch_ms"), &case["electrons"]), (None, &json!(50)), "{reply}");
    // Refusals: no such coil, both a current and a sweep, neither, a tube without voltage, no run
    // yet, a stale revision.
    for (command, params) in [
        ("multiphysics.xray_tube.current", json!({"coil":"ghost","current_a":1.0})),
        ("multiphysics.xray_tube.current", json!({"current_a":1.0,"sweep":{"from":0.0,"to":1.0,"steps":3}})),
        ("multiphysics.xray_tube.current", json!({})),
        ("multiphysics.xray_tube.coil", json!({"name":"ghost","remove":true})),
        ("multiphysics.xray_tube.set", json!({"tube":{"tube_kvp":0.0,"cathode_m":[0,0,1],"target_m":[0,0,0],"anode_normal":[0,0,1]}})),
    ] {
        assert!(run(&mut s, command, params.clone()).is_err(), "{command} {params}");
    }
    assert!(s.execute("multiphysics.xray_tube.result", &json!({"id":id})).is_err());
    let r = revision(&s);
    assert!(s.execute("multiphysics.xray_tube.set", &json!({"id":id,"expected_revision":r + 5,"electrons":60})).is_err());
}

#[test]
fn an_anodes_disc_housing_and_exposures_are_set() {
    let mut s = duct_session();
    let reply = s.execute("multiphysics.xray_anode.create", &json!({"name":"Tube"})).unwrap();
    let id = reply["study"]["id"].as_str().unwrap().to_string();
    assert_eq!(reply["study"]["case"]["solver"], "xray_anode_heat", "{reply}");
    let run = |s: &mut Session, command: &str, mut params: serde_json::Value| {
        params["id"] = json!(id);
        params["expected_revision"] = json!(s.doc.multiphysics.study(&id).unwrap().revision);
        s.execute(command, &params)
    };
    let case = reply["study"]["case"].clone();
    let spiral = json!({"name":"Cardiac","kv":100.0,"ma":700.0,"seconds":5.0,"pause_s":60.0});
    let reply = run(&mut s, "multiphysics.xray_anode.exposure", json!({"name":"Cardiac","exposure":spiral})).unwrap();
    assert_eq!(reply["study"]["case"]["exposures"].as_array().unwrap().len(), case["exposures"].as_array().unwrap().len() + 1, "{reply}");
    let mut longer = spiral.clone();
    longer["seconds"] = json!(8.0);
    let reply = run(&mut s, "multiphysics.xray_anode.exposure", json!({"name":"Cardiac","exposure":longer})).unwrap();
    assert_eq!(reply["study"]["case"]["exposures"][2]["seconds"], json!(8.0), "{reply}");
    run(&mut s, "multiphysics.xray_anode.exposure", json!({"name":"Cardiac","remove":true})).unwrap();
    // A fixed anode of tungsten in copper, without a housing.
    let button = json!({"diameter_m":0.04,"angle_deg":20.0,"layers":[{"material":"tungsten","thickness_m":0.002},{"material":"copper","thickness_m":0.04}]});
    let reply = run(&mut s, "multiphysics.xray_anode.set", json!({"anode":button,"remove_housing":true,"repeats":2,"limits":{"track_c":2400.0}})).unwrap();
    let case = &reply["study"]["case"];
    assert_eq!((&case["repeats"], &case["limits"]["track_c"], case.get("housing")), (&json!(2), &json!(2400.0), None), "{reply}");
    let housing = json!({"heat_capacity_j_per_k":5000.0,"cooling_w_per_k":10.0});
    for (command, params) in [
        ("multiphysics.xray_anode.set", json!({"repeats":0})),
        ("multiphysics.xray_anode.set", json!({"focal_spot_m":[0.0,0.001]})),
        ("multiphysics.xray_anode.set", json!({"housing":housing,"remove_housing":true})),
        ("multiphysics.xray_anode.set", json!({"anode":{"diameter_m":0.04,"angle_deg":20.0,"rotation_hz":50.0,"layers":[{"material":"tungsten","thickness_m":0.002}]}})),
        ("multiphysics.xray_anode.exposure", json!({"name":"ghost","remove":true})),
        ("multiphysics.xray_anode.exposure", json!({"name":"Scout"})),
        ("multiphysics.xray_anode.exposure", json!({"name":"Scout","exposure":{"name":"Scout","kv":1000.0,"ma":1.0,"seconds":1.0}})),
    ] {
        assert!(run(&mut s, command, params.clone()).is_err(), "{command} {params}");
    }
    assert!(s.execute("multiphysics.xray_anode.result", &json!({"id":id})).is_err());
    let other = s.execute("multiphysics.corrosion.create", &json!({"name":"Rings"})).unwrap()["study"]["id"].as_str().unwrap().to_string();
    assert!(s.execute("multiphysics.xray_anode.set", &json!({"id":other,"expected_revision":1,"repeats":2})).is_err());
}

#[test]
fn a_contacts_air_coatings_and_contact_are_set() {
    let mut s = duct_session();
    let reply = s.execute("multiphysics.corrosion.create", &json!({"name":"Rings"})).unwrap();
    let id = reply["study"]["id"].as_str().unwrap().to_string();
    assert_eq!(reply["study"]["case"]["solver"], "contact_corrosion", "{reply}");
    let run = |s: &mut Session, command: &str, mut params: serde_json::Value| {
        params["id"] = json!(id);
        params["expected_revision"] = json!(s.doc.multiphysics.study(&id).unwrap().revision);
        s.execute(command, &params)
    };
    let case = reply["study"]["case"].clone();
    let sulphur = json!({"name":"Beside the pond","days":10.0,"temperature_c":25.0,"relative_humidity_pct":80.0,"air":{"h2s_ppb":50.0}});
    let reply = run(&mut s, "multiphysics.corrosion.period", json!({"name":"Beside the pond","period":sulphur})).unwrap();
    assert_eq!(reply["study"]["case"]["periods"].as_array().unwrap().len(), case["periods"].as_array().unwrap().len() + 1, "{reply}");
    run(&mut s, "multiphysics.corrosion.period", json!({"name":"Beside the pond","remove":true})).unwrap();
    // The contact follows a renamed surface, and goes with a removed one.
    let mut ring = case["surfaces"][0].clone();
    ring["name"] = json!("Gold ring");
    ring["layers"] = json!([{"metal":"gold","thickness_m":1e-6},{"metal":"copper"}]);
    let reply = run(&mut s, "multiphysics.corrosion.surface", json!({"name":"Slip ring","surface":ring})).unwrap();
    assert_eq!(reply["study"]["case"]["contact"]["surfaces"], json!(["Gold ring", "Brush"]), "{reply}");
    let reply = run(&mut s, "multiphysics.corrosion.surface", json!({"name":"Gold ring","remove":true})).unwrap();
    assert!(reply["study"]["case"].get("contact").is_none(), "{reply}");
    let contact = json!({"surfaces":["Brush","Copper terminal"],"force_n":2.0});
    let reply = run(&mut s, "multiphysics.corrosion.set", json!({"years":3.0,"contact":contact})).unwrap();
    let case = &reply["study"]["case"];
    assert_eq!((&case["years"], &case["contact"]["force_n"]), (&json!(3.0), &json!(2.0)), "{reply}");
    for (command, params) in [
        ("multiphysics.corrosion.set", json!({"years":0.0})),
        ("multiphysics.corrosion.set", json!({"contact":{"surfaces":["Brush","ghost"],"force_n":2.0}})),
        ("multiphysics.corrosion.set", json!({"contact":contact,"remove_contact":true})),
        ("multiphysics.corrosion.period", json!({"name":"ghost","remove":true})),
        ("multiphysics.corrosion.surface", json!({"name":"Brush"})),
        ("multiphysics.corrosion.surface", json!({"name":"Brush","surface":{"name":"Brush","layers":[{"metal":"gold","thickness_m":1e-6}]}})),
    ] {
        assert!(run(&mut s, command, params.clone()).is_err(), "{command} {params}");
    }
    assert!(s.execute("multiphysics.corrosion.result", &json!({"id":id})).is_err());
}

#[test]
fn a_vibration_study_gives_the_models_bodies_materials_supports_and_forces() {
    let mut s = duct_session();
    let reply = s.execute("multiphysics.vibration.create", &json!({"name":"Duct walls"})).unwrap();
    let id = reply["study"]["id"].as_str().unwrap().to_string();
    let case = &reply["study"]["case"];
    assert_eq!(case["solver"], "structural_modal3d", "{reply}");
    assert_eq!(case["bodies"].as_array().unwrap().len(), 1, "{reply}");
    assert_eq!(case["bodies"][0]["name"], "Duct", "{reply}");
    assert_eq!(case["default_material"]["young_modulus_pa"], json!(200e9), "{reply}");
    // The case starts at the bodies' low corner, where the status puts the study's domain.
    let origin: [f64; 3] = serde_json::from_value(reply["origin_mm"].clone()).unwrap();
    let status = s.execute("multiphysics.model.status", &json!({"id":id})).unwrap();
    assert_eq!(serde_json::from_value::<[[f64; 3]; 2]>(status["domain_mm"].clone()).unwrap()[0], origin, "{status}");
    let revision = |s: &Session| s.doc.multiphysics.study(&id).unwrap().revision;
    let aluminium = json!({"young_modulus_gpa":69.0,"poisson_ratio":0.33,"density_kg_per_m3":2700.0});
    let r = revision(&s);
    s.execute("multiphysics.vibration.material", &json!({"id":id,"expected_revision":r,"body":"Duct","material":aluminium})).unwrap();
    let r = revision(&s);
    let hi = origin.map(|v| v + 5.0);
    s.execute(
        "multiphysics.vibration.support",
        &json!({"id":id,"expected_revision":r,"name":"foot","hold":{"kind":"box","min_mm":origin,"max_mm":hi}}),
    )
    .unwrap();
    let r = revision(&s);
    s.execute(
        "multiphysics.vibration.force",
        &json!({"id":id,"expected_revision":r,"name":"fan","point_mm":hi,"direction":[0,0,1],"amplitude_n":2.0}),
    )
    .unwrap();
    let r = revision(&s);
    s.execute("multiphysics.vibration.probe", &json!({"id":id,"expected_revision":r,"name":"accelerometer","point_mm":origin})).unwrap();
    let r = revision(&s);
    let reply =
        s.execute("multiphysics.vibration.set", &json!({"id":id,"expected_revision":r,"cell_mm":2.0,"modes":6,"damping_ratio":0.01})).unwrap();
    let case = &reply["study"]["case"];
    assert_eq!(case["materials"]["Duct"]["density_kg_per_m3"], json!(2700.0), "{reply}");
    assert_eq!(case["supports"][0]["min_m"], json!([0.0, 0.0, 0.0]), "{reply}");
    assert_eq!(case["forces"][0]["amplitude_n"], json!(2.0), "{reply}");
    assert!(case["probes"][0].get("direction").is_none(), "{reply}");
    assert_eq!((&case["cell_m"], &case["modes"]), (&json!(0.002), &json!(6)), "{reply}");
    // Refusals: a stale revision, unknown names, bad values, no run yet.
    let r = revision(&s);
    for (command, params) in [
        ("support", json!({"id":id,"expected_revision":r - 1,"name":"foot","remove":true})),
        ("support", json!({"id":id,"expected_revision":r,"name":"nope","remove":true})),
        ("support", json!({"id":id,"expected_revision":r,"name":"ghost","hold":{"kind":"body","body":"Ghost"}})),
        ("material", json!({"id":id,"expected_revision":r,"material":{"young_modulus_gpa":1.0,"poisson_ratio":0.5,"density_kg_per_m3":1.0}})),
        ("force", json!({"id":id,"expected_revision":r,"name":"new","point_mm":[0,0,0]})),
        ("probe", json!({"id":id,"expected_revision":r,"name":"fan","point_mm":[0,0,0]})),
        ("set", json!({"id":id,"expected_revision":r,"modes":51})),
        ("result", json!({"id":id})),
    ] {
        assert!(s.execute(&format!("multiphysics.vibration.{command}"), &params).is_err(), "{command} {params}");
    }
    assert_eq!(revision(&s), r);
    // Zero asks for the automatic cell size again.
    s.execute("multiphysics.vibration.set", &json!({"id":id,"expected_revision":r,"cell_mm":0.0})).unwrap();
    assert!(s.doc.multiphysics.study(&id).unwrap().model.as_ref().unwrap().vibration.as_ref().unwrap().cell_mm.is_none());
    let r = revision(&s);
    let why = s.execute("multiphysics.optics.set", &json!({"id":id,"expected_revision":r,"seed":1})).unwrap_err().to_string();
    assert!(why.contains("not an optical study"), "{why}");
}

#[test]
fn a_blower_study_goes_from_the_fan_to_its_report() {
    let mut s = Session::default();
    let designs = s.execute("multiphysics.blower.designs", &json!({})).unwrap();
    let fans = designs["designs"].as_array().unwrap();
    assert_eq!(fans[0]["variant"]["id"], "baseline");
    // Every change keeps the outside, the balance and a sound impeller.
    for fan in fans {
        assert_eq!(fan["fault"], "", "{fan}");
        assert_eq!(fan["size_mm"][2], fans[0]["size_mm"][2]);
        assert!(fan["imbalance_g_mm"].as_f64().unwrap() < 0.05, "{fan}");
    }
    let built = s.execute("multiphysics.blower.build", &json!({"blockage": {"inlet": 50.0, "outlet": 25.0, "pattern": "asymmetric"}})).unwrap();
    let bodies = built["bodies"].as_array().unwrap().len();
    assert!(bodies >= 3, "{built}");
    assert_eq!(s.world_state().unwrap().bodies.len(), bodies);
    // A fan that cannot be made changes nothing.
    assert!(s.execute("multiphysics.blower.build", &json!({"design": {"blades": 0}})).is_err());
    assert_eq!(s.world_state().unwrap().bodies.len(), bodies);

    let folder = std::env::temp_dir().join(format!("solidcraft-blower-command-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&folder);
    let (study, out) = (folder.join("study"), folder.join("out"));
    let at = |more: Value| {
        let mut all = json!({"directory": study.to_string_lossy()});
        all.as_object_mut().unwrap().extend(more.as_object().unwrap().clone());
        all
    };
    std::fs::create_dir_all(&folder).unwrap();
    s.execute("multiphysics.blower.study.create", &at(json!({"name": "Laptop"}))).unwrap();
    let added = s.execute("multiphysics.blower.study.add", &at(json!({"matrix": {"variants": ["baseline", "combined"]}, "settings": {}}))).unwrap();
    assert_eq!(added["added"].as_array().unwrap().len(), 2, "{added}");
    assert!(added["work"].as_f64().unwrap() > 1e9);
    let status = s.execute("multiphysics.blower.study.status", &at(json!({}))).unwrap();
    assert_eq!((status["running"].as_bool(), status["runs"][0]["state"].as_str()), (Some(false), Some("waiting")));
    // Without a solver nothing starts, and nothing is made up.
    assert!(s.execute("multiphysics.blower.study.start", &at(json!({}))).is_err());
    assert_eq!(s.execute("multiphysics.blower.study.results", &at(json!({}))).unwrap()["rows"], json!([]));

    let names: Vec<String> = added["added"].as_array().unwrap().iter().map(|n| n.as_str().unwrap().to_owned()).collect();
    for (name, level) in names.iter().zip([30.0, 27.0]) {
        let run = study.join("runs").join(name);
        std::fs::create_dir_all(&run).unwrap();
        let mics: Vec<_> = solidcraft_multiphysics::blower_study::microphones().iter()
            .map(|(m, _)| json!({"name": m, "a_weighted_db": level, "bands": [{"centre_hz": 1000.0, "level_db": level}], "spectrum": {"frequency_hz": [500.0, 1000.0], "level_db": [10.0, level]}})).collect();
        let report = json!({"true_sound_speed": true, "valid_up_to_hz": 6700.0, "planes": [{"name": "outlet", "static_pressure_pa": 20.0}, {"name": "upper inlet", "flow_m3_per_s": 0.001}, {"name": "lower inlet", "flow_m3_per_s": 0.0005}],
            "rotor": {"torque_n_m": 0.0005, "shaft_power_w": 0.2}, "microphones": mics});
        std::fs::write(run.join("fan_report.json"), report.to_string()).unwrap();
    }
    let results = s.execute("multiphysics.blower.study.results", &at(json!({}))).unwrap();
    assert_eq!(results["rows"].as_array().unwrap().len(), 2);
    assert_eq!(results["ranked"][0]["variant"], "combined", "{}", results["ranked"]);
    let spectrum = s.execute("multiphysics.blower.study.spectrum", &at(json!({"run": names[1], "microphone": "user"}))).unwrap();
    assert_eq!(spectrum["points"].as_array().unwrap().len(), 2, "{spectrum}");
    assert!(s.execute("multiphysics.blower.study.spectrum", &at(json!({"run": "../../plan", "microphone": "user"}))).is_err());
    let files = s.execute("multiphysics.blower.study.export", &at(json!({"to": out.to_string_lossy()}))).unwrap();
    for file in ["results.csv", "results.json", "spectra.csv", "report.html", "report.pdf"] {
        assert!(files["files"].as_array().unwrap().iter().any(|f| f.as_str().unwrap().ends_with(file)) && std::fs::metadata(out.join(file)).unwrap().len() > 100, "{file}: {files}");
    }
    assert!(std::fs::read(out.join("report.pdf")).unwrap().starts_with(b"%PDF"));
    let _ = std::fs::remove_dir_all(&folder);
}
