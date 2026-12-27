//! Blowers (`solidcraft_multiphysics::blower`): the parametric fan as bodies of the model, and its
//! studies, each a folder of cases that `cfd-solve batch` works through.
use super::{parse, reply};
use crate::schema::multiphysics::*;
use crate::{EngineError, Result, Session, params::bad};
use serde_json::Value;
use solidcraft_io::blower_study as folder;
use solidcraft_multiphysics::blower::{self, BlowerDesign, Variant};
use solidcraft_multiphysics::blower_study::{self as study, Plan};
use std::path::{Path, PathBuf};

const NOISE_EXPONENT: f64 = 5.0;
/// Glass-filled plastic, g/cm³.
const DENSITY: f64 = 1.3;

fn bodies(session: &mut Session) -> Result<Vec<String>> {
    Ok(session.world_state()?.bodies.iter().map(|b| b.name.clone()).collect())
}

fn checked(variant: Variant) -> BlowerChecked {
    let d = &variant.design;
    if let Err(fault) = d.check() {
        return BlowerChecked { fault: fault.to_string(), variant, size_mm: [0.0; 3], imbalance_g_mm: 0.0, impeller_g: 0.0, blade_stress_mpa: 0.0, inlet_mm2: 0.0, outlet_mm2: 0.0 };
    }
    let (low, high) = blower::bounds(&d.housing());
    let (inlet_mm2, outlet_mm2) = d.open_areas();
    let (imbalance_g_mm, impeller_g, _) = d.balance(DENSITY);
    BlowerChecked {
        size_mm: [0, 1, 2].map(|a| high[a] - low[a]),
        imbalance_g_mm,
        impeller_g,
        blade_stress_mpa: d.blade_stress(4000.0, DENSITY, 125.0),
        inlet_mm2,
        outlet_mm2,
        fault: String::new(),
        variant,
    }
}

pub(super) fn designs(_session: &mut Session, params: &Value) -> Result<Value> {
    let input: BlowerDesigns = parse(params)?;
    reply(BlowerDesignsReply { designs: blower::variants(&input.design).into_iter().map(checked).collect() })
}

pub(super) fn build(session: &mut Session, params: &Value) -> Result<Value> {
    let input: BlowerBuild = parse(params)?;
    let script = blower::design_script(&input.design, &input.blockage).map_err(|e| bad("design", e.to_string()))?;
    let before = bodies(session)?;
    // On a copy, so that a step that fails leaves the design as it was.
    let mut copy = session.scratch();
    for step in &script {
        let name = step["command"].as_str().unwrap_or_default();
        copy.execute(name, &step["params"]).map_err(|e| EngineError::Other(format!("{name}: {e}")))?;
    }
    session.accept_computed(copy)?;
    let bodies = bodies(session)?.into_iter().filter(|b| !before.contains(b)).collect();
    reply(BlowerBuilt { commands: script.len(), bodies })
}

fn place(directory: &str) -> Result<PathBuf> {
    if directory.trim().is_empty() {
        return Err(bad("directory", "give the study's folder"));
    }
    Ok(PathBuf::from(directory))
}

fn state(directory: &Path) -> Result<Value> {
    let plan = folder::read(directory)?;
    let runs = folder::status(directory, &plan);
    let left = plan.runs.iter().zip(&runs).filter(|(_, s)| matches!(s.state, folder::RunState::Waiting | folder::RunState::Running));
    let work_left = left.filter_map(|(r, s)| plan.work(r).ok().map(|w| w * (1.0 - s.progress))).sum();
    reply(BlowerStudyReply { directory: directory.to_string_lossy().into_owned(), running: folder::running(directory), plan, runs, work_left })
}

pub(super) fn create(_session: &mut Session, params: &Value) -> Result<Value> {
    let input: BlowerStudyCreate = parse(params)?;
    let fans = if input.variants.is_empty() { blower::variants(&BlowerDesign::default()) } else { input.variants };
    let plan = Plan::new(&input.name, fans).map_err(|e| bad("variants", e.to_string()))?;
    let directory = place(&input.directory)?;
    folder::create(&directory, &plan)?;
    state(&directory)
}

pub(super) fn status(_session: &mut Session, params: &Value) -> Result<Value> {
    let input: BlowerStudyFolder = parse(params)?;
    state(&place(&input.directory)?)
}

pub(super) fn fan(_session: &mut Session, params: &Value) -> Result<Value> {
    let input: BlowerStudyFan = parse(params)?;
    let directory = place(&input.directory)?;
    folder::set_variant(&directory, input.variant)?;
    state(&directory)
}

pub(super) fn add(_session: &mut Session, params: &Value) -> Result<Value> {
    let input: BlowerStudyAdd = parse(params)?;
    let directory = place(&input.directory)?;
    let added = folder::add(&directory, &input.matrix, &input.settings)?;
    let plan = folder::read(&directory)?;
    let work = plan.runs.iter().filter(|r| added.contains(&r.name)).filter_map(|r| plan.work(r).ok()).sum();
    reply(BlowerStudyAdded { added, work })
}

pub(super) fn start(session: &mut Session, params: &Value) -> Result<Value> {
    let input: BlowerStudyFolder = parse(params)?;
    let directory = place(&input.directory)?;
    let plan = folder::read(&directory)?;
    if folder::running(&directory) {
        return Err(bad("directory", "a batch works on this study already"));
    }
    if folder::status(&directory, &plan).iter().all(|s| matches!(s.state, folder::RunState::Done | folder::RunState::Failed)) {
        return Err(bad("directory", "the study has no run left to do"));
    }
    let host = session.multiphysics_host().ok_or_else(|| EngineError::Other("no solver is set up (cfd-solve on PATH, or SOLIDCRAFT_CFD_SOLVE)".into()))?;
    host.start_batch(&directory).map_err(EngineError::Other)?;
    state(&directory)
}

pub(super) fn stop(_session: &mut Session, params: &Value) -> Result<Value> {
    let input: BlowerStudyFolder = parse(params)?;
    let directory = place(&input.directory)?;
    folder::stop(&directory)?;
    state(&directory)
}

fn exponent(given: Option<f64>) -> Result<f64> {
    let e = given.unwrap_or(NOISE_EXPONENT);
    if !(1.0..=10.0).contains(&e) {
        return Err(bad("noise_exponent", "1 to 10"));
    }
    Ok(e)
}

pub(super) fn results(_session: &mut Session, params: &Value) -> Result<Value> {
    let input: BlowerStudyResults = parse(params)?;
    let e = exponent(input.noise_exponent)?;
    let directory = place(&input.directory)?;
    let plan = folder::read(&directory)?;
    let (runs, rows): (Vec<_>, Vec<_>) = folder::rows(&directory, &plan)?.into_iter().unzip();
    reply(BlowerStudyResultsReply { runs, ranked: study::rank(&plan.base, &rows, e), pareto: study::pareto(&rows), rows })
}

pub(super) fn export(_session: &mut Session, params: &Value) -> Result<Value> {
    let input: BlowerStudyExport = parse(params)?;
    let e = exponent(input.noise_exponent)?;
    let (from, to) = (place(&input.directory)?, place(&input.to)?);
    let files = solidcraft_io::blower_report::export(&from, &to, e)?;
    reply(Exported { files })
}

pub(super) fn spectrum(_session: &mut Session, params: &Value) -> Result<Value> {
    let input: BlowerStudySpectrum = parse(params)?;
    let report = folder::report(&place(&input.directory)?, &input.run)?;
    if !study::microphones().iter().any(|(name, _)| *name == input.microphone) {
        return Err(bad("microphone", "there is no such microphone"));
    }
    reply(BlowerSpectrumReply {
        points: solidcraft_multiphysics::blower_report::spectrum(&report, &input.microphone),
        bands: solidcraft_multiphysics::blower_report::bands(&report, &input.microphone),
    })
}

pub(super) fn field(_session: &mut Session, params: &Value) -> Result<Value> {
    let input: BlowerStudyField = parse(params)?;
    reply(folder::field(&place(&input.directory)?, &input.run, &input.field, input.height)?)
}
