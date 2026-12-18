//! Studies of the heat in an X-ray tube's anode (`solidcraft_multiphysics::anode_heat`): the
//! anode's disc, its housing, the exposures it takes, and how hot it gets.
use super::{optics, parse, reply, selected, study_reply};
use crate::schema::multiphysics::*;
use crate::{Result, Session, params::bad};
use serde_json::Value;
use solidcraft_multiphysics::Study;
use solidcraft_multiphysics::anode_heat::{self, Setup};
use std::sync::Arc;

pub(super) fn create(session: &mut Session, params: &Value) -> Result<Value> {
    let input: AnodeHeatCreate = parse(params)?;
    let mut project = session.doc.multiphysics.as_ref().clone();
    project.next_id = project.next_id.max(session.multiphysics_jobs.next_study);
    let study = match input.setup {
        Some(setup) => {
            let case = setup.case().map_err(|e| bad("setup", e.to_string()))?;
            project.create_from_case(&input.name, "", case)
        }
        None => project.create(anode_heat::TEMPLATE, &input.name),
    }
    .map_err(|e| bad("name", e.to_string()))?;
    let reply = study_reply(&study)?;
    session.multiphysics_jobs.next_study = project.next_id;
    session.doc_mut().multiphysics = Arc::new(project);
    Ok(reply)
}

fn setup_of(study: &Study) -> Result<Setup> {
    if !anode_heat::is_anode_heat(&study.case) {
        return Err(bad("id", "this study is not of an anode's heat"));
    }
    Setup::of(&study.case).map_err(|e| bad("id", e.to_string()))
}

fn store(session: &mut Session, id: &str, revision: u64, setup: &Setup) -> Result<Value> {
    let case = setup.case().map_err(|e| bad("", e.to_string()))?;
    let mut project = session.doc.multiphysics.as_ref().clone();
    let (name, question) = project.study(id).map(|s| (s.name.clone(), s.question.clone())).ok_or_else(|| bad("id", "no such study"))?;
    let study = project.update(id, revision, &name, &question, case).map_err(|e| bad("", e.to_string()))?;
    if project != *session.doc.multiphysics {
        session.doc_mut().multiphysics = Arc::new(project);
    }
    study_reply(&study)
}

pub(super) fn set(session: &mut Session, params: &Value) -> Result<Value> {
    let input: AnodeHeatSet = parse(params)?;
    let mut setup = setup_of(&selected(session, &input.id)?)?;
    if let Some(v) = input.setup {
        setup = v;
    }
    if let Some(v) = input.anode {
        setup.anode = v;
    }
    if let Some(v) = input.focal_spot_m {
        setup.focal_spot_m = v;
    }
    match (input.housing, input.remove_housing) {
        (Some(_), true) => return Err(bad("remove_housing", "give the housing or remove_housing: true, not both")),
        (Some(v), false) => setup.housing = Some(v),
        (None, true) => setup.housing = None,
        (None, false) => {}
    }
    if let Some(v) = input.ambient_c {
        setup.ambient_c = Some(v);
    }
    if let Some(v) = input.limits {
        setup.limits = v;
    }
    if let Some(v) = input.repeats {
        setup.repeats = Some(v);
    }
    if let Some(v) = input.cooldown_s {
        setup.cooldown_s = v;
    }
    if let Some(v) = input.backscatter_part {
        setup.backscatter_part = v;
    }
    if let Some(v) = input.rating_s {
        setup.rating_s = Some(v);
    }
    store(session, &input.id, input.expected_revision, &setup)
}

pub(super) fn exposure(session: &mut Session, params: &Value) -> Result<Value> {
    let input: AnodeHeatExposure = parse(params)?;
    let mut setup = setup_of(&selected(session, &input.id)?)?;
    let found = setup.exposures.iter().position(|e| e.name == input.name);
    match (input.remove, input.exposure, found) {
        (true, None, Some(at)) => drop(setup.exposures.remove(at)),
        (true, Some(_), _) => return Err(bad("remove", "give new settings or remove: true, not both")),
        (true, None, None) => return Err(bad("name", format!("the study has no exposure called {}", input.name))),
        (false, None, _) => return Err(bad("name", "give its settings, or remove: true")),
        (false, Some(new), Some(at)) => setup.exposures[at] = new,
        (false, Some(new), None) => setup.exposures.push(new),
    }
    store(session, &input.id, input.expected_revision, &setup)
}

pub(super) fn result(session: &mut Session, params: &Value) -> Result<Value> {
    let input: AnodeHeatResultInput = parse(params)?;
    let study = selected(session, &input.id)?;
    if !anode_heat::is_anode_heat(&study.case) {
        return Err(bad("id", "this study is not of an anode's heat"));
    }
    let run = optics::kept_run(&study, input.run_id.as_deref())?;
    let report = run.artifacts.iter().find(|a| a.name == "anode_report.json").ok_or_else(|| bad("run_id", "the run has no anode_report.json"))?;
    let result = anode_heat::read_report(&report.text).map_err(|e| bad("run_id", e.to_string()))?;
    let run_id = run.id.clone();
    reply(AnodeHeatResultReply { id: input.id, run_id, result })
}
