//! Studies of electromagnets that steer an X-ray tube's electron beam
//! (`solidcraft_multiphysics::tube_steering`): the tube, the coils and their currents, and where
//! the focal spot and the X-ray beam went.
use super::{optics, parse, reply, selected, study_reply};
use crate::schema::multiphysics::*;
use crate::{Result, Session, params::bad};
use serde_json::Value;
use solidcraft_multiphysics::Study;
use solidcraft_multiphysics::tube_steering::{self, Setup};
use std::sync::Arc;

pub(super) fn create(session: &mut Session, params: &Value) -> Result<Value> {
    let input: TubeSteeringCreate = parse(params)?;
    let mut project = session.doc.multiphysics.as_ref().clone();
    project.next_id = project.next_id.max(session.multiphysics_jobs.next_study);
    let study = match input.setup {
        Some(setup) => {
            let case = setup.case().map_err(|e| bad("setup", e.to_string()))?;
            project.create_from_case(&input.name, "", case)
        }
        None => project.create(tube_steering::TEMPLATE, &input.name),
    }
    .map_err(|e| bad("name", e.to_string()))?;
    let reply = study_reply(&study)?;
    session.multiphysics_jobs.next_study = project.next_id;
    session.doc_mut().multiphysics = Arc::new(project);
    Ok(reply)
}

fn setup_of(study: &Study) -> Result<Setup> {
    if !tube_steering::is_tube_steering(&study.case) {
        return Err(bad("id", "this study is not of a steered X-ray tube"));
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
    let input: TubeSteeringSet = parse(params)?;
    let mut setup = setup_of(&selected(session, &input.id)?)?;
    if let Some(v) = input.setup {
        setup = v;
    }
    if let Some(v) = input.tube {
        setup.tube = v;
    }
    if let Some(v) = input.aperture {
        setup.aperture = Some(v);
    }
    if let Some(v) = input.detector {
        setup.detector = Some(v);
    }
    if let Some(v) = input.background_field_t {
        setup.background_field_t = (v != [0.0; 3]).then_some(v);
    }
    if let Some(v) = input.switch_ms {
        setup.switch_ms = (v != 0.0).then_some(v);
    }
    setup.electrons = input.electrons.or(setup.electrons);
    store(session, &input.id, input.expected_revision, &setup)
}

pub(super) fn coil(session: &mut Session, params: &Value) -> Result<Value> {
    let input: TubeSteeringCoil = parse(params)?;
    let mut setup = setup_of(&selected(session, &input.id)?)?;
    let found = setup.coils.iter().position(|c| c.name == input.name);
    match (input.remove, input.coil, found) {
        (true, None, Some(at)) => {
            setup.coils.remove(at);
            // A sweep of a coil that is gone has nothing left to sweep.
            if setup.sweep.as_ref().is_some_and(|s| s.coil.as_deref() == Some(input.name.as_str())) {
                setup.sweep = None;
            }
        }
        (true, Some(_), _) => return Err(bad("remove", "give the coil or remove: true, not both")),
        (true, None, None) => return Err(bad("name", format!("the study has no coil called {}", input.name))),
        (false, None, _) => return Err(bad("coil", "give the coil, or remove: true")),
        (false, Some(new), Some(at)) => {
            if let Some(coil) = setup.sweep.as_mut().and_then(|s| s.coil.as_mut()).filter(|c| **c == input.name) {
                *coil = new.name.clone();
            }
            setup.coils[at] = new;
        }
        (false, Some(new), None) => setup.coils.push(new),
    }
    store(session, &input.id, input.expected_revision, &setup)
}

pub(super) fn current(session: &mut Session, params: &Value) -> Result<Value> {
    let input: TubeSteeringCurrent = parse(params)?;
    let mut setup = setup_of(&selected(session, &input.id)?)?;
    if let Some(amperes) = input.current_a {
        let name = match (&input.coil, setup.coils.as_slice()) {
            (Some(name), _) => name.clone(),
            (None, [only]) => only.name.clone(),
            (None, _) => return Err(bad("coil", "name the coil whose current is set")),
        };
        let coil = setup.coils.iter_mut().find(|c| c.name == name).ok_or_else(|| bad("coil", format!("no coil is called {name}")))?;
        coil.current_a = amperes;
        setup.sweep = None;
    }
    if let Some(sweep) = input.sweep {
        if input.current_a.is_some() || input.coil.is_some() {
            return Err(bad("sweep", "give one current or a sweep, not both"));
        }
        setup.sweep = Some(sweep);
    } else if input.current_a.is_none() {
        return Err(bad("current_a", "give a current or a sweep"));
    }
    store(session, &input.id, input.expected_revision, &setup)
}

pub(super) fn result(session: &mut Session, params: &Value) -> Result<Value> {
    let input: TubeSteeringResultInput = parse(params)?;
    let study = selected(session, &input.id)?;
    if !tube_steering::is_tube_steering(&study.case) {
        return Err(bad("id", "this study is not of a steered X-ray tube"));
    }
    let run = optics::kept_run(&study, input.run_id.as_deref())?;
    let report =
        run.artifacts.iter().find(|a| a.name == "steering_report.json").ok_or_else(|| bad("run_id", "the run has no steering_report.json"))?;
    let result = tube_steering::read_report(&report.text).map_err(|e| bad("run_id", e.to_string()))?;
    let run_id = run.id.clone();
    reply(TubeSteeringResultReply { id: input.id, run_id, result })
}
