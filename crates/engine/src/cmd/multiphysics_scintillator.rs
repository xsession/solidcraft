//! Studies of X-rays in a CT detector's scintillator (`solidcraft_multiphysics::scintillator`):
//! the beam, the crystal array and its light, room light taken over from an optical study of the
//! detector's box, and what a run found.
use super::{optics, parse, reply, selected, study_reply};
use crate::schema::multiphysics::*;
use crate::{Result, Session, params::bad};
use serde_json::Value;
use solidcraft_multiphysics::Study;
use solidcraft_multiphysics::scintillator::{self, Setup};
use std::sync::Arc;

pub(super) fn create(session: &mut Session, params: &Value) -> Result<Value> {
    let input: ScintillatorCreate = parse(params)?;
    let mut project = session.doc.multiphysics.as_ref().clone();
    project.next_id = project.next_id.max(session.multiphysics_jobs.next_study);
    let study = match input.setup {
        Some(setup) => {
            let case = setup.case().map_err(|e| bad("setup", e.to_string()))?;
            project.create_from_case(&input.name, "", case)
        }
        None => project.create(scintillator::TEMPLATE, &input.name),
    }
    .map_err(|e| bad("name", e.to_string()))?;
    let reply = study_reply(&study)?;
    session.multiphysics_jobs.next_study = project.next_id;
    session.doc_mut().multiphysics = Arc::new(project);
    Ok(reply)
}

fn setup_of(study: &Study) -> Result<Setup> {
    if !scintillator::is_scintillator(&study.case) {
        return Err(bad("id", "this study is not a scintillator study"));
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
    let input: ScintillatorSet = parse(params)?;
    let mut setup = setup_of(&selected(session, &input.id)?)?;
    if let Some(v) = input.beam {
        setup.beam = v;
    }
    if let Some(v) = input.array {
        setup.array = v;
    }
    if let Some(v) = input.light {
        setup.light = v;
    }
    if let Some(v) = input.stray_light {
        setup.stray_light = (v.illuminance_lux != 0.0).then_some(v);
    }
    setup.view_ms = input.view_ms.or(setup.view_ms);
    setup.photons = input.photons.or(setup.photons);
    setup.light_photons = input.light_photons.or(setup.light_photons);
    setup.seed = input.seed.or(setup.seed);
    store(session, &input.id, input.expected_revision, &setup)
}

pub(super) fn room_light(session: &mut Session, params: &Value) -> Result<Value> {
    let input: ScintillatorRoomLight = parse(params)?;
    let mut setup = setup_of(&selected(session, &input.id)?)?;
    let (_, found) = optics::run_report(&selected(session, &input.from)?, input.run_id.as_deref())?;
    let planes = found.room_light.as_ref().map_or(&[][..], |r| &r.detectors);
    let detector = match (input.detector, planes) {
        (Some(name), _) => name,
        (None, [only]) => only.name.clone(),
        (None, []) => return Err(bad("from", "the optical run followed no room light")),
        (None, several) => {
            let names: Vec<&str> = several.iter().map(|d| d.name.as_str()).collect();
            return Err(bad("detector", format!("the run has several detector planes, name one: {}", names.join(", "))));
        }
    };
    let cover = input.cover_transmittance.or_else(|| setup.stray_light.as_ref().and_then(|s| s.cover_transmittance));
    setup.stray_light = Some(scintillator::stray_light_from(&found, &detector, input.peak, cover).map_err(|e| bad("from", e.to_string()))?);
    store(session, &input.id, input.expected_revision, &setup)
}

pub(super) fn result(session: &mut Session, params: &Value) -> Result<Value> {
    let input: ScintillatorResultInput = parse(params)?;
    let study = selected(session, &input.id)?;
    if !scintillator::is_scintillator(&study.case) {
        return Err(bad("id", "this study is not a scintillator study"));
    }
    let run = optics::kept_run(&study, input.run_id.as_deref())?;
    let report = run
        .artifacts
        .iter()
        .find(|a| a.name == "scintillator_report.json")
        .ok_or_else(|| bad("run_id", "the run has no scintillator_report.json"))?;
    let result = scintillator::read_report(&report.text).map_err(|e| bad("run_id", e.to_string()))?;
    let run_id = run.id.clone();
    reply(ScintillatorResultReply { id: input.id, run_id, result })
}
