//! Studies of corroding contacts (`solidcraft_multiphysics::contact_corrosion`): connectors, slip
//! rings and coated surfaces, the air they stand in, and how their contact's resistance rises.
use super::{optics, parse, reply, selected, study_reply};
use crate::schema::multiphysics::*;
use crate::{Result, Session, params::bad};
use serde_json::Value;
use solidcraft_multiphysics::Study;
use solidcraft_multiphysics::contact_corrosion::{self, Setup};
use std::sync::Arc;

pub(super) fn create(session: &mut Session, params: &Value) -> Result<Value> {
    let input: CorrosionCreate = parse(params)?;
    let mut project = session.doc.multiphysics.as_ref().clone();
    project.next_id = project.next_id.max(session.multiphysics_jobs.next_study);
    let study = match input.setup {
        Some(setup) => {
            let case = setup.case().map_err(|e| bad("setup", e.to_string()))?;
            project.create_from_case(&input.name, "", case)
        }
        None => project.create(contact_corrosion::TEMPLATE, &input.name),
    }
    .map_err(|e| bad("name", e.to_string()))?;
    let reply = study_reply(&study)?;
    session.multiphysics_jobs.next_study = project.next_id;
    session.doc_mut().multiphysics = Arc::new(project);
    Ok(reply)
}

fn setup_of(study: &Study) -> Result<Setup> {
    if !contact_corrosion::is_corrosion(&study.case) {
        return Err(bad("id", "this study is not of corroding contacts"));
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
    let input: CorrosionSet = parse(params)?;
    let mut setup = setup_of(&selected(session, &input.id)?)?;
    if let Some(v) = input.setup {
        setup = v;
    }
    if let Some(v) = input.years {
        setup.years = v;
    }
    match (input.contact, input.remove_contact) {
        (Some(_), true) => return Err(bad("remove_contact", "give the contact or remove_contact: true, not both")),
        (Some(v), false) => setup.contact = Some(v),
        (None, true) => setup.contact = None,
        (None, false) => {}
    }
    if let Some(v) = input.other_vapours {
        setup.other_vapours = v;
    }
    store(session, &input.id, input.expected_revision, &setup)
}

/// Replaces, adds or removes the item called `name` of a list.
fn edit<T>(list: &mut Vec<T>, name: &str, name_of: impl Fn(&T) -> &str, item: Option<T>, remove: bool) -> Result<()> {
    let found = list.iter().position(|v| name_of(v) == name);
    match (remove, item, found) {
        (true, None, Some(at)) => drop(list.remove(at)),
        (true, Some(_), _) => return Err(bad("remove", "give new settings or remove: true, not both")),
        (true, None, None) => return Err(bad("name", format!("the study has nothing called {name}"))),
        (false, None, _) => return Err(bad("name", "give its settings, or remove: true")),
        (false, Some(new), Some(at)) => list[at] = new,
        (false, Some(new), None) => list.push(new),
    }
    Ok(())
}

pub(super) fn period(session: &mut Session, params: &Value) -> Result<Value> {
    let input: CorrosionPeriod = parse(params)?;
    let mut setup = setup_of(&selected(session, &input.id)?)?;
    edit(&mut setup.periods, &input.name, |p| p.name.as_str(), input.period, input.remove)?;
    store(session, &input.id, input.expected_revision, &setup)
}

pub(super) fn surface(session: &mut Session, params: &Value) -> Result<Value> {
    let input: CorrosionSurface = parse(params)?;
    let mut setup = setup_of(&selected(session, &input.id)?)?;
    let renamed = input.surface.as_ref().map(|s| s.name.clone());
    edit(&mut setup.surfaces, &input.name, |s| s.name.as_str(), input.surface, input.remove)?;
    // The contact follows a renamed surface, and goes with a removed one.
    if let Some(contact) = setup.contact.as_mut().filter(|c| c.surfaces.contains(&input.name)) {
        match renamed {
            Some(new) => contact.surfaces.iter_mut().filter(|s| **s == input.name).for_each(|s| s.clone_from(&new)),
            None => setup.contact = None,
        }
    }
    store(session, &input.id, input.expected_revision, &setup)
}

pub(super) fn result(session: &mut Session, params: &Value) -> Result<Value> {
    let input: CorrosionResultInput = parse(params)?;
    let study = selected(session, &input.id)?;
    if !contact_corrosion::is_corrosion(&study.case) {
        return Err(bad("id", "this study is not of corroding contacts"));
    }
    let run = optics::kept_run(&study, input.run_id.as_deref())?;
    let report =
        run.artifacts.iter().find(|a| a.name == "corrosion_report.json").ok_or_else(|| bad("run_id", "the run has no corrosion_report.json"))?;
    let result = contact_corrosion::read_report(&report.text).map_err(|e| bad("run_id", e.to_string()))?;
    let run_id = run.id.clone();
    reply(CorrosionResultReply { id: input.id, run_id, result })
}
