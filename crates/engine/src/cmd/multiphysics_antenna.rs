//! Antenna studies of the loaded model: the band, what the bodies are made of, the ports and
//! field probes at points of the design, and what a run found (`solidcraft_multiphysics::antenna`).
//!
//! The case is built like any study of the model (`multiphysics_model::commit`), from the
//! design's bodies as they are now; only the solver and what it is given differ.
use super::model::{commit, linked};
use super::{parse, reply, selected};
use crate::schema::multiphysics::*;
use crate::{Result, Session, params::bad};
use serde_json::Value;
use solidcraft_multiphysics::antenna::{self, AntennaResult, ModelAntenna, ModelFieldProbe, ModelLumped, ModelPort};
use solidcraft_multiphysics::model::ModelLink;
use solidcraft_multiphysics::{RunEvidence, Study};
use std::sync::Arc;

fn antenna_of(link: &mut ModelLink) -> Result<&mut ModelAntenna> {
    link.antenna.as_mut().ok_or_else(|| bad("id", "this study of the model is not an antenna study"))
}

pub(super) fn create(session: &mut Session, params: &Value) -> Result<Value> {
    let input: AntennaCreate = parse(params)?;
    let mut setup = ModelAntenna::default();
    if let Some(v) = input.start_hz {
        setup.start_hz = v;
    }
    if let Some(v) = input.stop_hz {
        setup.stop_hz = v;
    }
    let link = ModelLink {
        analysis: solidcraft_multiphysics::model::Analysis::External,
        bodies: input.bodies,
        selection: input.selection,
        margin_mm: input.margin_mm,
        antenna: Some(setup),
        ..Default::default()
    };
    link.validate().map_err(|e| bad("", e.to_string()))?;
    let mut project = session.doc.multiphysics.as_ref().clone();
    project.next_id = project.next_id.max(session.multiphysics_jobs.next_study);
    let study = project.create(antenna::TEMPLATE, &input.name).map_err(|e| bad("name", e.to_string()))?;
    // Built before anything reaches the document, so a model that cannot be studied leaves
    // no half-made study behind.
    let previous = session.doc.multiphysics.clone();
    session.doc_mut().multiphysics = Arc::new(project.clone());
    match commit(session, &study.id, study.revision, link) {
        Ok(reply) => {
            session.multiphysics_jobs.next_study = project.next_id;
            Ok(reply)
        }
        Err(error) => {
            session.doc_mut().multiphysics = previous;
            Err(error)
        }
    }
}

pub(super) fn set(session: &mut Session, params: &Value) -> Result<Value> {
    let input: AntennaSet = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    if let Some(margin) = input.margin_mm {
        link.margin_mm = margin;
    }
    let a = antenna_of(&mut link)?;
    if let Some(v) = input.start_hz {
        a.start_hz = v;
    }
    if let Some(v) = input.stop_hz {
        a.stop_hz = v;
    }
    if let Some(v) = input.points {
        a.points = v;
    }
    if let Some(v) = input.cells_per_wavelength {
        a.cells_per_wavelength = v;
    }
    if let Some(v) = input.sheet_mm {
        a.sheet_mm = (v != 0.0).then_some(v);
    }
    if let Some(v) = input.settle_db {
        a.settle_db = v;
    }
    if let Some(v) = input.field_hz {
        a.field_hz = v;
    }
    if let Some(v) = input.emission_points {
        a.emission_points = v;
    }
    if let Some(v) = input.distance_m {
        a.distance_m = v;
    }
    if let Some(v) = input.power_w {
        a.power_w = v;
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn material(session: &mut Session, params: &Value) -> Result<Value> {
    let input: AntennaMaterial = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let state = session.world_state()?;
    if input.bodies.is_empty() {
        return Err(bad("bodies", "name one body at least"));
    }
    let a = antenna_of(&mut link)?;
    for body in input.bodies {
        if !state.bodies.iter().any(|b| b.name == body) && !a.materials.contains_key(&body) {
            return Err(bad("bodies", format!("the design has no body called {body}")));
        }
        match &input.material {
            Some(material) => {
                a.materials.insert(body, material.clone());
            }
            None => {
                a.materials.remove(&body);
            }
        }
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn port(session: &mut Session, params: &Value) -> Result<Value> {
    let input: AntennaPortInput = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let a = antenna_of(&mut link)?;
    let found = a.ports.iter().position(|p| p.name == input.name);
    if input.remove {
        let at = found.ok_or_else(|| bad("name", format!("the study has no port called {}", input.name)))?;
        a.ports.remove(at);
        return commit(session, &input.id, input.expected_revision, link);
    }
    match found {
        Some(at) => {
            let p = &mut a.ports[at];
            if let Some(v) = input.from_mm {
                p.from_mm = v;
            }
            if let Some(v) = input.to_mm {
                p.to_mm = v;
            }
            if let Some(v) = input.across_mm {
                p.across_mm = v.iter().any(|w| *w != 0.0).then_some(v);
            }
            if let Some(v) = input.resistance_ohm {
                p.resistance_ohm = v;
            }
            if let Some(v) = input.excited {
                p.excited = v;
            }
        }
        None => a.ports.push(ModelPort {
            name: input.name.trim().to_string(),
            from_mm: input.from_mm.ok_or_else(|| bad("from_mm", "a new port needs its two points"))?,
            to_mm: input.to_mm.ok_or_else(|| bad("to_mm", "a new port needs its two points"))?,
            across_mm: input.across_mm.filter(|v| v.iter().any(|w| *w != 0.0)),
            resistance_ohm: input.resistance_ohm.unwrap_or(50.0),
            excited: input.excited.unwrap_or(true),
        }),
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn lumped(session: &mut Session, params: &Value) -> Result<Value> {
    let input: AntennaLumpedInput = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let a = antenna_of(&mut link)?;
    let found = a.lumped.iter().position(|p| p.name == input.name);
    if input.remove {
        let at = found.ok_or_else(|| bad("name", format!("the study has no lumped part called {}", input.name)))?;
        a.lumped.remove(at);
        return commit(session, &input.id, input.expected_revision, link);
    }
    let at = match found {
        Some(at) => at,
        None => {
            a.lumped.push(ModelLumped {
                name: input.name.trim().to_string(),
                from_mm: input.from_mm.ok_or_else(|| bad("from_mm", "a new part needs its two points"))?,
                to_mm: input.to_mm.ok_or_else(|| bad("to_mm", "a new part needs its two points"))?,
                across_mm: None,
                resistance_ohm: None,
                inductance_h: None,
                capacitance_f: None,
                parallel: false,
            });
            a.lumped.len() - 1
        }
    };
    let p = &mut a.lumped[at];
    if let Some(v) = input.from_mm {
        p.from_mm = v;
    }
    if let Some(v) = input.to_mm {
        p.to_mm = v;
    }
    if let Some(v) = input.across_mm {
        p.across_mm = v.iter().any(|w| *w != 0.0).then_some(v);
    }
    for (slot, value) in [
        (&mut p.resistance_ohm, input.resistance_ohm),
        (&mut p.inductance_h, input.inductance_h),
        (&mut p.capacitance_f, input.capacitance_f),
    ] {
        if let Some(v) = value {
            *slot = (v != 0.0).then_some(v);
        }
    }
    if let Some(v) = input.parallel {
        p.parallel = v;
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn probe(session: &mut Session, params: &Value) -> Result<Value> {
    let input: AntennaProbeInput = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let a = antenna_of(&mut link)?;
    let found = a.probes.iter().position(|p| p.name == input.name);
    match (input.remove, found, input.point_mm) {
        (true, Some(at), _) => {
            a.probes.remove(at);
        }
        (true, None, _) => return Err(bad("name", format!("the study has no probe called {}", input.name))),
        (false, _, None) => return Err(bad("point_mm", "give the probe's point")),
        (false, Some(at), Some(point)) => a.probes[at].point_mm = point,
        (false, None, Some(point)) => a.probes.push(ModelFieldProbe { name: input.name.trim().to_string(), point_mm: point }),
    }
    commit(session, &input.id, input.expected_revision, link)
}

/// The run asked for (or the latest) of an antenna study, with its report.
pub(super) fn run_report(study: &Study, run_id: Option<&str>) -> Result<(RunEvidence, AntennaResult)> {
    if !antenna::is_antenna(&study.case) {
        return Err(bad("id", "this study is not an antenna study"));
    }
    let run = match run_id {
        Some(id) => study.runs.iter().find(|r| r.id == id).ok_or_else(|| bad("run_id", format!("the study has no kept run {id}")))?,
        None => study.runs.last().ok_or_else(|| bad("id", "the study has no run yet; run it first"))?,
    };
    let text =
        run.artifacts.iter().find(|a| a.name == antenna::REPORT).ok_or_else(|| bad("run_id", format!("the run has no {}", antenna::REPORT)))?;
    let result = antenna::read_report(&text.text).map_err(|e| bad("run_id", e.to_string()))?;
    Ok((run.clone(), result))
}

pub(super) fn result(session: &mut Session, params: &Value) -> Result<Value> {
    let input: AntennaResultInput = parse(params)?;
    let study = selected(session, &input.id)?;
    let (run, result) = run_report(&study, input.run_id.as_deref())?;
    let touchstone = run.artifacts.iter().find(|a| a.name.starts_with("antenna.s") && a.name.ends_with('p')).map(|a| a.text.clone());
    reply(AntennaResultReply { id: input.id, run_id: run.id, result, touchstone })
}
