//! Vibration studies of the loaded model: the bodies' materials, what holds them, the forces
//! that shake them and the points whose motion is measured, and the resonances a run found
//! (`solidcraft_multiphysics::vibration`), for casing walls, brackets and boards.
//!
//! The case is built like any study of the model (`multiphysics_model::commit`), from the
//! design's bodies as they are now; only the solver and what it is given differ.
use super::model::{case_origin_mm, commit, linked};
use super::{parse, reply, selected};
use crate::schema::multiphysics::*;
use crate::{Result, Session, params::bad};
use serde_json::Value;
use solidcraft_multiphysics::model::ModelLink;
use solidcraft_multiphysics::vibration::{self, ModelForce, ModelProbe, ModelSupport, ModelVibration};
use std::sync::Arc;

fn vibration_of(link: &mut ModelLink) -> Result<&mut ModelVibration> {
    link.vibration.as_mut().ok_or_else(|| bad("id", "this study of the model is not a vibration study"))
}

pub(super) fn create(session: &mut Session, params: &Value) -> Result<Value> {
    let input: VibrationCreate = parse(params)?;
    let link = ModelLink { bodies: input.bodies, selection: input.selection, vibration: Some(ModelVibration::default()), ..Default::default() };
    link.validate().map_err(|e| bad("", e.to_string()))?;
    let mut project = session.doc.multiphysics.as_ref().clone();
    project.next_id = project.next_id.max(session.multiphysics_jobs.next_study);
    let study = project.create(vibration::TEMPLATE, &input.name).map_err(|e| bad("name", e.to_string()))?;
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
    let input: VibrationSet = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let v = vibration_of(&mut link)?;
    if let Some(h) = input.cell_mm {
        v.cell_mm = (h != 0.0).then_some(h);
    }
    if let Some(n) = input.modes {
        v.modes = n;
    }
    if let Some(d) = input.damping_ratio {
        v.damping_ratio = d;
    }
    if let Some(f) = input.response_stop_hz {
        v.response_stop_hz = (f != 0.0).then_some(f);
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn material(session: &mut Session, params: &Value) -> Result<Value> {
    let input: VibrationMaterialInput = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let v = vibration_of(&mut link)?;
    let body = input.body.as_deref().map(str::trim).filter(|b| !b.is_empty());
    match (body, input.remove, input.material) {
        (Some(body), true, _) => {
            v.materials.remove(body).ok_or_else(|| bad("body", format!("{body} has no material of its own")))?;
        }
        (None, true, _) => return Err(bad("body", "name the body whose material to remove")),
        (Some(body), false, Some(material)) => {
            v.materials.insert(body.to_string(), material);
        }
        (None, false, Some(material)) => v.default_material = material,
        (_, false, None) => return Err(bad("material", "give the material, or a body and remove: true")),
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn support(session: &mut Session, params: &Value) -> Result<Value> {
    let input: VibrationSupportInput = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let v = vibration_of(&mut link)?;
    let name = input.name.trim();
    let found = v.supports.iter().position(|s| s.name == name);
    match (input.remove, input.hold, found) {
        (true, _, Some(at)) => {
            v.supports.remove(at);
        }
        (true, _, None) => return Err(bad("name", format!("the study has no support called {name}"))),
        (false, Some(hold), Some(at)) => v.supports[at].hold = hold,
        (false, Some(hold), None) => v.supports.push(ModelSupport { name: name.to_string(), hold }),
        (false, None, _) => return Err(bad("hold", "give what the support holds, or remove: true")),
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn force(session: &mut Session, params: &Value) -> Result<Value> {
    let input: VibrationForceInput = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let v = vibration_of(&mut link)?;
    let name = input.name.trim();
    let found = v.forces.iter().position(|f| f.name == name);
    match (input.remove, found) {
        (true, Some(at)) => {
            v.forces.remove(at);
        }
        (true, None) => return Err(bad("name", format!("the study has no force called {name}"))),
        (false, Some(at)) => {
            let f = &mut v.forces[at];
            if let Some(p) = input.point_mm {
                f.point_mm = p;
            }
            if let Some(d) = input.direction {
                f.direction = d;
            }
            if let Some(a) = input.amplitude_n {
                f.amplitude_n = a;
            }
        }
        (false, None) => {
            let point_mm = input.point_mm.ok_or_else(|| bad("point_mm", "a new force needs its point"))?;
            let direction = input.direction.ok_or_else(|| bad("direction", "a new force needs the way it pushes"))?;
            v.forces.push(ModelForce { name: name.to_string(), point_mm, direction, amplitude_n: input.amplitude_n.unwrap_or(1.0) });
        }
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn probe(session: &mut Session, params: &Value) -> Result<Value> {
    let input: VibrationProbeInput = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let v = vibration_of(&mut link)?;
    let name = input.name.trim();
    let found = v.probes.iter().position(|p| p.name == name);
    // A zero direction measures the whole motion.
    let direction = input.direction.map(|d| d.iter().any(|c| *c != 0.0).then_some(d));
    match (input.remove, found) {
        (true, Some(at)) => {
            v.probes.remove(at);
        }
        (true, None) => return Err(bad("name", format!("the study has no measuring point called {name}"))),
        (false, Some(at)) => {
            let p = &mut v.probes[at];
            if let Some(point) = input.point_mm {
                p.point_mm = point;
            }
            if let Some(d) = direction {
                p.direction = d;
            }
        }
        (false, None) => {
            let point_mm = input.point_mm.ok_or_else(|| bad("point_mm", "a new measuring point needs its point"))?;
            v.probes.push(ModelProbe { name: name.to_string(), point_mm, direction: direction.flatten() });
        }
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn result(session: &mut Session, params: &Value) -> Result<Value> {
    let input: VibrationResultInput = parse(params)?;
    let study = selected(session, &input.id)?;
    if !vibration::is_vibration(&study.case) {
        return Err(bad("id", "this study is not a vibration study"));
    }
    let run = match input.run_id.as_deref() {
        Some(id) => study.runs.iter().find(|r| r.id == id).ok_or_else(|| bad("run_id", format!("the study has no kept run {id}")))?,
        None => study.runs.last().ok_or_else(|| bad("id", "the study has no run yet; run it first"))?,
    };
    let artifact = |name: &str| run.artifacts.iter().find(|a| a.name == name).map(|a| a.text.as_str());
    let report = artifact("modal_report.json").ok_or_else(|| bad("run_id", "the run has no modal_report.json"))?;
    // A case made from the template alone, without the model, is in its own metres.
    let origin_mm = if study.model.is_some() { case_origin_mm(session, &study)? } else { [0.0; 3] };
    let result = vibration::read_report(report, origin_mm).map_err(|e| bad("run_id", e.to_string()))?;
    let response = match (input.response, artifact("frf.json")) {
        (true, Some(text)) => vibration::read_response(text).map_err(|e| bad("run_id", e.to_string()))?,
        _ => Vec::new(),
    };
    reply(VibrationResultReply { id: input.id, run_id: run.id.clone(), result, response })
}
