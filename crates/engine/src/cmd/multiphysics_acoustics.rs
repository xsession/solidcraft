//! Acoustic studies of the loaded model: sound sources and microphones at points of the design,
//! the air and its walls, and what a run heard (`solidcraft_multiphysics::acoustics`).
//!
//! The case is built like any study of the model (`multiphysics_model::commit`), from the
//! design's bodies as they are now; only the solver and what it is given differ.
use super::model::{commit, linked};
use super::{parse, reply, selected};
use crate::schema::multiphysics::*;
use crate::{Result, Session, params::bad};
use serde_json::Value;
use solidcraft_multiphysics::acoustics::{self, ModelAcoustics, ModelMicrophone, ModelSoundSource, SoundSignal};
use solidcraft_multiphysics::model::ModelLink;
use std::sync::Arc;

/// A new source's level and signal when none is given.
const DEFAULT_LEVEL_DB: f64 = 90.0;
const DEFAULT_TONE_HZ: f64 = 1000.0;

fn acoustics_of(link: &mut ModelLink) -> Result<&mut ModelAcoustics> {
    link.acoustics.as_mut().ok_or_else(|| bad("id", "this study of the model is not an acoustic study"))
}

pub(super) fn create(session: &mut Session, params: &Value) -> Result<Value> {
    let input: AcousticCreate = parse(params)?;
    let link = ModelLink {
        analysis: input.analysis,
        bodies: input.bodies,
        selection: input.selection,
        margin_mm: input.margin_mm,
        cell_mm: input.cell_mm,
        acoustics: Some(ModelAcoustics::default()),
        ..Default::default()
    };
    link.validate().map_err(|e| bad("", e.to_string()))?;
    let mut project = session.doc.multiphysics.as_ref().clone();
    project.next_id = project.next_id.max(session.multiphysics_jobs.next_study);
    let study = project.create(acoustics::TEMPLATE, &input.name).map_err(|e| bad("name", e.to_string()))?;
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
    let input: AcousticSet = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    if let Some(margin) = input.margin_mm {
        link.margin_mm = margin;
    }
    if let Some(cell) = input.cell_mm {
        link.cell_mm = (cell != 0.0).then_some(cell);
    }
    let a = acoustics_of(&mut link)?;
    if let Some(v) = input.sound_speed_m_per_s {
        a.sound_speed_m_per_s = v;
    }
    if let Some(v) = input.density_kg_per_m3 {
        a.density_kg_per_m3 = v;
    }
    if let Some(v) = input.duration_s {
        a.duration_s = v;
    }
    if let Some(v) = input.analysis_start_s {
        a.analysis_start_s = v;
    }
    if let Some(v) = input.wall_absorption {
        a.wall_absorption = v;
    }
    if let Some(v) = input.body_absorption {
        a.body_absorption = v;
    }
    if let Some(v) = input.rigid_sides {
        a.rigid_sides = v;
    }
    if let Some(v) = input.map_frequencies_hz {
        a.map_frequencies_hz = v;
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn source(session: &mut Session, params: &Value) -> Result<Value> {
    let input: AcousticSourceInput = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let a = acoustics_of(&mut link)?;
    let found = a.sources.iter().position(|s| s.name == input.name);
    if input.remove {
        let at = found.ok_or_else(|| bad("name", format!("the study has no sound source called {}", input.name)))?;
        a.sources.remove(at);
        return commit(session, &input.id, input.expected_revision, link);
    }
    match found {
        Some(at) => {
            let s = &mut a.sources[at];
            if let Some(p) = input.point_mm {
                s.point_mm = p;
            }
            if let Some(v) = input.level_db {
                s.level_db = v;
            }
            if let Some(v) = input.signal {
                s.signal = v;
            }
            if let Some(v) = input.delay_s {
                s.delay_s = v;
            }
        }
        None => {
            let point = input.point_mm.ok_or_else(|| bad("point_mm", "a new sound source needs its point"))?;
            a.sources.push(ModelSoundSource {
                name: input.name.trim().to_string(),
                point_mm: point,
                level_db: input.level_db.unwrap_or(DEFAULT_LEVEL_DB),
                signal: input.signal.unwrap_or(SoundSignal::Tone { frequency_hz: DEFAULT_TONE_HZ }),
                delay_s: input.delay_s.unwrap_or(0.0),
            });
        }
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn microphone(session: &mut Session, params: &Value) -> Result<Value> {
    let input: AcousticMicrophoneInput = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let a = acoustics_of(&mut link)?;
    let found = a.microphones.iter().position(|m| m.name == input.name);
    match (input.remove, found, input.point_mm) {
        (true, Some(at), _) => {
            a.microphones.remove(at);
        }
        (true, None, _) => return Err(bad("name", format!("the study has no microphone called {}", input.name))),
        (false, _, None) => return Err(bad("point_mm", "give the microphone's point")),
        (false, Some(at), Some(point)) => a.microphones[at].point_mm = point,
        (false, None, Some(point)) => a.microphones.push(ModelMicrophone { name: input.name.trim().to_string(), point_mm: point }),
    }
    commit(session, &input.id, input.expected_revision, link)
}

/// The run asked for (or the latest) of an acoustic study.
fn run_of<'a>(study: &'a solidcraft_multiphysics::Study, run_id: Option<&str>) -> Result<&'a solidcraft_multiphysics::RunEvidence> {
    if !acoustics::is_acoustic(&study.case) {
        return Err(bad("id", "this study is not an acoustic study"));
    }
    match run_id {
        Some(id) => study.runs.iter().find(|r| r.id == id).ok_or_else(|| bad("run_id", format!("the study has no kept run {id}"))),
        None => study.runs.last().ok_or_else(|| bad("id", "the study has no run yet; run it first")),
    }
}

fn artifact<'a>(run: &'a solidcraft_multiphysics::RunEvidence, name: &str) -> Result<&'a str> {
    run.artifacts.iter().find(|a| a.name == name).map(|a| a.text.as_str()).ok_or_else(|| bad("run_id", format!("the run has no {name}")))
}

pub(super) fn result(session: &mut Session, params: &Value) -> Result<Value> {
    let input: AcousticResultInput = parse(params)?;
    let study = selected(session, &input.id)?;
    let run = run_of(&study, input.run_id.as_deref())?;
    let origin_mm = super::model::case_origin_mm(session, &study)?;
    let result = acoustics::read_report(artifact(run, "acoustics_report.json")?, origin_mm).map_err(|e| bad("run_id", e.to_string()))?;
    reply(AcousticResultReply { id: input.id, run_id: run.id.clone(), origin_mm, result })
}

pub(super) fn wav(session: &mut Session, params: &Value) -> Result<Value> {
    let input: AcousticWavInput = parse(params)?;
    let study = selected(session, &input.id)?;
    let run = run_of(&study, input.run_id.as_deref())?;
    let (samples, rate) =
        acoustics::microphone_trace(artifact(run, "microphones.csv")?, &input.microphone).map_err(|e| bad("microphone", e.to_string()))?;
    let (bytes, scale) = acoustics::wav(&samples, rate, input.full_scale_pa).map_err(|e| bad("full_scale_pa", e.to_string()))?;
    solidcraft_io::multiphysics::write_wav(std::path::Path::new(&input.path), &bytes).map_err(|e| bad("path", e.to_string()))?;
    reply(AcousticWavReply { file: input.path, samples: samples.len(), sample_rate_hz: rate, full_scale_pa: scale })
}
