//! Optical studies of the loaded model: light sources, receivers and detector planes in the
//! design, the bodies' optical surfaces, and what a run's rays found
//! (`solidcraft_multiphysics::optics`), for LED lighting and infrared light curtains.
//!
//! The case is built like any study of the model (`multiphysics_model::commit`), from the
//! design's bodies as they are now; only the solver and what it is given differ.
use super::model::{commit, linked};
use super::{parse, reply, selected};
use crate::schema::multiphysics::*;
use crate::{Result, Session, params::bad};
use serde_json::Value;
use solidcraft_multiphysics::model::ModelLink;
use solidcraft_multiphysics::optics::{
    self, ModelCamera, ModelDetector, ModelLightSource, ModelOpening, ModelOptics, ModelReceiver, ModelRoomLight, ModelSpectrometer, OpticsResult,
};
use solidcraft_multiphysics::{RunEvidence, Study};
use std::sync::Arc;

/// A new source's power when none is given, W.
const DEFAULT_POWER_W: f64 = 1.0;
/// A room's illuminance when none is given: an office.
const DEFAULT_ROOM_LUX: f64 = 500.0;

fn optics_of(link: &mut ModelLink) -> Result<&mut ModelOptics> {
    link.optics.as_mut().ok_or_else(|| bad("id", "this study of the model is not an optical study"))
}

pub(super) fn create(session: &mut Session, params: &Value) -> Result<Value> {
    let input: OpticsCreate = parse(params)?;
    let link = ModelLink { bodies: input.bodies, selection: input.selection, optics: Some(ModelOptics::default()), ..Default::default() };
    link.validate().map_err(|e| bad("", e.to_string()))?;
    let mut project = session.doc.multiphysics.as_ref().clone();
    project.next_id = project.next_id.max(session.multiphysics_jobs.next_study);
    let study = project.create(optics::TEMPLATE, &input.name).map_err(|e| bad("name", e.to_string()))?;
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
    let input: OpticsSet = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let o = optics_of(&mut link)?;
    if let Some(v) = input.default_surface {
        o.default_surface = v;
    }
    if let Some(v) = input.test_objects {
        o.test_objects = v;
    }
    if let Some(v) = input.max_bounces {
        o.max_bounces = v;
    }
    if let Some(v) = input.path_rays {
        o.path_rays = v;
    }
    if let Some(v) = input.switch_fraction {
        o.switch_fraction = v;
    }
    if let Some(v) = input.seed {
        o.seed = v;
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn surface(session: &mut Session, params: &Value) -> Result<Value> {
    let input: OpticsSurfaceInput = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let o = optics_of(&mut link)?;
    match (input.remove, input.surface) {
        (true, _) => {
            o.surfaces.remove(&input.body).ok_or_else(|| bad("body", format!("{} has no surface of its own", input.body)))?;
        }
        (false, Some(surface)) => {
            o.surfaces.insert(input.body.trim().to_string(), surface);
        }
        (false, None) => return Err(bad("surface", "give the body's surface, or remove: true")),
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn source(session: &mut Session, params: &Value) -> Result<Value> {
    let input: OpticsSourceInput = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let o = optics_of(&mut link)?;
    let found = o.sources.iter().position(|s| s.name == input.name);
    if input.remove {
        let at = found.ok_or_else(|| bad("name", format!("the study has no light source called {}", input.name)))?;
        let name = o.sources.remove(at).name;
        // Receivers watching it watch nothing now.
        for r in &mut o.receivers {
            if r.paired_source.as_deref() == Some(name.as_str()) {
                r.paired_source = None;
            }
        }
        return commit(session, &input.id, input.expected_revision, link);
    }
    let efficacy = input.luminous_efficacy_lm_per_w.map(|e| (e != 0.0).then_some(e));
    let wavelength = input.wavelength_nm.map(|w| (w != 0.0).then_some(w));
    match found {
        Some(at) => {
            let s = &mut o.sources[at];
            if let Some(v) = input.point_mm {
                s.point_mm = v;
            }
            if let Some(v) = input.direction {
                s.direction = v;
            }
            if let Some(v) = input.half_angle_deg {
                s.half_angle_deg = v;
            }
            if let Some(v) = input.power_w {
                s.power_w = v;
            }
            if let Some(v) = input.rays {
                s.rays = v;
            }
            if let Some(v) = input.radius_mm {
                s.radius_mm = v;
            }
            if let Some(v) = efficacy {
                s.luminous_efficacy_lm_per_w = v;
            }
            if let Some(v) = wavelength {
                s.wavelength_nm = v;
                // One colour or several, the one given last.
                if v.is_some() && input.spectrum.is_none() {
                    s.spectrum.clear();
                }
            }
            if let Some(v) = input.spectrum {
                if !v.is_empty() && wavelength.is_none() {
                    s.wavelength_nm = None;
                }
                s.spectrum = v;
            }
        }
        None => {
            let point = input.point_mm.ok_or_else(|| bad("point_mm", "a new light source needs its point"))?;
            let direction = input.direction.ok_or_else(|| bad("direction", "a new light source needs the way it points"))?;
            let defaults = ModelLightSource {
                name: String::new(),
                point_mm: point,
                direction,
                half_angle_deg: 60.0,
                power_w: DEFAULT_POWER_W,
                rays: 100_000,
                radius_mm: 0.0,
                luminous_efficacy_lm_per_w: None,
                wavelength_nm: None,
                spectrum: Vec::new(),
            };
            o.sources.push(ModelLightSource {
                name: input.name.trim().to_string(),
                half_angle_deg: input.half_angle_deg.unwrap_or(defaults.half_angle_deg),
                power_w: input.power_w.unwrap_or(defaults.power_w),
                rays: input.rays.unwrap_or(defaults.rays),
                radius_mm: input.radius_mm.unwrap_or(defaults.radius_mm),
                luminous_efficacy_lm_per_w: efficacy.flatten(),
                wavelength_nm: wavelength.flatten(),
                spectrum: input.spectrum.unwrap_or_default(),
                ..defaults
            });
        }
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn receiver(session: &mut Session, params: &Value) -> Result<Value> {
    let input: OpticsReceiverInput = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let o = optics_of(&mut link)?;
    let found = o.receivers.iter().position(|r| r.name == input.name);
    if input.remove {
        let at = found.ok_or_else(|| bad("name", format!("the study has no receiver called {}", input.name)))?;
        o.receivers.remove(at);
        return commit(session, &input.id, input.expected_revision, link);
    }
    let paired = input.paired_source.map(|p| (!p.trim().is_empty()).then(|| p.trim().to_string()));
    match found {
        Some(at) => {
            let r = &mut o.receivers[at];
            if let Some(v) = input.point_mm {
                r.point_mm = v;
            }
            if let Some(v) = input.normal {
                r.normal = v;
            }
            if let Some(v) = input.radius_mm {
                r.radius_mm = v;
            }
            if let Some(v) = input.half_fov_deg {
                r.half_fov_deg = v;
            }
            if let Some(v) = paired {
                r.paired_source = v;
            }
        }
        None => {
            let point = input.point_mm.ok_or_else(|| bad("point_mm", "a new receiver needs its point"))?;
            let normal = input.normal.ok_or_else(|| bad("normal", "a new receiver needs the way it faces"))?;
            o.receivers.push(ModelReceiver {
                name: input.name.trim().to_string(),
                point_mm: point,
                normal,
                radius_mm: input.radius_mm.unwrap_or(1.0),
                half_fov_deg: input.half_fov_deg.unwrap_or(90.0),
                paired_source: paired.flatten(),
            });
        }
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn detector(session: &mut Session, params: &Value) -> Result<Value> {
    let input: OpticsDetectorInput = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let o = optics_of(&mut link)?;
    let found = o.detectors.iter().position(|d| d.name == input.name);
    if input.remove {
        let at = found.ok_or_else(|| bad("name", format!("the study has no detector plane called {}", input.name)))?;
        o.detectors.remove(at);
        return commit(session, &input.id, input.expected_revision, link);
    }
    match found {
        Some(at) => {
            let d = &mut o.detectors[at];
            if let Some(v) = input.center_mm {
                d.center_mm = v;
            }
            if let Some(v) = input.normal {
                d.normal = v;
            }
            if let Some(v) = input.up {
                d.up = v;
            }
            if let Some(v) = input.width_mm {
                d.width_mm = v;
            }
            if let Some(v) = input.height_mm {
                d.height_mm = v;
            }
            if let Some(v) = input.cells {
                d.cells = v;
            }
            if let Some(v) = input.two_sided {
                d.two_sided = v;
            }
        }
        None => {
            let center = input.center_mm.ok_or_else(|| bad("center_mm", "a new detector plane needs its centre"))?;
            let normal = input.normal.ok_or_else(|| bad("normal", "a new detector plane needs the way it faces"))?;
            let (width, height) = match (input.width_mm, input.height_mm) {
                (Some(w), Some(h)) => (w, h),
                _ => return Err(bad("width_mm", "a new detector plane needs its width and height")),
            };
            let up = input.up.unwrap_or_else(|| optics::default_up(normal));
            o.detectors.push(ModelDetector {
                name: input.name.trim().to_string(),
                center_mm: center,
                normal,
                up,
                width_mm: width,
                height_mm: height,
                cells: input.cells.unwrap_or([50, 50]),
                two_sided: input.two_sided.unwrap_or(false),
            });
        }
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn spectrometer(session: &mut Session, params: &Value) -> Result<Value> {
    let input: OpticsSpectrometerInput = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let o = optics_of(&mut link)?;
    let found = o.spectrometers.iter().position(|s| s.name == input.name);
    if input.remove {
        let at = found.ok_or_else(|| bad("name", format!("the study has no spectrum meter called {}", input.name)))?;
        o.spectrometers.remove(at);
        return commit(session, &input.id, input.expected_revision, link);
    }
    if input.radius_mm.is_some() && input.size_mm.is_some() {
        return Err(bad("size_mm", "a point's radius or an area's size, not both"));
    }
    let mut meter = match found {
        Some(at) => o.spectrometers[at].clone(),
        None => {
            let center = input.center_mm.ok_or_else(|| bad("center_mm", "a new spectrum meter needs its place"))?;
            let normal = input.normal.ok_or_else(|| bad("normal", "a new spectrum meter needs the way it faces"))?;
            ModelSpectrometer::new(input.name.trim().to_string(), center, normal)
        }
    };
    if let Some(v) = input.center_mm {
        meter.center_mm = v;
    }
    if let Some(v) = input.normal {
        meter.normal = v;
    }
    if let Some(v) = input.radius_mm {
        (meter.radius_mm, meter.size_mm) = (Some(v), None);
    }
    if let Some(v) = input.size_mm {
        (meter.radius_mm, meter.size_mm) = (None, Some(v));
    }
    meter.up = input.up.or(meter.up);
    if let Some(v) = input.half_fov_deg {
        meter.half_fov_deg = v;
    }
    if let Some(v) = input.range_nm {
        meter.range_nm = v;
    }
    if let Some(v) = input.bins {
        meter.bins = v;
    }
    match found {
        Some(at) => o.spectrometers[at] = meter,
        None => o.spectrometers.push(meter),
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn camera(session: &mut Session, params: &Value) -> Result<Value> {
    let input: OpticsCameraInput = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let o = optics_of(&mut link)?;
    let found = o.cameras.iter().position(|c| c.name == input.name);
    if input.remove {
        let at = found.ok_or_else(|| bad("name", format!("the study has no camera called {}", input.name)))?;
        o.cameras.remove(at);
        return commit(session, &input.id, input.expected_revision, link);
    }
    let mut camera = match found {
        Some(at) => o.cameras[at].clone(),
        None => {
            let eye = input.eye_mm.ok_or_else(|| bad("eye_mm", "a new camera needs its place"))?;
            let target = input.target_mm.ok_or_else(|| bad("target_mm", "a new camera needs a point to look at"))?;
            ModelCamera::new(input.name.trim().to_string(), eye, target)
        }
    };
    if let Some(v) = input.eye_mm {
        camera.eye_mm = v;
    }
    if let Some(v) = input.target_mm {
        camera.target_mm = v;
    }
    if let Some(v) = input.up {
        camera.up = v;
    }
    if let Some(v) = input.angle_deg {
        camera.angle_deg = v;
    }
    if let Some(v) = input.pixels {
        camera.pixels = v;
    }
    if let Some(v) = input.samples {
        camera.samples = v;
    }
    if let Some(v) = input.light_rays {
        camera.light_rays = v;
    }
    if let Some(v) = input.gather_mm {
        camera.gather_mm = (v != 0.0).then_some(v);
    }
    if let Some(v) = input.white_level {
        camera.white_level = (v != 0.0).then_some(v);
    }
    if let Some(v) = input.fill_light {
        camera.fill_light = v;
    }
    match found {
        Some(at) => o.cameras[at] = camera,
        None => o.cameras.push(camera),
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn room_light(session: &mut Session, params: &Value) -> Result<Value> {
    let input: OpticsRoomLightInput = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let o = optics_of(&mut link)?;
    if input.remove {
        o.room_light.take().ok_or_else(|| bad("remove", "the study has no room light"))?;
        return commit(session, &input.id, input.expected_revision, link);
    }
    let room = o.room_light.get_or_insert_with(|| ModelRoomLight::new(DEFAULT_ROOM_LUX));
    if let Some(v) = input.illuminance_lux {
        room.illuminance_lux = v;
    }
    if let Some(v) = input.luminous_efficacy_lm_per_w {
        room.luminous_efficacy_lm_per_w = (v != 0.0).then_some(v);
    }
    if let Some(v) = input.wavelength_nm {
        room.wavelength_nm = (v != 0.0).then_some(v);
    }
    if let Some(v) = input.rays {
        room.rays = v;
    }
    if let Some(v) = input.spinning {
        room.spinning = v;
    }
    commit(session, &input.id, input.expected_revision, link)
}

pub(super) fn opening(session: &mut Session, params: &Value) -> Result<Value> {
    let input: OpticsOpeningInput = parse(params)?;
    let (_, mut link) = linked(session, &input.id)?;
    let room =
        optics_of(&mut link)?.room_light.as_mut().ok_or_else(|| bad("id", "give the study its room light first (multiphysics.optics.room_light)"))?;
    let found = room.openings.iter().position(|o| o.name == input.name);
    if input.remove {
        let at = found.ok_or_else(|| bad("name", format!("the study has no opening called {}", input.name)))?;
        room.openings.remove(at);
        return commit(session, &input.id, input.expected_revision, link);
    }
    match found {
        Some(at) => {
            let o = &mut room.openings[at];
            if let Some(v) = input.center_mm {
                o.center_mm = v;
            }
            if let Some(v) = input.normal {
                o.normal = v;
            }
            if let Some(v) = input.up {
                o.up = v;
            }
            if let Some(v) = input.width_mm {
                o.width_mm = v;
            }
            if let Some(v) = input.height_mm {
                o.height_mm = v;
            }
        }
        None => {
            let center = input.center_mm.ok_or_else(|| bad("center_mm", "a new opening needs its centre"))?;
            let normal = input.normal.ok_or_else(|| bad("normal", "a new opening needs the way it faces"))?;
            let (Some(width), Some(height)) = (input.width_mm, input.height_mm) else {
                return Err(bad("width_mm", "a new opening needs its width and height"));
            };
            room.openings.push(ModelOpening {
                name: input.name.trim().to_string(),
                center_mm: center,
                normal,
                up: input.up.unwrap_or_else(|| optics::default_up(normal)),
                width_mm: width,
                height_mm: height,
            });
        }
    }
    commit(session, &input.id, input.expected_revision, link)
}

/// A kept run of an optical study, or its latest, and the report it wrote.
pub(super) fn run_report(study: &Study, run_id: Option<&str>) -> Result<(RunEvidence, OpticsResult)> {
    if !optics::is_optical(&study.case) {
        return Err(bad("id", "this study is not an optical study"));
    }
    let run = kept_run(study, run_id)?;
    let report = run.artifacts.iter().find(|a| a.name == "optics_report.json").ok_or_else(|| bad("run_id", "the run has no optics_report.json"))?;
    let result = optics::read_report(&report.text).map_err(|e| bad("run_id", e.to_string()))?;
    Ok((run.clone(), result))
}

pub(super) fn kept_run<'a>(study: &'a Study, run_id: Option<&str>) -> Result<&'a RunEvidence> {
    match run_id {
        Some(id) => study.runs.iter().find(|r| r.id == id).ok_or_else(|| bad("run_id", format!("the study has no kept run {id}"))),
        None => study.runs.last().ok_or_else(|| bad("id", "the study has no run yet; run it first")),
    }
}

pub(super) fn result(session: &mut Session, params: &Value) -> Result<Value> {
    let input: OpticsResultInput = parse(params)?;
    let study = selected(session, &input.id)?;
    let (run, result) = run_report(&study, input.run_id.as_deref())?;
    let artifact = |name: &str| run.artifacts.iter().find(|a| a.name == name).map(|a| a.text.as_str());
    let maps = match (input.maps, artifact("detectors.json")) {
        (true, Some(text)) => optics::read_maps(text).map_err(|e| bad("run_id", e.to_string()))?,
        _ => Vec::new(),
    };
    let rays = match (input.rays, artifact("ray_paths.json")) {
        (true, Some(text)) => optics::read_paths(text).map_err(|e| bad("run_id", e.to_string()))?,
        _ => Vec::new(),
    };
    let mut pictures = match artifact("optics_render.json") {
        Some(text) => optics::read_pictures(text).map_err(|e| bad("run_id", e.to_string()))?,
        None => Vec::new(),
    };
    if !input.pixels {
        pictures.iter_mut().for_each(|p| p.rgb_base64.clear());
    }
    reply(OpticsResultReply { id: input.id, run_id: run.id.clone(), result, maps, rays, pictures })
}
