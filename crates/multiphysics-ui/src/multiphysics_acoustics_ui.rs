//! An acoustic study of the loaded model: sound sources and microphones placed in the design's
//! 3-D view, the run's length and wall absorption, and what the run heard — each microphone's
//! level, spectrum, peaks (with their sharpness, so a casing's cavity resonance stands out),
//! third-octave bands, the loudest places, and its sound saved as a WAV file.
//!
//! The level maps (`acoustics.vti`) are fields like any other run's, so Cut Plots and Surface
//! Plots draw them as heat maps over the model. Every change here is a
//! `multiphysics.acoustics.*` command.
use egui::{RichText, Stroke};
use serde_json::{Value, json};
use solidcraft_engine::multiphysics::Study;
use solidcraft_engine::multiphysics::acoustics::{AcousticResult, ModelAcoustics};
use solidcraft_theme::Tokens;

use super::{State, command, tr};
use crate::SolveApp;

/// The signals a new source can send, as `SoundSignal` names them.
const SIGNALS: [(&str, &str); 3] =
    [("tone", "multiphysics.sound_signal_tone"), ("noise", "multiphysics.sound_signal_noise"), ("pulse", "multiphysics.sound_signal_pulse")];

/// What the acoustic panels remember between frames.
#[derive(Default)]
pub(super) struct AcousticsUi {
    /// The point being placed, mm, as typed.
    xyz: [String; 3],
    /// The name of the source or microphone being added.
    name: String,
    /// The new source's level (dB at 1 m), frequency (Hz) and signal.
    level: String,
    frequency: String,
    signal: usize,
    /// The run's length (s) and the bodies' absorption, as typed, for the study they were typed for.
    settings: Option<(String, String, String)>,
    /// The last `multiphysics.acoustics.result` reply, for the study and run it was read for.
    result: Option<(String, String, Result<AcousticResult, String>)>,
    /// The microphone whose spectrum is shown.
    microphone: usize,
    /// Where Save WAV writes, as typed: empty for `<microphone>.wav`.
    wav_path: String,
}

/// The study's sound setup, when it is an acoustic study of the model.
pub(super) fn acoustics(study: &Study) -> Option<&ModelAcoustics> {
    study.model.as_ref().and_then(|link| link.acoustics.as_ref())
}

fn base(study: &Study) -> Value {
    json!({"id": study.id, "expected_revision": study.revision})
}

/// The first point picked on the model, mm.
fn picked_point(app: &SolveApp) -> Option<[f64; 3]> {
    app.session.selection.iter().find_map(|sel| match sel {
        solidcraft_engine::Sel::Face { point, .. } => Some([point.x, point.y, point.z]),
        _ => None,
    })
}

fn number(text: &str) -> Option<f64> {
    text.trim().parse::<f64>().ok().filter(|v| v.is_finite())
}

/// The setup: sources and microphones, and how long the run listens.
pub(super) fn setup_panel(app: &mut SolveApp, state: &mut State, study: &Study, ui: &mut egui::Ui) {
    let t = Tokens::get();
    let Some(sound) = acoustics(study).cloned() else { return };
    ui.label(RichText::new(tr("multiphysics.sound_hint")).small().color(t.text_dim));
    // The run.
    let (duration, absorption) = match &state.acoustics_ui.settings {
        Some((id, d, a)) if *id == study.id => (d.clone(), a.clone()),
        _ => (sound.duration_s.to_string(), sound.wall_absorption.to_string()),
    };
    let (mut duration, mut absorption) = (duration, absorption);
    let mut apply = false;
    crate::ui_kit::row(ui, tr("multiphysics.sound_duration"), |ui| {
        let response = ui.add(egui::TextEdit::singleline(&mut duration).desired_width(80.0));
        crate::scenario::publish_target("multiphysics:sound_duration", response.rect);
    });
    crate::ui_kit::row(ui, tr("multiphysics.sound_absorption"), |ui| {
        let response = ui.add(egui::TextEdit::singleline(&mut absorption).desired_width(80.0));
        crate::scenario::publish_target("multiphysics:sound_absorption", response.rect);
        let button = crate::ui_kit::button(ui, tr("multiphysics.model_apply"), crate::ui_kit::Button::Small);
        crate::scenario::publish_target("multiphysics:sound_apply", button.rect);
        apply = button.clicked();
    });
    state.acoustics_ui.settings = Some((study.id.clone(), duration.clone(), absorption.clone()));
    if apply {
        let mut params = base(study);
        if let Some(d) = number(&duration) {
            params["duration_s"] = json!(d);
        }
        if let Some(a) = number(&absorption) {
            params["wall_absorption"] = json!(a);
        }
        if command(app, state, "multiphysics.acoustics.set", params).is_some() {
            state.acoustics_ui.settings = None;
        }
    }
    ui.separator();
    // What is placed now.
    ui.strong(tr("multiphysics.sound_sources"));
    let mut remove: Option<(&str, String)> = None;
    for source in &sound.sources {
        ui.horizontal(|ui| {
            ui.label(format!("{} · {:.0} dB · {}", source.name, source.level_db, signal_label(&source.signal)));
            if crate::ui_kit::button(ui, tr("multiphysics.sound_remove"), crate::ui_kit::Button::Small).clicked() {
                remove = Some(("multiphysics.acoustics.source", source.name.clone()));
            }
        });
    }
    ui.strong(tr("multiphysics.sound_microphones"));
    for microphone in &sound.microphones {
        ui.horizontal(|ui| {
            let [x, y, z] = microphone.point_mm;
            ui.label(format!("{} · {x:.0}, {y:.0}, {z:.0} mm", microphone.name));
            if crate::ui_kit::button(ui, tr("multiphysics.sound_remove"), crate::ui_kit::Button::Small).clicked() {
                remove = Some(("multiphysics.acoustics.microphone", microphone.name.clone()));
            }
        });
    }
    if let Some((id, name)) = remove {
        let mut params = base(study);
        params["name"] = json!(name);
        params["remove"] = json!(true);
        command(app, state, id, params);
        return;
    }
    ui.separator();
    // A new source or microphone: at the point picked on the model, or at the typed point.
    ui.strong(tr("multiphysics.sound_place"));
    let ui_state = &mut state.acoustics_ui;
    if let Some(point) = picked_point(app)
        && crate::ui_kit::button(ui, tr("multiphysics.sound_use_pick"), crate::ui_kit::Button::Small).clicked()
    {
        ui_state.xyz = point.map(|v| format!("{v:.1}"));
    }
    ui.horizontal(|ui| {
        for (axis, (value, handle)) in
            ui_state.xyz.iter_mut().zip(["multiphysics:sound_x", "multiphysics:sound_y", "multiphysics:sound_z"]).enumerate()
        {
            ui.label(["X", "Y", "Z"][axis]);
            let response = ui.add(egui::TextEdit::singleline(value).desired_width(56.0));
            crate::scenario::publish_target(handle, response.rect);
        }
        ui.label("mm");
    });
    crate::ui_kit::row(ui, tr("multiphysics.sound_name"), |ui| {
        let response = ui.add(egui::TextEdit::singleline(&mut ui_state.name).desired_width(120.0));
        crate::scenario::publish_target("multiphysics:sound_name", response.rect);
    });
    crate::ui_kit::row(ui, tr("multiphysics.sound_signal"), |ui| {
        egui::ComboBox::from_id_salt("multiphysics:sound_signal").selected_text(tr(SIGNALS[ui_state.signal.min(2)].1)).show_ui(ui, |ui| {
            for (index, (_, key)) in SIGNALS.iter().enumerate() {
                ui.selectable_value(&mut ui_state.signal, index, tr(key));
            }
        });
    });
    crate::ui_kit::row(ui, tr("multiphysics.sound_level"), |ui| {
        ui.add(egui::TextEdit::singleline(&mut ui_state.level).hint_text("90").desired_width(56.0));
        ui.label(tr("multiphysics.sound_frequency"));
        ui.add(egui::TextEdit::singleline(&mut ui_state.frequency).hint_text("1000").desired_width(64.0));
    });
    let point: Option<[f64; 3]> = match ui_state.xyz.iter().map(|v| number(v)).collect::<Option<Vec<_>>>().as_deref() {
        Some([x, y, z]) => Some([*x, *y, *z]),
        _ => None,
    };
    let name = ui_state.name.trim().to_string();
    let ready = point.is_some() && !name.is_empty();
    let (mut add_source, mut add_microphone) = (false, false);
    ui.horizontal(|ui| {
        add_microphone = super::button(ui, "multiphysics.sound_add_microphone", "multiphysics:sound_add_microphone", ready).clicked();
        add_source = super::button(ui, "multiphysics.sound_add_source", "multiphysics:sound_add_source", ready).clicked();
    });
    let Some(point) = point else { return };
    let mut params = base(study);
    params["name"] = json!(name);
    params["point_mm"] = json!(point);
    if add_microphone {
        if command(app, state, "multiphysics.acoustics.microphone", params).is_some() {
            state.acoustics_ui.name.clear();
        }
    } else if add_source {
        let ui_state = &state.acoustics_ui;
        let frequency = number(&ui_state.frequency).unwrap_or(1000.0);
        params["level_db"] = json!(number(&ui_state.level).unwrap_or(90.0));
        params["signal"] = match SIGNALS[ui_state.signal.min(2)].0 {
            "noise" => json!({"kind": "noise", "low_hz": frequency / 8.0, "high_hz": frequency}),
            "pulse" => json!({"kind": "pulse", "frequency_hz": frequency}),
            _ => json!({"kind": "tone", "frequency_hz": frequency}),
        };
        if command(app, state, "multiphysics.acoustics.source", params).is_some() {
            state.acoustics_ui.name.clear();
        }
    }
}

fn signal_label(signal: &solidcraft_engine::multiphysics::acoustics::SoundSignal) -> String {
    use solidcraft_engine::multiphysics::acoustics::SoundSignal as S;
    match signal {
        S::Tone { frequency_hz } => format!("{} {frequency_hz} Hz", tr("multiphysics.sound_signal_tone")),
        S::Pulse { frequency_hz } => format!("{} {frequency_hz} Hz", tr("multiphysics.sound_signal_pulse")),
        S::Noise { low_hz, high_hz, .. } => format!("{} {low_hz}–{high_hz} Hz", tr("multiphysics.sound_signal_noise")),
        S::Sweep { from_hz, to_hz } => format!("{} {from_hz}–{to_hz} Hz", tr("multiphysics.sound_signal_sweep")),
    }
}

/// The latest run's result, read once per run.
fn result<'a>(app: &mut SolveApp, state: &'a mut State, study: &Study) -> Option<&'a Result<AcousticResult, String>> {
    let run = study.runs.last()?.id.clone();
    let fresh = !matches!(&state.acoustics_ui.result, Some((id, r, _)) if *id == study.id && *r == run);
    if fresh {
        let reply = app
            .run("multiphysics.acoustics.result", json!({"id": study.id, "run_id": run}))
            .and_then(|reply| serde_json::from_value::<AcousticResult>(reply["result"].clone()).map_err(|e| e.to_string()));
        state.acoustics_ui.result = Some((study.id.clone(), run, reply));
    }
    state.acoustics_ui.result.as_ref().map(|(_, _, reply)| reply)
}

/// What the run heard: each microphone's levels, the chosen one's spectrum, peaks and bands, the
/// loudest places, and Save WAV.
pub(super) fn results_panel(app: &mut SolveApp, state: &mut State, study: &Study, ui: &mut egui::Ui) {
    let t = Tokens::get();
    let reply = match result(app, state, study) {
        None => {
            ui.label(RichText::new(tr("multiphysics.sound_no_run")).color(t.text_dim));
            return;
        }
        Some(Err(error)) => {
            ui.colored_label(t.error, error.as_str());
            return;
        }
        Some(Ok(result)) => result.clone(),
    };
    ui.label(
        RichText::new(solidcraft_ui_text::format(
            "multiphysics.sound_valid_up_to",
            &[("hz", &format!("{:.0}", reply.valid_up_to_hz)), ("cell", &format!("{:.1}", reply.cell_mm))],
        ))
        .small()
        .color(t.text_dim),
    );
    // One row per microphone; a click shows its spectrum.
    egui::Grid::new("multiphysics:sound_microphones").striped(true).show(ui, |ui| {
        for key in ["multiphysics.sound_microphone", "multiphysics.sound_spl", "multiphysics.sound_spl_a", "multiphysics.sound_peak"] {
            ui.strong(tr(key));
        }
        ui.label("");
        ui.end_row();
        for (index, microphone) in reply.microphones.iter().enumerate() {
            if ui.selectable_label(state.acoustics_ui.microphone == index, &microphone.name).clicked() {
                state.acoustics_ui.microphone = index;
            }
            ui.label(format!("{:.1} dB", microphone.spl_db));
            ui.label(format!("{:.1} dB(A)", microphone.a_weighted_db));
            ui.label(format!("{:.1} dB", microphone.peak_spl_db));
            let save = crate::ui_kit::button(ui, tr("multiphysics.sound_save_wav"), crate::ui_kit::Button::Small);
            crate::scenario::publish_target(&format!("multiphysics:sound_wav_{index}"), save.rect);
            if save.clicked() {
                save_wav(app, state, study, &microphone.name);
            }
            ui.end_row();
        }
    });
    crate::ui_kit::text_row(ui, tr("multiphysics.sound_wav_path"), &mut state.acoustics_ui.wav_path, "");
    let Some(microphone) = reply.microphones.get(state.acoustics_ui.microphone).or(reply.microphones.first()) else { return };
    ui.separator();
    ui.strong(solidcraft_ui_text::format("multiphysics.sound_spectrum_of", &[("name", &microphone.name)]));
    // The spectrum against log frequency, its peaks marked by the table below.
    let curve: Vec<Option<(f64, f64)>> = microphone
        .spectrum
        .frequency_hz
        .iter()
        .zip(&microphone.spectrum.level_db)
        .map(|(f, l)| (*f > 0.0).then(|| (cad_geom::det::DetMath::det_log10(*f), *l)))
        .collect();
    let bands: Vec<Option<(f64, f64)>> =
        microphone.bands.iter().filter(|b| b.centre_hz > 0.0).map(|b| Some((cad_geom::det::DetMath::det_log10(b.centre_hz), b.level_db))).collect();
    super::plot_series(ui, &[(t.accent, curve), (t.form_success, bands)]);
    ui.label(RichText::new(tr("multiphysics.sound_spectrum_axes")).small().color(t.text_dim));
    // The peaks: a sharp one (high Q) is a resonance, such as a casing's cavity ringing.
    egui::Grid::new("multiphysics:sound_peaks").striped(true).show(ui, |ui| {
        for key in
            ["multiphysics.sound_peak_frequency", "multiphysics.sound_peak_level", "multiphysics.sound_peak_bandwidth", "multiphysics.sound_peak_q"]
        {
            ui.strong(tr(key));
        }
        ui.end_row();
        for peak in &microphone.peaks {
            ui.label(format!("{:.1} Hz", peak.frequency_hz));
            ui.label(format!("{:.1} dB", peak.level_db));
            ui.label(format!("{:.1} Hz", peak.bandwidth_hz));
            let q = RichText::new(format!("{:.0}", peak.q));
            ui.label(if peak.q >= 10.0 { q.color(t.warning) } else { q });
            ui.end_row();
        }
    });
    ui.label(RichText::new(tr("multiphysics.sound_q_hint")).small().color(t.text_dim));
    // Where it is loudest.
    ui.separator();
    ui.strong(tr("multiphysics.sound_loudest"));
    for point in reply.loudest.iter().chain(&reply.map_loudest).take(12) {
        let [x, y, z] = point.point_mm;
        let at = point.frequency_hz.map_or_else(String::new, |f| format!(" @ {f:.0} Hz"));
        ui.label(format!("{:.1} dB{at} · {x:.0}, {y:.0}, {z:.0} mm", point.spl_db));
    }
    for note in &reply.notes {
        ui.label(RichText::new(note).small().color(t.text_dim));
    }
    ui.label(RichText::new(tr("multiphysics.sound_map_hint")).small().color(t.text_dim));
}

/// Write a microphone's sound to the typed path, or to `<microphone>.wav`.
fn save_wav(app: &mut SolveApp, state: &mut State, study: &Study, microphone: &str) {
    let typed = state.acoustics_ui.wav_path.trim();
    let path = if typed.is_empty() { format!("{microphone}.wav") } else { typed.to_string() };
    let run = study.runs.last().map(|r| r.id.clone());
    command(app, state, "multiphysics.acoustics.wav", json!({"id": study.id, "run_id": run, "microphone": microphone, "path": path}));
}

/// Sources, microphones and the loudest point drawn over the model.
pub(super) fn overlay(app: &mut SolveApp, state: &mut State, study: &Study, ui: &egui::Ui, rect: egui::Rect) {
    let Some(sound) = acoustics(study).cloned() else { return };
    let t = Tokens::get();
    let proj = crate::viewport::projection(app, rect);
    let painter = ui.painter_at(rect);
    let to_screen = |p: [f64; 3]| proj.to_screen(solidcraft_engine::kernel::api::record::Vec3::new(p[0], p[1], p[2]));
    for source in &sound.sources {
        if let Some(at) = to_screen(source.point_mm) {
            painter.circle_filled(at, 6.0, t.warning);
            for r in [10.0, 14.0] {
                painter.circle_stroke(at, r, Stroke::new(1.5, t.warning.gamma_multiply(0.6)));
            }
            super::model_ui::tag(&painter, rect, at + egui::vec2(8.0, -8.0), &source.name, t.warning);
        }
    }
    for microphone in &sound.microphones {
        if let Some(at) = to_screen(microphone.point_mm) {
            painter.circle_filled(at, 5.0, t.accent);
            painter.line_segment([at, at + egui::vec2(0.0, 10.0)], Stroke::new(2.0, t.accent));
            super::model_ui::tag(&painter, rect, at + egui::vec2(8.0, -8.0), &microphone.name, t.accent);
        }
    }
    crate::scenario::publish_count("multiphysics:sound_marks", (sound.sources.len() + sound.microphones.len()) as f64);
    if let Some((id, _, Ok(result))) = &state.acoustics_ui.result
        && *id == study.id
        && let Some(loudest) = result.loudest.first()
        && let Some(at) = to_screen(loudest.point_mm)
    {
        painter.circle_stroke(at, 7.0, Stroke::new(2.0, t.error));
        super::model_ui::tag(&painter, rect, at + egui::vec2(8.0, 8.0), &format!("{:.1} dB", loudest.spl_db), t.error);
    }
}
