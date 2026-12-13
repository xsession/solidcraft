//! A vibration study of the loaded model: the bodies' materials, what holds them, the forces
//! that shake them and the measuring points, placed in the design's 3-D view, and what the run
//! found — the resonances, which body each one moves and where, and the frequency response with
//! its peaks.
//!
//! The mode shapes (`modes.vti`) are fields like any other run's, so Cut Plots and Surface
//! Plots draw them over the model. Every change here is a `multiphysics.vibration.*` command.
use cad_geom::det::DetMath;
use egui::{RichText, Stroke};
use serde_json::{Value, json};
use solidcraft_engine::multiphysics::Study;
use solidcraft_engine::multiphysics::vibration::{ElasticMaterial, Hold, ModelVibration, Response, VibrationResult};
use solidcraft_theme::Tokens;

use super::{State, command, tr};
use crate::SolveApp;

/// What a new item is.
const KINDS: [&str; 3] = ["multiphysics.shake_kind_support", "multiphysics.shake_kind_force", "multiphysics.shake_kind_probe"];
/// Materials to start from; the last is typed.
const MATERIALS: [(&str, Option<ElasticMaterial>); 7] = [
    ("multiphysics.shake_steel", Some(ElasticMaterial::STEEL)),
    ("multiphysics.shake_aluminium", Some(ElasticMaterial::ALUMINIUM)),
    ("multiphysics.shake_abs", Some(ElasticMaterial::ABS)),
    ("multiphysics.shake_polycarbonate", Some(ElasticMaterial::POLYCARBONATE)),
    ("multiphysics.shake_fr4", Some(ElasticMaterial::FR4)),
    ("multiphysics.shake_rubber", Some(ElasticMaterial::RUBBER)),
    ("multiphysics.shake_other", None),
];

/// What the vibration panels remember between frames.
#[derive(Default)]
pub(super) struct VibrationUi {
    /// The point being placed, and a force's or measuring point's direction, as typed.
    xyz: [String; 3],
    direction: [String; 3],
    name: String,
    kind: usize,
    /// The side of the cube a support holds (mm), and a force's size (N).
    size: String,
    newtons: String,
    /// The body being given a material or held, the material picked and the typed one's figures
    /// (GPa, Poisson's ratio, kg/m³).
    body: String,
    material: usize,
    figures: [String; 3],
    /// Cell size (mm), modes and damping (%), as typed for the study they were typed for.
    settings: Option<(String, [String; 3])>,
    /// The last result with its response, for the study and run it was read for.
    result: Option<(String, String, Result<Read, String>)>,
    /// The mode and the measuring point shown.
    mode: usize,
    probe: usize,
}

#[derive(Clone)]
struct Read {
    result: VibrationResult,
    response: Vec<Response>,
}

/// The study's vibration setup, when it is a vibration study of the model.
pub(super) fn vibration(study: &Study) -> Option<&ModelVibration> {
    study.model.as_ref().and_then(|link| link.vibration.as_ref())
}

fn base(study: &Study) -> Value {
    json!({"id": study.id, "expected_revision": study.revision})
}

fn number(text: &str) -> Option<f64> {
    text.trim().parse::<f64>().ok().filter(|v| v.is_finite())
}

fn triple(text: &[String; 3]) -> Option<[f64; 3]> {
    match text.iter().map(|v| number(v)).collect::<Option<Vec<_>>>().as_deref() {
        Some([x, y, z]) => Some([*x, *y, *z]),
        _ => None,
    }
}

/// The first face picked on the model: its body and point (mm).
fn picked(app: &SolveApp) -> Option<(String, [f64; 3])> {
    app.session.selection.iter().find_map(|sel| match sel {
        solidcraft_engine::Sel::Face { body, point, .. } => Some((body.clone(), [point.x, point.y, point.z])),
        _ => None,
    })
}

fn material_label(material: &ElasticMaterial) -> String {
    let name = MATERIALS.iter().find(|(_, m)| m.as_ref() == Some(material)).map_or("multiphysics.shake_other", |(key, _)| key);
    format!("{} · {} GPa · {} kg/m³", tr(name), material.young_modulus_gpa, material.density_kg_per_m3)
}

/// The material picked, or the one typed once its figures are complete.
fn chosen_material(ui_state: &VibrationUi) -> Option<ElasticMaterial> {
    MATERIALS[ui_state.material.min(MATERIALS.len() - 1)].1.or_else(|| {
        let [e, nu, rho] = triple(&ui_state.figures)?;
        Some(ElasticMaterial { young_modulus_gpa: e, poisson_ratio: nu, density_kg_per_m3: rho })
    })
}

fn remove_button(ui: &mut egui::Ui) -> bool {
    crate::ui_kit::button(ui, tr("multiphysics.sound_remove"), crate::ui_kit::Button::Small).clicked()
}

/// The setup: the grid and modes, materials, supports, forces and measuring points.
pub(super) fn setup_panel(app: &mut SolveApp, state: &mut State, study: &Study, ui: &mut egui::Ui) {
    let t = Tokens::get();
    let Some(shake) = vibration(study).cloned() else { return };
    ui.label(RichText::new(tr("multiphysics.shake_hint")).small().color(t.text_dim));
    let mut action: Option<(&str, Value)> = None;

    // Cell size, number of modes and damping.
    let mut settings = match &state.vibration_ui.settings {
        Some((id, text)) if *id == study.id => text.clone(),
        _ => [
            shake.cell_mm.map_or_else(String::new, |h| h.to_string()),
            shake.modes.to_string(),
            format!("{}", (shake.damping_ratio * 1e6).round() / 1e4),
        ],
    };
    for (index, (key, hint)) in
        [("multiphysics.shake_cell", tr("multiphysics.shake_automatic")), ("multiphysics.shake_modes", "10"), ("multiphysics.shake_damping", "2")]
            .into_iter()
            .enumerate()
    {
        crate::ui_kit::row(ui, tr(key), |ui| {
            let response = ui.add(egui::TextEdit::singleline(&mut settings[index]).hint_text(hint).desired_width(72.0));
            crate::scenario::publish_target(&format!("multiphysics:shake_setting_{index}"), response.rect);
        });
    }
    if super::button(ui, "multiphysics.model_apply", "multiphysics:shake_apply", true).clicked() {
        let mut params = base(study);
        params["cell_mm"] = json!(number(&settings[0]).unwrap_or(0.0));
        if let Some(n) = number(&settings[1]).filter(|n| *n >= 1.0) {
            params["modes"] = json!(n.round() as u64);
        }
        if let Some(d) = number(&settings[2]) {
            params["damping_ratio"] = json!(d / 100.0);
        }
        action = Some(("multiphysics.vibration.set", params));
    }
    state.vibration_ui.settings = Some((study.id.clone(), settings));
    ui.label(RichText::new(tr("multiphysics.shake_cell_hint")).small().color(t.text_dim));
    ui.separator();

    // Materials: the default, then each body's own.
    ui.strong(tr("multiphysics.shake_materials"));
    ui.label(format!("{}: {}", tr("multiphysics.shake_default_material"), material_label(&shake.default_material)));
    for (body, material) in &shake.materials {
        ui.horizontal(|ui| {
            ui.label(format!("{body}: {}", material_label(material)));
            if remove_button(ui) {
                let mut params = base(study);
                params["body"] = json!(body);
                params["remove"] = json!(true);
                action = Some(("multiphysics.vibration.material", params));
            }
        });
    }
    let pick = picked(app);
    let ui_state = &mut state.vibration_ui;
    if let Some((body, _)) = &pick
        && crate::ui_kit::button(ui, tr("multiphysics.light_use_picked_body"), crate::ui_kit::Button::Small).clicked()
    {
        ui_state.body = body.clone();
    }
    crate::ui_kit::row(ui, tr("multiphysics.light_body"), |ui| {
        let response = ui.add(egui::TextEdit::singleline(&mut ui_state.body).desired_width(120.0));
        crate::scenario::publish_target("multiphysics:shake_body", response.rect);
    });
    crate::ui_kit::row(ui, tr("multiphysics.shake_material"), |ui| {
        let shown = MATERIALS[ui_state.material.min(MATERIALS.len() - 1)].0;
        egui::ComboBox::from_id_salt("multiphysics:shake_material").selected_text(tr(shown)).show_ui(ui, |ui| {
            for (index, (key, _)) in MATERIALS.iter().enumerate() {
                ui.selectable_value(&mut ui_state.material, index, tr(key));
            }
        });
    });
    if MATERIALS[ui_state.material.min(MATERIALS.len() - 1)].1.is_none() {
        for (value, (key, hint)) in ui_state.figures.iter_mut().zip([
            ("multiphysics.shake_young", "69"),
            ("multiphysics.shake_poisson", "0.33"),
            ("multiphysics.shake_density", "2700"),
        ]) {
            crate::ui_kit::row(ui, tr(key), |ui| ui.add(egui::TextEdit::singleline(value).hint_text(hint).desired_width(72.0)));
        }
    }
    let material = chosen_material(ui_state);
    let body = ui_state.body.trim().to_string();
    ui.horizontal(|ui| {
        if super::button(ui, "multiphysics.shake_set_material", "multiphysics:shake_set_material", material.is_some() && !body.is_empty()).clicked() {
            let mut params = base(study);
            params["body"] = json!(body);
            params["material"] = json!(material);
            action = Some(("multiphysics.vibration.material", params));
        }
        if super::button(ui, "multiphysics.light_set_default", "multiphysics:shake_set_default", material.is_some()).clicked() {
            let mut params = base(study);
            params["material"] = json!(material);
            action = Some(("multiphysics.vibration.material", params));
        }
    });
    ui.separator();

    // What is placed now.
    let mut remove: Option<(&str, String)> = None;
    ui.strong(tr("multiphysics.shake_supports"));
    if shake.supports.is_empty() {
        ui.label(RichText::new(tr("multiphysics.shake_free")).small().color(t.text_dim));
    }
    for s in &shake.supports {
        ui.horizontal(|ui| {
            ui.label(match &s.hold {
                Hold::Body { body } => format!("{} · {body}", s.name),
                Hold::Box { min_mm, max_mm } => {
                    let [x, y, z] = [0, 1, 2].map(|a| max_mm[a] - min_mm[a]);
                    format!("{} · {x:.1} × {y:.1} × {z:.1} mm", s.name)
                }
            });
            if remove_button(ui) {
                remove = Some(("multiphysics.vibration.support", s.name.clone()));
            }
        });
    }
    ui.strong(tr("multiphysics.shake_forces"));
    for f in &shake.forces {
        ui.horizontal(|ui| {
            ui.label(format!("{} · {} N", f.name, f.amplitude_n));
            if remove_button(ui) {
                remove = Some(("multiphysics.vibration.force", f.name.clone()));
            }
        });
    }
    ui.strong(tr("multiphysics.shake_probes"));
    for p in &shake.probes {
        ui.horizontal(|ui| {
            ui.label(&p.name);
            if remove_button(ui) {
                remove = Some(("multiphysics.vibration.probe", p.name.clone()));
            }
        });
    }
    if let Some((id, name)) = remove {
        let mut params = base(study);
        params["name"] = json!(name);
        params["remove"] = json!(true);
        action = Some((id, params));
    }
    if let Some((id, params)) = action {
        if command(app, state, id, params).is_some() && id == "multiphysics.vibration.set" {
            state.vibration_ui.settings = None;
        }
        return;
    }
    ui.separator();

    // A new item at the point picked on the model, or at the typed point.
    ui.strong(tr("multiphysics.sound_place"));
    let ui_state = &mut state.vibration_ui;
    if let Some((body, point)) = pick
        && crate::ui_kit::button(ui, tr("multiphysics.sound_use_pick"), crate::ui_kit::Button::Small).clicked()
    {
        ui_state.xyz = point.map(|v| format!("{v:.1}"));
        ui_state.body = body;
    }
    crate::ui_kit::row(ui, tr("multiphysics.light_kind"), |ui| {
        egui::ComboBox::from_id_salt("multiphysics:shake_kind").selected_text(tr(KINDS[ui_state.kind.min(2)])).show_ui(ui, |ui| {
            for (index, key) in KINDS.iter().enumerate() {
                ui.selectable_value(&mut ui_state.kind, index, tr(key));
            }
        });
    });
    let fields = |ui: &mut egui::Ui, values: &mut [String; 3], handle: &str, label: &str| {
        ui.horizontal(|ui| {
            ui.label(label);
            for (axis, value) in values.iter_mut().enumerate() {
                ui.label(["X", "Y", "Z"][axis]);
                let response = ui.add(egui::TextEdit::singleline(value).desired_width(52.0));
                crate::scenario::publish_target(&format!("{handle}_{axis}"), response.rect);
            }
        });
    };
    fields(ui, &mut ui_state.xyz, "multiphysics:shake_point", tr("multiphysics.light_point"));
    crate::ui_kit::row(ui, tr("multiphysics.sound_name"), |ui| {
        let response = ui.add(egui::TextEdit::singleline(&mut ui_state.name).desired_width(120.0));
        crate::scenario::publish_target("multiphysics:shake_name", response.rect);
    });
    let name = ui_state.name.trim().to_string();
    let point = triple(&ui_state.xyz);
    let direction = triple(&ui_state.direction).filter(|d| d.iter().any(|c| *c != 0.0));
    let mut params = base(study);
    params["name"] = json!(name);
    let id = match ui_state.kind {
        0 => {
            crate::ui_kit::row(ui, tr("multiphysics.shake_box_size"), |ui| {
                ui.add(egui::TextEdit::singleline(&mut ui_state.size).hint_text("5").desired_width(56.0));
            });
            ui.label(RichText::new(tr("multiphysics.shake_support_hint")).small().color(t.text_dim));
            let mut hold = None;
            ui.horizontal(|ui| {
                if super::button(ui, "multiphysics.shake_hold_box", "multiphysics:shake_hold_box", point.is_some() && !name.is_empty()).clicked()
                    && let Some(p) = point
                {
                    let half = number(&ui_state.size).filter(|s| *s > 0.0).unwrap_or(5.0) / 2.0;
                    hold = Some(json!({"kind": "box", "min_mm": p.map(|v| v - half), "max_mm": p.map(|v| v + half)}));
                }
                let body = ui_state.body.trim();
                if super::button(ui, "multiphysics.shake_hold_body", "multiphysics:shake_hold_body", !body.is_empty() && !name.is_empty()).clicked() {
                    hold = Some(json!({"kind": "body", "body": body}));
                }
            });
            let Some(hold) = hold else { return };
            params["hold"] = hold;
            "multiphysics.vibration.support"
        }
        kind => {
            fields(ui, &mut ui_state.direction, "multiphysics:shake_direction", tr("multiphysics.light_direction"));
            if kind == 1 {
                crate::ui_kit::row(ui, tr("multiphysics.shake_newtons"), |ui| {
                    ui.add(egui::TextEdit::singleline(&mut ui_state.newtons).hint_text("1").desired_width(56.0));
                });
            } else {
                ui.label(RichText::new(tr("multiphysics.shake_probe_hint")).small().color(t.text_dim));
            }
            // A force needs the way it pushes; a measuring point without one measures all motion.
            let ready = point.is_some() && !name.is_empty() && (kind != 1 || direction.is_some());
            if !super::button(ui, "multiphysics.light_add", "multiphysics:shake_add", ready).clicked() {
                return;
            }
            params["point_mm"] = json!(point);
            if let Some(d) = direction {
                params["direction"] = json!(d);
            }
            if kind == 1 {
                if let Some(n) = number(&ui_state.newtons) {
                    params["amplitude_n"] = json!(n);
                }
                "multiphysics.vibration.force"
            } else {
                "multiphysics.vibration.probe"
            }
        }
    };
    if command(app, state, id, params).is_some() {
        state.vibration_ui.name.clear();
    }
}

/// The latest run's result with its response, read once per run.
fn result<'a>(app: &mut SolveApp, state: &'a mut State, study: &Study) -> Option<&'a Result<Read, String>> {
    let run = study.runs.last()?.id.clone();
    let fresh = !matches!(&state.vibration_ui.result, Some((id, r, _)) if *id == study.id && *r == run);
    if fresh {
        let reply = app.run("multiphysics.vibration.result", json!({"id": study.id, "run_id": run, "response": true})).and_then(|reply| {
            let response = reply.get("response").cloned().unwrap_or(Value::Array(vec![]));
            Ok(Read {
                result: serde_json::from_value(reply["result"].clone()).map_err(|e| e.to_string())?,
                response: serde_json::from_value(response).map_err(|e| e.to_string())?,
            })
        });
        state.vibration_ui.result = Some((study.id.clone(), run, reply));
    }
    state.vibration_ui.result.as_ref().map(|(_, _, reply)| reply)
}

fn hertz(f: f64) -> String {
    if f >= 1e4 { format!("{:.2} kHz", f / 1e3) } else { format!("{f:.1} Hz") }
}

/// What the run found: the resonances, the mode shown, and the frequency response.
pub(super) fn results_panel(app: &mut SolveApp, state: &mut State, study: &Study, ui: &mut egui::Ui) {
    let t = Tokens::get();
    let read = match result(app, state, study) {
        None => {
            ui.label(RichText::new(tr("multiphysics.shake_no_run")).color(t.text_dim));
            return;
        }
        Some(Err(error)) => {
            ui.colored_label(t.error, error.as_str());
            return;
        }
        Some(Ok(read)) => read.clone(),
    };
    let r = &read.result;
    if !r.converged {
        ui.colored_label(t.warning, tr("multiphysics.shake_not_converged"));
    }
    ui.label(
        RichText::new(solidcraft_ui_text::format(
            "multiphysics.shake_grid",
            &[("cell", &format!("{:.2}", r.cell_mm)), ("mass", &format!("{:.1}", r.total_mass_kg * 1000.0))],
        ))
        .small()
        .color(t.text_dim),
    );

    // One row per resonance; a click marks on the model where it moves most.
    ui.strong(tr("multiphysics.shake_resonances"));
    egui::Grid::new("multiphysics:shake_modes").striped(true).show(ui, |ui| {
        ui.label("");
        for key in ["multiphysics.sound_frequency", "multiphysics.shake_moves_most", "multiphysics.shake_mass_xyz"] {
            ui.strong(tr(key));
        }
        ui.end_row();
        for (index, mode) in r.modes.iter().enumerate() {
            let row = ui.selectable_label(state.vibration_ui.mode == index, mode.number.to_string());
            crate::scenario::publish_target(&format!("multiphysics:shake_mode_{index}"), row.rect);
            if row.clicked() {
                state.vibration_ui.mode = index;
            }
            ui.label(hertz(mode.frequency_hz));
            let share = mode.body_energy.get(&mode.dominant_body).copied().unwrap_or(0.0);
            ui.label(format!("{} ({:.0} %)", mode.dominant_body, share * 100.0));
            let [x, y, z] = mode.effective_mass_fraction.map(|f| f * 100.0);
            ui.label(format!("{x:.0} / {y:.0} / {z:.0} %"));
            ui.end_row();
        }
    });
    ui.label(RichText::new(tr("multiphysics.shake_shapes_hint")).small().color(t.text_dim));

    // The response at one measuring point.
    if let Some(shown) = read.response.get(state.vibration_ui.probe).or(read.response.first()).cloned() {
        ui.separator();
        ui.strong(tr("multiphysics.shake_response"));
        if read.response.len() > 1 {
            egui::ComboBox::from_id_salt("multiphysics:shake_probe").selected_text(&shown.name).show_ui(ui, |ui| {
                for (index, response) in read.response.iter().enumerate() {
                    ui.selectable_value(&mut state.vibration_ui.probe, index, &response.name);
                }
            });
        } else {
            ui.label(&shown.name);
        }
        let curve: Vec<Option<(f64, f64)>> =
            shown.frequencies_hz.iter().zip(&shown.acceleration_m_per_s2).map(|(f, a)| (*a > 0.0).then(|| (*f, a.det_log10()))).collect();
        super::plot_series(ui, &[(t.accent, curve)]);
        ui.label(RichText::new(tr("multiphysics.shake_response_axes")).small().color(t.text_dim));
        if let Some(found) = r.probes.iter().find(|p| p.name == shown.name) {
            egui::Grid::new("multiphysics:shake_peaks").striped(true).show(ui, |ui| {
                for key in [
                    "multiphysics.sound_peak_frequency",
                    "multiphysics.shake_acceleration",
                    "multiphysics.shake_displacement",
                    "multiphysics.sound_peak_q",
                ] {
                    ui.strong(tr(key));
                }
                ui.end_row();
                for peak in &found.peaks {
                    ui.label(hertz(peak.frequency_hz));
                    ui.label(format!("{:.3e} m/s²", peak.acceleration_m_per_s2));
                    ui.label(format!("{:.3e} mm", peak.displacement_m * 1000.0));
                    ui.label(peak.q.map_or_else(|| "–".into(), |q| format!("{q:.0}")));
                    ui.end_row();
                }
            });
        }
    }
    for note in &r.notes {
        ui.label(RichText::new(note).small().color(t.text_dim));
    }
}

/// Supports, forces, measuring points and where the shown mode moves most, over the model.
pub(super) fn overlay(app: &mut SolveApp, state: &mut State, study: &Study, ui: &egui::Ui, rect: egui::Rect) {
    let Some(shake) = vibration(study).cloned() else { return };
    let t = Tokens::get();
    let proj = crate::viewport::projection(app, rect);
    let painter = ui.painter_at(rect);
    let to_screen = |p: [f64; 3]| proj.to_screen(solidcraft_engine::kernel::api::record::Vec3::new(p[0], p[1], p[2]));
    let mut marks = 0usize;
    for s in &shake.supports {
        // A held body has no point of its own; the panel names it.
        let Hold::Box { min_mm: lo, max_mm: hi } = &s.hold else { continue };
        marks += 1;
        let corner = |i: usize| to_screen([0, 1, 2].map(|a| if i >> a & 1 == 1 { hi[a] } else { lo[a] }));
        for (i, axis) in (0..8).flat_map(|i| (0..3).map(move |axis| (i, axis))).filter(|(i, axis)| i >> axis & 1 == 0) {
            if let (Some(a), Some(b)) = (corner(i), corner(i | 1 << axis)) {
                painter.line_segment([a, b], Stroke::new(1.5, t.form_success));
            }
        }
        if let Some(at) = corner(7) {
            super::model_ui::tag(&painter, rect, at + egui::vec2(4.0, -4.0), &s.name, t.form_success);
        }
    }
    let arrow = |from: [f64; 3], d: [f64; 3], colour: egui::Color32| {
        let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        if l > 0.0
            && let (Some(at), Some(tip)) = (to_screen(from), to_screen([0, 1, 2].map(|k| from[k] + d[k] / l * 20.0)))
        {
            painter.arrow(at, (tip - at).normalized() * 28.0, Stroke::new(2.0, colour));
        }
    };
    for f in &shake.forces {
        if let Some(at) = to_screen(f.point_mm) {
            marks += 1;
            painter.circle_filled(at, 4.0, t.warning);
            arrow(f.point_mm, f.direction, t.warning);
            super::model_ui::tag(&painter, rect, at + egui::vec2(8.0, -8.0), &f.name, t.warning);
        }
    }
    for p in &shake.probes {
        if let Some(at) = to_screen(p.point_mm) {
            marks += 1;
            painter.circle_stroke(at, 6.0, Stroke::new(2.5, t.accent));
            if let Some(d) = p.direction {
                arrow(p.point_mm, d, t.accent);
            }
            super::model_ui::tag(&painter, rect, at + egui::vec2(8.0, 8.0), &p.name, t.accent);
        }
    }
    if let Some((id, run, Ok(read))) = &state.vibration_ui.result
        && *id == study.id
        && study.runs.last().is_some_and(|r| r.id == *run)
        && let Some(mode) = read.result.modes.get(state.vibration_ui.mode)
        && let Some(at) = mode.max_motion_at_mm.and_then(to_screen)
    {
        painter.circle_stroke(at, 9.0, Stroke::new(2.5, t.error));
        super::model_ui::tag(&painter, rect, at + egui::vec2(10.0, -10.0), &hertz(mode.frequency_hz), t.error);
    }
    crate::scenario::publish_count("multiphysics:shake_marks", marks as f64);
}
