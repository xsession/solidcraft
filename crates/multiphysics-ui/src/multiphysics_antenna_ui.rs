//! An antenna study of the loaded model: its band, what each body is made of for radio waves,
//! its ports and field probes placed in the design's 3-D view, and what a run found: the
//! reflection and transmission over the band, gain and efficiency, the heat in each body and the
//! field strength at a distance.
//!
//! The field maps (`antenna.vti`) are fields like any other run's, so Cut Plots and Surface
//! Plots draw them over the model. Every change here is a `multiphysics.antenna.*` command.
use egui::{RichText, Stroke};
use serde_json::{Value, json};
use solidcraft_engine::multiphysics::Study;
use solidcraft_engine::multiphysics::antenna::{AntennaResult, ModelAntenna, RadioMaterial};
use solidcraft_theme::Tokens;

use super::{State, command, tr};
use crate::SolveApp;

/// What the antenna panels remember between frames.
#[derive(Default)]
pub(super) struct AntennaUi {
    /// The settings as typed, for the study they were typed for: start and stop (GHz), the
    /// source's power (W), the field frequencies (GHz).
    settings: Option<(String, [String; 4])>,
    /// The new port's name, two points and resistance, as typed.
    name: String,
    from: [String; 3],
    to: [String; 3],
    resistance: String,
    /// A lumped part's value, as typed: `50`, `3.3nH`, `1pF`.
    value: String,
    /// The body whose material is being set, its permittivity and loss tangent, as typed.
    body: String,
    permittivity: String,
    loss: String,
    /// The last `multiphysics.antenna.result` reply, for the study and run it was read for.
    result: Option<(String, String, Result<AntennaResult, String>)>,
}

/// The study's radio setup, when it is an antenna study of the model.
pub(super) fn antenna(study: &Study) -> Option<&ModelAntenna> {
    study.model.as_ref().and_then(|link| link.antenna.as_ref())
}

fn base(study: &Study) -> Value {
    json!({"id": study.id, "expected_revision": study.revision})
}

fn number(text: &str) -> Option<f64> {
    text.trim().parse::<f64>().ok().filter(|v| v.is_finite())
}

/// A lumped part's value with its unit: ohm when there is none, H or F otherwise.
fn part_value(text: &str) -> Option<(&'static str, f64)> {
    let text = text.trim();
    let (key, rest) = if let Some(rest) = text.strip_suffix('H') {
        ("inductance_h", rest)
    } else if let Some(rest) = text.strip_suffix('F') {
        ("capacitance_f", rest)
    } else {
        ("resistance_ohm", text.trim_end_matches('Ω'))
    };
    let rest = rest.trim();
    let (digits, scale) = match rest.chars().last()? {
        'f' => (&rest[..rest.len() - 1], 1e-15),
        'p' => (&rest[..rest.len() - 1], 1e-12),
        'n' => (&rest[..rest.len() - 1], 1e-9),
        'u' => (&rest[..rest.len() - 1], 1e-6),
        'k' => (&rest[..rest.len() - 1], 1e3),
        _ => (rest, 1.0),
    };
    number(digits).filter(|v| *v > 0.0).map(|v| (key, v * scale))
}

/// What a lumped part is, in the units its values are read in.
fn part_label(part: &solidcraft_engine::multiphysics::antenna::ModelLumped) -> String {
    let values = [(part.resistance_ohm, 1.0, "Ω"), (part.inductance_h, 1e9, "nH"), (part.capacitance_f, 1e12, "pF")];
    let list: Vec<String> = values.iter().filter_map(|(v, k, unit)| v.map(|v| format!("{} {unit}", (v * k * 1e4).round() / 1e4))).collect();
    list.join(if part.parallel { " ∥ " } else { " + " })
}

fn point(text: &[String; 3]) -> Option<[f64; 3]> {
    match text.each_ref().map(|v| number(v)) {
        [Some(x), Some(y), Some(z)] => Some([x, y, z]),
        _ => None,
    }
}

/// The first point picked on the model, mm.
fn picked_point(app: &SolveApp) -> Option<[f64; 3]> {
    app.session.selection.iter().find_map(|sel| match sel {
        solidcraft_engine::Sel::Face { point, .. } => Some([point.x, point.y, point.z]),
        _ => None,
    })
}

fn material_label(material: Option<&RadioMaterial>) -> String {
    match material {
        None => tr("multiphysics.antenna_copper").to_string(),
        Some(RadioMaterial::Conductor { conductivity_s_per_m }) => {
            format!("{} · {:.1} MS/m", tr("multiphysics.antenna_metal"), conductivity_s_per_m / 1e6)
        }
        Some(RadioMaterial::Dielectric { relative_permittivity, loss_tangent, .. }) => {
            format!("{} · εr {relative_permittivity} · tan δ {loss_tangent}", tr("multiphysics.antenna_dielectric"))
        }
    }
}

/// The setup: the band, the bodies' materials, the ports and the probes.
pub(super) fn setup_panel(app: &mut SolveApp, state: &mut State, study: &Study, ui: &mut egui::Ui) {
    let t = Tokens::get();
    let Some(radio) = antenna(study).cloned() else { return };
    ui.label(RichText::new(tr("multiphysics.antenna_hint")).small().color(t.text_dim));
    let mut typed = match &state.antenna_ui.settings {
        Some((id, typed)) if *id == study.id => typed.clone(),
        _ => [
            (radio.start_hz / 1e9).to_string(),
            (radio.stop_hz / 1e9).to_string(),
            radio.power_w.to_string(),
            radio.field_hz.iter().map(|f| (f / 1e9).to_string()).collect::<Vec<_>>().join(" "),
        ],
    };
    let mut apply = false;
    for (index, (key, handle)) in [
        ("multiphysics.antenna_start", "multiphysics:antenna_start"),
        ("multiphysics.antenna_stop", "multiphysics:antenna_stop"),
        ("multiphysics.antenna_power", "multiphysics:antenna_power"),
        ("multiphysics.antenna_field_frequencies", "multiphysics:antenna_fields"),
    ]
    .into_iter()
    .enumerate()
    {
        crate::ui_kit::row(ui, tr(key), |ui| {
            let response = ui.add(egui::TextEdit::singleline(&mut typed[index]).desired_width(80.0));
            crate::scenario::publish_target(handle, response.rect);
            if index == 3 {
                let button = crate::ui_kit::button(ui, tr("multiphysics.model_apply"), crate::ui_kit::Button::Small);
                crate::scenario::publish_target("multiphysics:antenna_apply", button.rect);
                apply = button.clicked();
            }
        });
    }
    state.antenna_ui.settings = Some((study.id.clone(), typed.clone()));
    if apply {
        let mut params = base(study);
        for (key, text, scale) in [("start_hz", &typed[0], 1e9), ("stop_hz", &typed[1], 1e9), ("power_w", &typed[2], 1.0)] {
            if let Some(v) = number(text) {
                params[key] = json!(v * scale);
            }
        }
        let fields: Vec<f64> = typed[3].split([' ', ';']).filter_map(number).map(|v| v * 1e9).collect();
        params["field_hz"] = json!(fields);
        if command(app, state, "multiphysics.antenna.set", params).is_some() {
            state.antenna_ui.settings = None;
        }
        return;
    }
    ui.separator();
    materials(app, state, study, &radio, ui);
    ui.separator();
    // What is placed now.
    ui.strong(tr("multiphysics.antenna_ports"));
    let mut remove: Option<(&str, String)> = None;
    for port in &radio.ports {
        ui.horizontal(|ui| {
            let ends = if port.excited { "" } else { " · –" };
            ui.label(format!("{} · {} Ω{ends}", port.name, port.resistance_ohm));
            if crate::ui_kit::button(ui, tr("multiphysics.antenna_remove"), crate::ui_kit::Button::Small).clicked() {
                remove = Some(("multiphysics.antenna.port", port.name.clone()));
            }
        });
    }
    for part in &radio.lumped {
        ui.horizontal(|ui| {
            ui.label(format!("{} · {}", part.name, part_label(part)));
            if crate::ui_kit::button(ui, tr("multiphysics.antenna_remove"), crate::ui_kit::Button::Small).clicked() {
                remove = Some(("multiphysics.antenna.lumped", part.name.clone()));
            }
        });
    }
    for probe in &radio.probes {
        ui.horizontal(|ui| {
            let [x, y, z] = probe.point_mm;
            ui.label(format!("{} · {x:.1}, {y:.1}, {z:.1} mm", probe.name));
            if crate::ui_kit::button(ui, tr("multiphysics.antenna_remove"), crate::ui_kit::Button::Small).clicked() {
                remove = Some(("multiphysics.antenna.probe", probe.name.clone()));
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
    place(app, state, study, ui);
}

/// Each body with its material, and the fields that change one.
fn materials(app: &mut SolveApp, state: &mut State, study: &Study, radio: &ModelAntenna, ui: &mut egui::Ui) {
    ui.strong(tr("multiphysics.antenna_materials"));
    let names: Vec<String> = match study.model.as_ref() {
        Some(link) if !link.bodies.is_empty() => link.bodies.clone(),
        _ => app.session.world_state().map(|s| s.bodies.iter().map(|b| b.name.clone()).collect()).unwrap_or_default(),
    };
    let ui_state = &mut state.antenna_ui;
    egui::ScrollArea::vertical().id_salt("multiphysics:antenna_bodies").max_height(160.0).show(ui, |ui| {
        for name in &names {
            let label = format!("{name} · {}", material_label(radio.materials.get(name)));
            if ui.selectable_label(ui_state.body == *name, label).clicked() {
                ui_state.body = name.clone();
            }
        }
    });
    if !names.contains(&ui_state.body) {
        return;
    }
    crate::ui_kit::row(ui, tr("multiphysics.antenna_permittivity"), |ui| {
        let response = ui.add(egui::TextEdit::singleline(&mut ui_state.permittivity).hint_text("4.4").desired_width(56.0));
        crate::scenario::publish_target("multiphysics:antenna_permittivity", response.rect);
        ui.label("tan δ");
        ui.add(egui::TextEdit::singleline(&mut ui_state.loss).hint_text("0.02").desired_width(56.0));
    });
    let mut wanted: Option<Option<Value>> = None;
    ui.horizontal(|ui| {
        if super::button(ui, "multiphysics.antenna_make_dielectric", "multiphysics:antenna_dielectric", true).clicked() {
            wanted = Some(Some(json!({
                "kind": "dielectric",
                "relative_permittivity": number(&ui_state.permittivity).unwrap_or(4.4),
                "loss_tangent": number(&ui_state.loss).unwrap_or(0.02),
            })));
        }
        if super::button(ui, "multiphysics.antenna_make_copper", "multiphysics:antenna_copper", true).clicked() {
            wanted = Some(None);
        }
    });
    if let Some(material) = wanted {
        let mut params = base(study);
        params["bodies"] = json!([state.antenna_ui.body]);
        if let Some(material) = material {
            params["material"] = material;
        }
        command(app, state, "multiphysics.antenna.material", params);
    }
}

/// A new port or probe, at picked or typed points.
fn place(app: &mut SolveApp, state: &mut State, study: &Study, ui: &mut egui::Ui) {
    let picked = picked_point(app);
    let ui_state = &mut state.antenna_ui;
    ui.strong(tr("multiphysics.antenna_place"));
    crate::ui_kit::row(ui, tr("multiphysics.antenna_name"), |ui| {
        let response = ui.add(egui::TextEdit::singleline(&mut ui_state.name).desired_width(120.0));
        crate::scenario::publish_target("multiphysics:antenna_name", response.rect);
    });
    for (key, handle, values) in [
        ("multiphysics.antenna_from", "multiphysics:antenna_from", &mut ui_state.from),
        ("multiphysics.antenna_to", "multiphysics:antenna_to", &mut ui_state.to),
    ] {
        crate::ui_kit::row(ui, tr(key), |ui| {
            for (axis, value) in values.iter_mut().enumerate() {
                let response = ui.add(egui::TextEdit::singleline(value).desired_width(48.0));
                crate::scenario::publish_target(&format!("{handle}_{axis}"), response.rect);
            }
            if let Some(at) = picked
                && crate::ui_kit::button(ui, tr("multiphysics.antenna_use_pick"), crate::ui_kit::Button::Small).clicked()
            {
                *values = at.map(|v| format!("{v:.3}"));
            }
        });
    }
    crate::ui_kit::row(ui, tr("multiphysics.antenna_resistance"), |ui| {
        ui.add(egui::TextEdit::singleline(&mut ui_state.resistance).hint_text("50").desired_width(56.0));
    });
    crate::ui_kit::row(ui, tr("multiphysics.antenna_part_value"), |ui| {
        let response = ui.add(egui::TextEdit::singleline(&mut ui_state.value).hint_text("50, 3.3nH, 1pF").desired_width(90.0));
        crate::scenario::publish_target("multiphysics:antenna_part_value", response.rect);
    });
    let part_of = part_value(&ui_state.value);
    let (from, to) = (point(&ui_state.from), point(&ui_state.to));
    let name = ui_state.name.trim().to_string();
    let resistance = number(&ui_state.resistance).unwrap_or(50.0);
    let (mut port, mut probe, mut part) = (false, false, false);
    let ends = !name.is_empty() && from.is_some() && to.is_some();
    ui.horizontal(|ui| {
        port = super::button(ui, "multiphysics.antenna_add_port", "multiphysics:antenna_add_port", ends).clicked();
        part = super::button(ui, "multiphysics.antenna_add_part", "multiphysics:antenna_add_part", ends && part_of.is_some()).clicked();
        probe =
            super::button(ui, "multiphysics.antenna_add_probe", "multiphysics:antenna_add_probe", !name.is_empty() && from.is_some()).clicked();
    });
    let mut params = base(study);
    params["name"] = json!(name);
    let id = if port {
        params["from_mm"] = json!(from);
        params["to_mm"] = json!(to);
        params["resistance_ohm"] = json!(resistance);
        "multiphysics.antenna.port"
    } else if part {
        params["from_mm"] = json!(from);
        params["to_mm"] = json!(to);
        if let Some((key, value)) = part_of {
            params[key] = json!(value);
        }
        "multiphysics.antenna.lumped"
    } else if probe {
        params["point_mm"] = json!(from);
        "multiphysics.antenna.probe"
    } else {
        return;
    };
    if command(app, state, id, params).is_some() {
        state.antenna_ui.name.clear();
    }
}

/// The latest run's result, read once per run.
fn result<'a>(app: &mut SolveApp, state: &'a mut State, study: &Study) -> Option<&'a Result<AntennaResult, String>> {
    let run = study.runs.last()?.id.clone();
    let fresh = !matches!(&state.antenna_ui.result, Some((id, r, _)) if *id == study.id && *r == run);
    if fresh {
        let reply = app
            .run("multiphysics.antenna.result", json!({"id": study.id, "run_id": run}))
            .and_then(|reply| serde_json::from_value::<AntennaResult>(reply["result"].clone()).map_err(|e| e.to_string()));
        state.antenna_ui.result = Some((study.id.clone(), run, reply));
    }
    state.antenna_ui.result.as_ref().map(|(_, _, reply)| reply)
}

/// What the run found.
pub(super) fn results_panel(app: &mut SolveApp, state: &mut State, study: &Study, ui: &mut egui::Ui) {
    let t = Tokens::get();
    let reply = match result(app, state, study) {
        None => {
            ui.label(RichText::new(tr("multiphysics.antenna_no_run")).color(t.text_dim));
            return;
        }
        Some(Err(error)) => {
            ui.colored_label(t.error, error.as_str());
            return;
        }
        Some(Ok(result)) => result.clone(),
    };
    ui.label(solidcraft_ui_text::format(
        "multiphysics.antenna_best",
        &[("ghz", &format!("{:.4}", reply.best_match.frequency_hz / 1e9)), ("db", &format!("{:.1}", reply.best_match.s11_db))],
    ));
    // Reflection at the first port, and what arrives at the second.
    let curve = |name: &str| -> Vec<Option<(f64, f64)>> {
        reply.frequency_hz.iter().zip(reply.db(name)).map(|(f, l)| Some((f / 1e9, l.max(-60.0)))).collect()
    };
    let mut series = vec![(t.accent, curve("s11"))];
    if reply.s.contains_key("s21") {
        series.push((t.form_success, curve("s21")));
    }
    super::plot_series(ui, &series);
    ui.label(RichText::new(tr("multiphysics.antenna_axes")).small().color(t.text_dim));
    for field in &reply.fields {
        ui.separator();
        ui.strong(format!("{:.4} GHz", field.frequency_hz / 1e9));
        egui::Grid::new(format!("multiphysics:antenna_field_{}", field.frequency_hz)).striped(true).show(ui, |ui| {
            ui.style_mut().wrap_mode = Some(egui::TextWrapMode::Extend);
            for (key, value) in [
                ("multiphysics.antenna_gain", format!("{:.2} dBi", field.gain_dbi)),
                ("multiphysics.antenna_directivity", format!("{:.2} dBi", field.directivity_dbi)),
                ("multiphysics.antenna_efficiency", format!("{:.1} %", 100.0 * field.efficiency)),
                ("multiphysics.antenna_beam", format!("θ {:.0}° · φ {:.0}°", field.peak_theta_deg, field.peak_phi_deg)),
                ("multiphysics.antenna_accepted", format!("{:.3} W", field.accepted_w)),
                ("multiphysics.antenna_balance", format!("{:.3}", field.balance)),
            ] {
                ui.label(tr(key));
                ui.label(value);
                ui.end_row();
            }
        });
        let mut heat: Vec<(&String, &f64)> = field.heat_w.iter().filter(|(_, w)| **w > 0.0).collect();
        heat.sort_by(|a, b| b.1.total_cmp(a.1));
        if !heat.is_empty() {
            ui.label(RichText::new(tr("multiphysics.antenna_heat")).small().color(t.text_dim));
            for (body, w) in heat.into_iter().take(8) {
                ui.label(format!("{body} · {:.2} mW", 1000.0 * w));
            }
        }
    }
    if !reply.emission.points.is_empty() {
        ui.separator();
        ui.strong(solidcraft_ui_text::format("multiphysics.antenna_emission", &[("m", &reply.emission.distance_m.to_string())]));
        let level = |v: f64| 20.0 * cad_geom::det::DetMath::det_log10(v.max(1e-9) * 1e6);
        let points = reply.emission.points.iter().map(|p| Some((p.frequency_hz / 1e9, level(p.field_v_per_m)))).collect();
        super::plot_series(ui, &[(t.warning, points)]);
        ui.label(RichText::new(tr("multiphysics.antenna_emission_axes")).small().color(t.text_dim));
    }
    for note in &reply.notes {
        ui.label(RichText::new(note).small().color(t.warning));
    }
    ui.label(RichText::new(tr("multiphysics.antenna_map_hint")).small().color(t.text_dim));
}

/// Ports, lumped parts and probes drawn over the model.
pub(super) fn overlay(app: &mut SolveApp, _state: &mut State, study: &Study, ui: &egui::Ui, rect: egui::Rect) {
    let Some(radio) = antenna(study).cloned() else { return };
    let t = Tokens::get();
    let proj = crate::viewport::projection(app, rect);
    let painter = ui.painter_at(rect);
    let to_screen = |p: [f64; 3]| proj.to_screen(solidcraft_engine::kernel::api::record::Vec3::new(p[0], p[1], p[2]));
    for port in &radio.ports {
        if let (Some(from), Some(to)) = (to_screen(port.from_mm), to_screen(port.to_mm)) {
            painter.line_segment([from, to], Stroke::new(3.0, t.warning));
            painter.circle_filled(to, 5.0, t.warning);
            super::model_ui::tag(&painter, rect, to + egui::vec2(8.0, -8.0), &port.name, t.warning);
        }
    }
    for part in &radio.lumped {
        if let (Some(from), Some(to)) = (to_screen(part.from_mm), to_screen(part.to_mm)) {
            painter.line_segment([from, to], Stroke::new(3.0, t.accent));
            super::model_ui::tag(&painter, rect, to + egui::vec2(8.0, -8.0), &part.name, t.accent);
        }
    }
    for probe in &radio.probes {
        if let Some(at) = to_screen(probe.point_mm) {
            painter.circle_filled(at, 5.0, t.accent);
            super::model_ui::tag(&painter, rect, at + egui::vec2(8.0, -8.0), &probe.name, t.accent);
        }
    }
    crate::scenario::publish_count("multiphysics:antenna_marks", (radio.ports.len() + radio.lumped.len() + radio.probes.len()) as f64);
}

#[cfg(test)]
mod tests {
    use super::part_value;

    #[test]
    fn a_part_value_reads_its_unit_and_prefix() {
        let close = |text: &str, key: &str, value: f64| part_value(text).is_some_and(|(k, v)| k == key && (v / value - 1.0).abs() < 1e-9);
        assert!(close("50", "resistance_ohm", 50.0) && close("4.7k", "resistance_ohm", 4700.0) && close("50 Ω", "resistance_ohm", 50.0));
        assert!(close("3.3nH", "inductance_h", 3.3e-9) && close(" 1 pF ", "capacitance_f", 1e-12));
        assert!(part_value("").is_none() && part_value("nH").is_none() && part_value("-3").is_none() && part_value("0").is_none());
    }
}
