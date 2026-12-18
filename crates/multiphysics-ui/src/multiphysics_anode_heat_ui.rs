//! A study of the heat in an X-ray tube's anode: the disc and its layers, the focal spot, the
//! housing and the exposures as a form, and what the run found: the focal spot's, the anode's and
//! the housing's temperature over time, the rating chart and the disc's cross-section.
//! Every change here is a `multiphysics.xray_anode.*` command.
use egui::{Color32, RichText};
use serde_json::json;
use solidcraft_engine::multiphysics::Study;
use solidcraft_engine::multiphysics::anode_heat::{AnodeResult, Exposure, Housing, Layer, Material, Section, Setup, is_anode_heat};
use solidcraft_engine::multiphysics::results::ColorMap;
use solidcraft_theme::Tokens;

use super::form::{Field, Form, Kind, Places, field, free_name, picker, results, text_of, under};
use super::{State, command, tr};
use crate::SolveApp;

const MM: f64 = 1000.0;

const ANODE: &[Field] = &[
    field("multiphysics.anode_diameter", "/anode/diameter_m", MM, Kind::Number),
    field("multiphysics.anode_bore", "/anode/bore_diameter_m", MM, Kind::Number),
    field("multiphysics.anode_track", "/anode/track_diameter_m", MM, Kind::Number),
    field("multiphysics.anode_rotation", "/anode/rotation_hz", 1.0, Kind::Number),
    field("multiphysics.anode_angle", "/anode/angle_deg", 1.0, Kind::Number),
    field("multiphysics.anode_spot_width", "/focal_spot_m/0", MM, Kind::Number),
    field("multiphysics.anode_spot_length", "/focal_spot_m/1", MM, Kind::Number),
];
const SURFACES: &[Field] = &[
    field("multiphysics.anode_emissivity_top", "/anode/emissivity_top", 1.0, Kind::Optional),
    field("multiphysics.anode_emissivity_bottom", "/anode/emissivity_bottom", 1.0, Kind::Optional),
    field("multiphysics.anode_emissivity_rim", "/anode/emissivity_rim", 1.0, Kind::Optional),
    field("multiphysics.anode_start", "/anode/start_c", 1.0, Kind::Optional),
];
const HOUSING: &[Field] = &[
    field("multiphysics.anode_housing_capacity", "/housing/heat_capacity_j_per_k", 1e-3, Kind::Number),
    field("multiphysics.anode_housing_cooling", "/housing/cooling_w_per_k", 1.0, Kind::Number),
    field("multiphysics.anode_bearing", "/housing/bearing_w_per_k", 1.0, Kind::Number),
];
const LIMITS: &[Field] = &[
    field("multiphysics.anode_room", "/ambient_c", 1.0, Kind::Optional),
    field("multiphysics.anode_limit_track", "/limits/track_c", 1.0, Kind::Optional),
    field("multiphysics.anode_limit_anode", "/limits/anode_c", 1.0, Kind::Optional),
    field("multiphysics.anode_limit_housing", "/limits/housing_c", 1.0, Kind::Optional),
];
/// Within one exposure.
const EXPOSURE: &[Field] = &[
    field("multiphysics.corrosion_name", "/name", 1.0, Kind::Text),
    field("multiphysics.anode_kv", "/kv", 1.0, Kind::Number),
    field("multiphysics.anode_ma", "/ma", 1.0, Kind::Number),
    field("multiphysics.anode_seconds", "/seconds", 1.0, Kind::Number),
    field("multiphysics.anode_pause", "/pause_s", 1.0, Kind::Number),
];
const PROTOCOL: &[Field] = &[
    field("multiphysics.anode_repeats", "/repeats", 1.0, Kind::Count),
    field("multiphysics.anode_cooldown", "/cooldown_s", 1.0, Kind::Number),
    field("multiphysics.anode_backscatter", "/backscatter_part", 1.0, Kind::Number),
];

#[derive(Default)]
pub(super) struct AnodeHeatUi {
    /// The form and the layers' text, for the study and revision they were filled from.
    form: Option<(String, u64, Form, String)>,
    exposure: usize,
    /// The last result, for the study and run it was read for.
    result: Option<(String, String, Result<AnodeResult, String>)>,
}

pub(super) fn is_anode(study: &Study) -> bool {
    is_anode_heat(&study.case)
}

fn places(setup: &Setup) -> Places {
    let mut out = under("", ANODE);
    out.extend(under("", SURFACES));
    if setup.housing.is_some() {
        out.extend(under("", HOUSING));
    }
    out.extend(under("", LIMITS));
    out.extend((0..setup.exposures.len()).flat_map(|i| under(&format!("/exposures/{i}"), EXPOSURE)));
    out.extend(under("", PROTOCOL));
    out
}

/// Layers as typed, from the side the electrons hit: `tungsten 1.5; molybdenum 12; graphite 30`
/// is the material and its thickness in mm.
fn layers_text(layers: &[Layer]) -> String {
    layers.iter().map(|l| format!("{} {}", l.material.id(), text_of(l.thickness_m * MM))).collect::<Vec<_>>().join("; ")
}

/// Reads layers as typed; a layer that keeps its place and material keeps its own properties.
fn layers_of(text: &str, before: &[Layer]) -> Result<Vec<Layer>, String> {
    let wrong = |part: &str| solidcraft_ui_text::format("multiphysics.corrosion_bad_layer", &[("layer", part.trim())]);
    let mut out = Vec::new();
    for (i, part) in text.split(';').filter(|p| !p.trim().is_empty()).enumerate() {
        let mut words = part.split_whitespace();
        let name = words.next().unwrap_or_default().to_lowercase();
        let material = Material::ALL.into_iter().find(|m| m.id() == name).ok_or_else(|| wrong(part))?;
        let thickness = words.next().and_then(|w| w.parse::<f64>().ok()).filter(|t| t.is_finite()).ok_or_else(|| wrong(part))?;
        if words.next().is_some() {
            return Err(wrong(part));
        }
        let kept = before.get(i).filter(|l| l.material == material);
        out.push(Layer {
            material,
            thickness_m: thickness / MM,
            conductivity_w_per_m_k: kept.and_then(|l| l.conductivity_w_per_m_k),
            density_kg_per_m3: kept.and_then(|l| l.density_kg_per_m3),
            specific_heat_j_per_kg_k: kept.and_then(|l| l.specific_heat_j_per_kg_k),
        });
    }
    Ok(out)
}

/// The study's settings with what was changed in the form.
fn typed(setup: &Setup, form: &Form, layers: &str) -> Result<Setup, String> {
    let mut json = serde_json::to_value(setup).map_err(|e| e.to_string())?;
    form.onto(&mut json, &places(setup))?;
    let mut new: Setup = serde_json::from_value(json).map_err(|e| e.to_string())?;
    // Digits the text does not show stay when nothing was typed.
    if layers != layers_text(&new.anode.layers) {
        new.anode.layers = layers_of(layers, &new.anode.layers)?;
    }
    Ok(new)
}

fn new_exposure(setup: &Setup) -> Exposure {
    let mut e = setup.exposures.last().cloned().unwrap_or(Exposure { name: String::new(), kv: 120.0, ma: 100.0, seconds: 1.0, pause_s: 10.0 });
    e.name = free_name("Exposure", |n| setup.exposures.iter().any(|o| o.name == n));
    e
}

fn new_housing() -> Housing {
    Housing { heat_capacity_j_per_k: 40_000.0, cooling_w_per_k: 100.0, bearing_w_per_k: 0.0, start_c: None }
}

/// The study's settings as a form.
pub(super) fn setup_panel(app: &mut SolveApp, state: &mut State, study: &Study, ui: &mut egui::Ui) {
    let t = Tokens::get();
    let hint = |ui: &mut egui::Ui, key: &'static str| ui.label(RichText::new(tr(key)).small().color(t.text_dim));
    hint(ui, "multiphysics.anode_hint");
    let setup = match Setup::of(&study.case) {
        Ok(setup) => setup,
        Err(error) => {
            ui.colored_label(t.error, error.to_string());
            return;
        }
    };
    let filled = || {
        let json = serde_json::to_value(&setup).unwrap_or_default();
        (Form::of(&json, &places(&setup)), layers_text(&setup.anode.layers))
    };
    let own = &mut state.anode_heat_ui;
    if !matches!(&own.form, Some((id, revision, ..)) if *id == study.id && *revision == study.revision) {
        let (form, layers) = filled();
        own.form = Some((study.id.clone(), study.revision, form, layers));
    }
    own.exposure = own.exposure.min(setup.exposures.len().saturating_sub(1));
    let exposure = own.exposure;
    let Some((_, _, form, layers)) = &mut own.form else { return };
    // What a click changes at once, besides the form's Apply.
    let mut at_once: Option<Setup> = None;
    let change = |edit: &dyn Fn(&mut Setup)| {
        let mut new = setup.clone();
        edit(&mut new);
        Some(new)
    };

    ui.strong(tr("multiphysics.anode_anode"));
    form.show(ui, "anode_field", &under("", ANODE));
    hint(ui, "multiphysics.anode_fixed_hint");
    ui.label(tr("multiphysics.anode_layers"));
    let response = ui.add(egui::TextEdit::singleline(layers).desired_width(f32::INFINITY));
    crate::scenario::publish_target("multiphysics:anode_layers", response.rect);
    let materials = Material::ALL.map(Material::id).join(", ");
    ui.label(RichText::new(solidcraft_ui_text::format("multiphysics.anode_layers_hint", &[("materials", &materials)])).small().color(t.text_dim));
    form.show(ui, "anode_field", &under("", SURFACES));
    ui.separator();
    ui.strong(tr("multiphysics.anode_housing"));
    if setup.housing.is_some() {
        form.show(ui, "anode_field", &under("", HOUSING));
        if super::button(ui, "multiphysics.anode_no_housing", "multiphysics:anode_no_housing", true).clicked() {
            at_once = change(&|s| s.housing = None);
        }
    } else {
        hint(ui, "multiphysics.anode_no_housing_hint");
        if super::button(ui, "multiphysics.anode_add_housing", "multiphysics:anode_add_housing", true).clicked() {
            at_once = change(&|s| s.housing = Some(new_housing()));
        }
    }
    ui.separator();
    ui.strong(tr("multiphysics.anode_limits"));
    form.show(ui, "anode_field", &under("", LIMITS));
    hint(ui, "multiphysics.anode_limits_hint");
    ui.separator();
    ui.strong(tr("multiphysics.anode_exposures"));
    let picked = picker(ui, "anode", "exposure", exposure, setup.exposures.iter().map(|e| e.name.as_str()));
    form.show(ui, "anode_field", &under(&format!("/exposures/{exposure}"), EXPOSURE));
    form.show(ui, "anode_field", &under("", PROTOCOL));
    hint(ui, "multiphysics.anode_exposures_hint");
    if picked.add {
        at_once = change(&|s| s.exposures.push(new_exposure(s)));
    } else if picked.remove {
        at_once = change(&|s| drop(s.exposures.remove(exposure)));
    }
    let (form, layers) = (form.clone(), layers.clone());
    let changed = (form.clone(), layers.clone()) != filled();
    state.anode_heat_ui.exposure = if picked.add { setup.exposures.len() } else { picked.at };
    let new = if super::button(ui, "multiphysics.model_apply", "multiphysics:anode_apply", changed).clicked() {
        typed(&setup, &form, &layers).map(Some)
    } else {
        Ok(at_once)
    };
    match new {
        Ok(Some(new)) => {
            let params = json!({"id": study.id, "expected_revision": study.revision, "setup": new});
            command(app, state, "multiphysics.xray_anode.set", params);
        }
        Ok(None) => {}
        Err(error) => state.error = Some(error),
    }
}

/// The latest run's result, read once per run.
fn result<'a>(app: &mut SolveApp, state: &'a mut State, study: &Study) -> Option<&'a AnodeHeatUi> {
    let run = study.runs.last()?.id.clone();
    let own = &mut state.anode_heat_ui;
    if !matches!(&own.result, Some((id, r, _)) if *id == study.id && *r == run) {
        let reply = app
            .run("multiphysics.xray_anode.result", json!({"id": study.id, "run_id": run}))
            .and_then(|reply| serde_json::from_value::<AnodeResult>(reply["result"].clone()).map_err(|e: serde_json::Error| e.to_string()));
        own.result = Some((study.id.clone(), run, reply));
    }
    Some(own)
}

/// Seconds as a person says them.
fn seconds(s: f64) -> String {
    match s {
        s if s >= 7200.0 => format!("{:.1} h", s / 3600.0),
        s if s >= 120.0 => format!("{:.1} min", s / 60.0),
        s if s >= 1.0 => format!("{s:.1} s"),
        s if s >= 1e-3 => format!("{:.1} ms", s * 1e3),
        _ => format!("{:.1} µs", s * 1e6),
    }
}

/// Heat with a unit that keeps it readable.
fn joules(j: f64) -> String {
    if j.abs() >= 1e6 { format!("{:.2} MJ", j / 1e6) } else { format!("{:.1} kJ", j / 1e3) }
}

/// A temperature beside its limit.
fn against(value: f64, limit: f64) -> String {
    solidcraft_ui_text::format("multiphysics.anode_of_limit", &[("value", &format!("{value:.0}")), ("limit", &format!("{limit:.0}"))])
}

/// The name of a limit as the report gives it.
fn limit_name(limit: &str) -> &'static str {
    match limit {
        "track" => "multiphysics.anode_focal",
        "anode" => "multiphysics.anode_mean",
        _ => "multiphysics.anode_housing",
    }
}

/// The cells of the cross-section and their colours, in `rect`: the axis left, the heated face up.
fn section_cells(section: &Section, rect: egui::Rect) -> Vec<(egui::Rect, Color32)> {
    let (Some(r0), Some(r1), Some(z1)) = (section.r_m.first(), section.r_m.last(), section.z_m.last()) else { return Vec::new() };
    let values = section.temperature_c.iter().flatten().copied();
    let (low, high) = values.fold((f64::MAX, f64::MIN), |(low, high), v| (low.min(v), high.max(v)));
    if !(r1 > r0 && *z1 > 0.0 && high >= low) {
        return Vec::new();
    }
    let x = |r: f64| rect.left() + ((r - r0) / (r1 - r0)) as f32 * rect.width();
    let y = |z: f64| rect.top() + (z / z1) as f32 * rect.height();
    let mut out = Vec::new();
    for (row, depth) in section.temperature_c.iter().zip(section.z_m.windows(2)) {
        for (value, across) in row.iter().zip(section.r_m.windows(2)) {
            let part = if high > low { (value - low) / (high - low) } else { 0.0 };
            let [r, g, b] = ColorMap::Turbo.color(part);
            let cell = egui::Rect::from_min_max(egui::pos2(x(across[0]), y(depth[0])), egui::pos2(x(across[1]), y(depth[1])));
            out.push((cell, Color32::from_rgb(r, g, b)));
        }
    }
    out
}

/// What the run found.
pub(super) fn results_panel(app: &mut SolveApp, state: &mut State, study: &Study, ui: &mut egui::Ui) {
    let t = Tokens::get();
    let Some(own) = result(app, state, study) else {
        ui.label(RichText::new(tr("multiphysics.corrosion_no_run")).color(t.text_dim));
        return;
    };
    let r = match &own.result {
        Some((_, _, Ok(r))) => r,
        Some((_, _, Err(error))) => {
            ui.colored_label(t.error, error.as_str());
            return;
        }
        None => return,
    };
    let caption = |ui: &mut egui::Ui, text: &str| ui.label(RichText::new(text).small().color(t.text_dim));
    let line = |values: &[f64], unit: f64| r.times_s.iter().zip(values).map(|(s, v)| Some((*s, v * unit))).collect::<Vec<_>>();
    for p in &r.passed {
        let text = solidcraft_ui_text::format(
            "multiphysics.anode_passed",
            &[("what", tr(limit_name(&p.limit))), ("time", &seconds(p.at_s)), ("exposure", &p.exposure), ("repeat", &p.repeat.to_string())],
        );
        ui.colored_label(t.warning, text);
    }
    if r.passed.is_empty() {
        ui.label(tr("multiphysics.anode_within"));
    }
    let mut rows = vec![
        ("multiphysics.anode_focal", against(r.hottest_focal_c, r.limits.track_c)),
        ("multiphysics.anode_mean", against(r.hottest_anode_c, r.limits.anode_c)),
        ("multiphysics.anode_housing", against(r.hottest_housing_c, r.limits.housing_c)),
        ("multiphysics.anode_held", format!("{} · {:.0} %", joules(r.stored_peak_j), r.stored_peak_part * 100.0)),
        ("multiphysics.anode_capacity", format!("{} · {:.2} MHU", joules(r.heat_to_limit_j), r.heat_to_limit_hu / 1e6)),
    ];
    if r.dwell_s > 0.0 {
        rows.push(("multiphysics.anode_dwell", seconds(r.dwell_s)));
    }
    if let Some(half) = r.cooldown_half_s {
        rows.push(("multiphysics.anode_half", seconds(half)));
    }
    results(ui, "multiphysics:anode_summary", &rows);
    super::plot_series(ui, &[(t.error, line(&r.focal_c, 1.0)), (t.warning, line(&r.track_c, 1.0)), (t.accent, line(&r.anode_c, 1.0))]);
    caption(ui, tr("multiphysics.anode_temperature_axes"));
    super::plot_series(ui, &[(t.accent, line(&r.stored_j, 1e-3))]);
    caption(ui, tr("multiphysics.anode_held_axes"));
    ui.separator();
    ui.strong(tr("multiphysics.anode_exposures"));
    egui::Grid::new("multiphysics:anode_exposures").striped(true).show(ui, |ui| {
        for key in [
            "multiphysics.corrosion_name",
            "multiphysics.anode_power",
            "multiphysics.anode_flash",
            "multiphysics.anode_focal_peak",
            "multiphysics.anode_track_peak",
        ] {
            caption(ui, tr(key));
        }
        ui.end_row();
        for e in &r.exposures {
            // Names are the user's own: long ones wrap, but not to a column's least width.
            ui.vertical(|ui| {
                ui.set_width(100.0);
                ui.label(&e.name);
            });
            ui.label(format!("{:.1}", e.power_w / 1e3));
            ui.label(format!("{:.0}", e.flash_rise_k));
            ui.label(format!("{:.0}", e.focal_peak_c));
            ui.label(format!("{:.0}", e.track_peak_c));
            ui.end_row();
        }
    });
    if !r.rating.is_empty() {
        ui.separator();
        ui.strong(tr("multiphysics.anode_rating"));
        let chart: Vec<_> = r.rating.iter().map(|p| Some((p.seconds.log10(), p.power_w / 1e3))).collect();
        super::plot_series(ui, &[(t.accent, chart)]);
        caption(ui, tr("multiphysics.anode_rating_axes"));
        let rows: Vec<(String, String)> =
            r.rating.iter().map(|p| (seconds(p.seconds), format!("{:.1} kW · {}", p.power_w / 1e3, tr(limit_name(&p.limited_by))))).collect();
        egui::Grid::new("multiphysics:anode_rating").striped(true).show(ui, |ui| {
            ui.style_mut().wrap_mode = Some(egui::TextWrapMode::Extend);
            for (time, power) in &rows {
                ui.label(time);
                ui.label(power);
                ui.end_row();
            }
        });
    }
    ui.separator();
    ui.strong(tr("multiphysics.anode_section"));
    let width = ui.available_width().min(ui.clip_rect().right() - ui.next_widget_position().x).max(1.0);
    let (rect, _) = ui.allocate_exact_size(egui::vec2(width, 120.0), egui::Sense::hover());
    crate::scenario::publish_rect("multiphysics:anode_section", rect);
    ui.painter().rect_filled(rect, t.control_radius, t.control_fill);
    let cells = section_cells(&r.section, rect.shrink(t.space_4));
    for (cell, colour) in &cells {
        ui.painter().rect_filled(*cell, 0.0, *colour);
    }
    let values = r.section.temperature_c.iter().flatten().copied();
    let (low, high) = values.fold((f64::MAX, f64::MIN), |(low, high), v| (low.min(v), high.max(v)));
    if !cells.is_empty() {
        let text = solidcraft_ui_text::format(
            "multiphysics.anode_section_hint",
            &[("time", &seconds(r.section.at_s)), ("low", &format!("{low:.0}")), ("high", &format!("{high:.0}"))],
        );
        caption(ui, &text);
    }
    for note in &r.notes {
        ui.label(RichText::new(note).small().color(t.text_dim));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn setup() -> Setup {
        let templates = solidcraft_engine::multiphysics::templates().unwrap();
        Setup::of(&templates.into_iter().find(|t| t.id == "xray-anode-heat").unwrap().case).unwrap()
    }

    #[test]
    fn layers_are_typed_as_material_and_thickness() {
        let s = setup();
        let text = layers_text(&s.anode.layers);
        assert_eq!(text, "tungsten 1.5; molybdenum 12; graphite 30");
        let mut own = s.anode.layers.clone();
        own[1].conductivity_w_per_m_k = Some(90.0);
        let read = layers_of("tungsten 2; molybdenum 10; copper 5", &own).unwrap();
        assert_eq!((read[0].thickness_m, read[1].conductivity_w_per_m_k, read[2].material), (0.002, Some(90.0), Material::Copper));
        for wrong in ["unobtainium 1", "tungsten", "tungsten thick", "tungsten 1 2"] {
            assert!(layers_of(wrong, &[]).is_err(), "{wrong}");
        }
    }

    #[test]
    fn the_form_keeps_what_was_not_typed_and_takes_what_was() {
        let before = setup();
        let json = serde_json::to_value(&before).unwrap();
        let mut form = Form::of(&json, &places(&before));
        let layers = layers_text(&before.anode.layers);
        assert_eq!(typed(&before, &form, &layers).unwrap(), before);
        *form.text_mut("/anode/track_diameter_m").unwrap() = "160".into();
        *form.text_mut("/focal_spot_m/0").unwrap() = "0.6".into();
        *form.text_mut("/limits/track_c").unwrap() = "2400".into();
        *form.text_mut("/exposures/1/ma").unwrap() = "300".into();
        *form.text_mut("/repeats").unwrap() = "3".into();
        *form.text_mut("/housing/heat_capacity_j_per_k").unwrap() = "50".into();
        let after = typed(&before, &form, "tungsten 1; molybdenum 14; graphite 30").unwrap();
        assert!(after.case().is_ok(), "{after:?}");
        assert_eq!((after.anode.track_diameter_m, after.focal_spot_m, after.limits.track_c), (0.16, [0.0006, 0.001], Some(2400.0)));
        assert_eq!((after.exposures[1].ma, after.repeats, after.anode.layers[1].thickness_m), (300.0, Some(3), 0.014));
        assert_eq!(after.housing.unwrap().heat_capacity_j_per_k, 50_000.0);
        *form.text_mut("/repeats").unwrap() = "many".into();
        assert!(typed(&before, &form, &layers).is_err());
    }

    #[test]
    fn what_the_buttons_add_is_a_valid_study() {
        let mut s = setup();
        s.exposures.push(new_exposure(&s));
        s.housing = Some(new_housing());
        assert!(s.case().is_ok(), "{s:?}");
        assert_eq!(s.exposures.last().unwrap().name, "Exposure 1");
    }

    #[test]
    fn the_cross_section_fills_its_frame_with_the_hottest_cell_at_the_heated_face() {
        let section = Section {
            at_s: 1.0,
            r_m: vec![0.01, 0.02, 0.05],
            z_m: vec![0.0, 0.001, 0.01],
            temperature_c: vec![vec![900.0, 300.0], vec![200.0, 100.0]],
        };
        let rect = egui::Rect::from_min_size(egui::pos2(10.0, 20.0), egui::vec2(400.0, 100.0));
        let cells = section_cells(&section, rect);
        assert_eq!(cells.len(), 4);
        assert_eq!((cells[0].0.min, cells[3].0.max), (rect.min, rect.max));
        let [r, g, b] = ColorMap::Turbo.color(1.0);
        assert_eq!(cells[0].1, Color32::from_rgb(r, g, b));
        assert!(section_cells(&Section::default(), rect).is_empty());
        assert_eq!((seconds(0.0000125), seconds(948.0), joules(5.2e6)), ("12.5 µs".to_string(), "15.8 min".to_string(), "5.20 MJ".to_string()));
    }
}
