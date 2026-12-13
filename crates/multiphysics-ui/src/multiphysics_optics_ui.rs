//! An optical study of the loaded model: light sources (LEDs, infrared emitters), receivers
//! (photodiodes) and detector planes placed in the design's 3-D view, the bodies' optical
//! surfaces, and what the run's rays found — which light-curtain beams a test object breaks,
//! crosstalk, irradiance and illuminance maps, the far-field beam and field angles, and the
//! power each body absorbs.
//!
//! Detector maps are drawn over the model as heat maps and sample rays as lines. Every change
//! here is a `multiphysics.optics.*` command.
use egui::{Color32, RichText, Stroke};
use serde_json::{Value, json};
use solidcraft_engine::multiphysics::Study;
use solidcraft_engine::multiphysics::optics::{DetectorMap, ModelOptics, OpticalSurface, OpticsResult, RayPath};
use solidcraft_engine::multiphysics::results::ColorMap;
use solidcraft_theme::Tokens;

use super::{State, command, tr};
use crate::SolveApp;

/// What a new item is.
const KINDS: [&str; 3] = ["multiphysics.light_kind_source", "multiphysics.light_kind_receiver", "multiphysics.light_kind_detector"];
/// Surface kinds, as `OpticalSurface` names them.
const SURFACES: [(&str, &str); 4] = [
    ("absorb", "multiphysics.light_surface_absorb"),
    ("mirror", "multiphysics.light_surface_mirror"),
    ("diffuse", "multiphysics.light_surface_diffuse"),
    ("refract", "multiphysics.light_surface_refract"),
];

/// What the optical panels remember between frames.
pub(super) struct OpticsUi {
    /// The point being placed and the direction it faces, as typed.
    xyz: [String; 3],
    direction: [String; 3],
    name: String,
    kind: usize,
    /// A source's power (W), half-intensity angle (degrees) and rays.
    power: String,
    half_angle: String,
    rays: String,
    /// A receiver's radius (mm), field of view (degrees) and paired source.
    radius: String,
    fov: String,
    paired: String,
    /// A detector plane's width and height (mm) and cells each way.
    width: String,
    height: String,
    cells: String,
    /// The body whose surface is being set, its kind and value (reflectance or index).
    body: String,
    surface: usize,
    surface_value: String,
    /// The test objects as typed, for the study they were typed for.
    tests: Option<(String, String)>,
    /// The last result with its grids and rays, for the study and run it was read for.
    result: Option<(String, String, Result<Read, String>)>,
    /// Draw the detector maps and the sample rays over the model.
    show_maps: bool,
    show_rays: bool,
    /// Lux instead of W/m² where the sources have an efficacy.
    lux: bool,
}

impl Default for OpticsUi {
    fn default() -> Self {
        Self {
            xyz: Default::default(),
            direction: ["0".into(), "0".into(), "1".into()],
            name: String::new(),
            kind: 0,
            power: String::new(),
            half_angle: String::new(),
            rays: String::new(),
            radius: String::new(),
            fov: String::new(),
            paired: String::new(),
            width: String::new(),
            height: String::new(),
            cells: String::new(),
            body: String::new(),
            surface: 0,
            surface_value: String::new(),
            tests: None,
            result: None,
            show_maps: true,
            show_rays: true,
            lux: false,
        }
    }
}

#[derive(Clone)]
struct Read {
    result: OpticsResult,
    maps: Vec<DetectorMap>,
    rays: Vec<RayPath>,
}

/// The study's light setup, when it is an optical study of the model.
pub(super) fn optics(study: &Study) -> Option<&ModelOptics> {
    study.model.as_ref().and_then(|link| link.optics.as_ref())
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

fn surface_label(surface: &OpticalSurface) -> String {
    match surface {
        OpticalSurface::Absorb => tr("multiphysics.light_surface_absorb").to_string(),
        OpticalSurface::Mirror { reflectance } => format!("{} {:.0} %", tr("multiphysics.light_surface_mirror"), reflectance * 100.0),
        OpticalSurface::Diffuse { reflectance } => format!("{} {:.0} %", tr("multiphysics.light_surface_diffuse"), reflectance * 100.0),
        OpticalSurface::Refract { index, .. } => format!("{} n = {index}", tr("multiphysics.light_surface_refract")),
    }
}

/// The surface the kind and value fields describe.
fn typed_surface(kind: usize, value: &str) -> Value {
    match SURFACES[kind.min(3)].0 {
        "mirror" => json!({"kind": "mirror", "reflectance": number(value).unwrap_or(0.9)}),
        "diffuse" => json!({"kind": "diffuse", "reflectance": number(value).unwrap_or(0.8)}),
        "refract" => json!({"kind": "refract", "index": number(value).unwrap_or(1.49)}),
        _ => json!({"kind": "absorb"}),
    }
}

/// The setup: surfaces, test objects, and the sources, receivers and detector planes.
pub(super) fn setup_panel(app: &mut SolveApp, state: &mut State, study: &Study, ui: &mut egui::Ui) {
    let t = Tokens::get();
    let Some(light) = optics(study).cloned() else { return };
    ui.label(RichText::new(tr("multiphysics.light_hint")).small().color(t.text_dim));

    // Surfaces: the default, then each body's own.
    ui.strong(tr("multiphysics.light_surfaces"));
    ui.label(format!("{}: {}", tr("multiphysics.light_default_surface"), surface_label(&light.default_surface)));
    let mut action: Option<(&str, Value)> = None;
    for (body, surface) in &light.surfaces {
        ui.horizontal(|ui| {
            ui.label(format!("{body} · {}", surface_label(surface)));
            if crate::ui_kit::button(ui, tr("multiphysics.sound_remove"), crate::ui_kit::Button::Small).clicked() {
                let mut params = base(study);
                params["body"] = json!(body);
                params["remove"] = json!(true);
                action = Some(("multiphysics.optics.surface", params));
            }
        });
    }
    let ui_state = &mut state.optics_ui;
    if let Some((body, _)) = picked(app)
        && crate::ui_kit::button(ui, tr("multiphysics.light_use_picked_body"), crate::ui_kit::Button::Small).clicked()
    {
        ui_state.body = body;
    }
    crate::ui_kit::row(ui, tr("multiphysics.light_body"), |ui| {
        let response = ui.add(egui::TextEdit::singleline(&mut ui_state.body).desired_width(120.0));
        crate::scenario::publish_target("multiphysics:light_body", response.rect);
    });
    crate::ui_kit::row(ui, tr("multiphysics.light_surface"), |ui| {
        egui::ComboBox::from_id_salt("multiphysics:light_surface").selected_text(tr(SURFACES[ui_state.surface.min(3)].1)).show_ui(ui, |ui| {
            for (index, (_, key)) in SURFACES.iter().enumerate() {
                ui.selectable_value(&mut ui_state.surface, index, tr(key));
            }
        });
        let hint = match SURFACES[ui_state.surface.min(3)].0 {
            "refract" => "1.49",
            "mirror" => "0.9",
            "diffuse" => "0.8",
            _ => "",
        };
        if !hint.is_empty() {
            ui.add(egui::TextEdit::singleline(&mut ui_state.surface_value).hint_text(hint).desired_width(56.0));
        }
    });
    ui.label(RichText::new(tr("multiphysics.light_surface_hint")).small().color(t.text_dim));
    ui.horizontal(|ui| {
        let body = ui_state.body.trim().to_string();
        let surface = typed_surface(ui_state.surface, &ui_state.surface_value);
        if super::button(ui, "multiphysics.light_set_surface", "multiphysics:light_set_surface", !body.is_empty()).clicked() {
            let mut params = base(study);
            params["body"] = json!(body);
            params["surface"] = surface.clone();
            action = Some(("multiphysics.optics.surface", params));
        }
        if super::button(ui, "multiphysics.light_set_default", "multiphysics:light_set_default", true).clicked() {
            let mut params = base(study);
            params["default_surface"] = surface;
            action = Some(("multiphysics.optics.set", params));
        }
    });
    // Test objects: what a light curtain must detect.
    let mut tests = match &state.optics_ui.tests {
        Some((id, text)) if *id == study.id => text.clone(),
        _ => light.test_objects.join(", "),
    };
    crate::ui_kit::row(ui, tr("multiphysics.light_test_objects"), |ui| {
        let response = ui.add(egui::TextEdit::singleline(&mut tests).desired_width(160.0));
        crate::scenario::publish_target("multiphysics:light_test_objects", response.rect);
        if crate::ui_kit::button(ui, tr("multiphysics.model_apply"), crate::ui_kit::Button::Small).clicked() {
            let mut params = base(study);
            let names: Vec<&str> = tests.split(',').map(str::trim).filter(|n| !n.is_empty()).collect();
            params["test_objects"] = json!(names);
            action = Some(("multiphysics.optics.set", params));
        }
    });
    state.optics_ui.tests = Some((study.id.clone(), tests));
    ui.label(RichText::new(tr("multiphysics.light_test_hint")).small().color(t.text_dim));
    ui.separator();

    // What is placed now.
    ui.strong(tr("multiphysics.light_sources"));
    let mut remove: Option<(&str, String)> = None;
    for s in &light.sources {
        ui.horizontal(|ui| {
            ui.label(format!("{} · {} W · ±{}° · {} rays", s.name, s.power_w, s.half_angle_deg, s.rays));
            if crate::ui_kit::button(ui, tr("multiphysics.sound_remove"), crate::ui_kit::Button::Small).clicked() {
                remove = Some(("multiphysics.optics.source", s.name.clone()));
            }
        });
    }
    ui.strong(tr("multiphysics.light_receivers"));
    for r in &light.receivers {
        ui.horizontal(|ui| {
            let pair = r.paired_source.as_deref().map_or_else(String::new, |p| format!(" ← {p}"));
            ui.label(format!("{} · ⌀{} mm{pair}", r.name, 2.0 * r.radius_mm));
            if crate::ui_kit::button(ui, tr("multiphysics.sound_remove"), crate::ui_kit::Button::Small).clicked() {
                remove = Some(("multiphysics.optics.receiver", r.name.clone()));
            }
        });
    }
    ui.strong(tr("multiphysics.light_detectors"));
    for d in &light.detectors {
        ui.horizontal(|ui| {
            ui.label(format!("{} · {} × {} mm · {} × {}", d.name, d.width_mm, d.height_mm, d.cells[0], d.cells[1]));
            if crate::ui_kit::button(ui, tr("multiphysics.sound_remove"), crate::ui_kit::Button::Small).clicked() {
                remove = Some(("multiphysics.optics.detector", d.name.clone()));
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
        command(app, state, id, params);
        return;
    }
    ui.separator();

    // A new item at the point picked on the model, or at the typed point.
    ui.strong(tr("multiphysics.light_place"));
    let ui_state = &mut state.optics_ui;
    if let Some((_, point)) = picked(app)
        && crate::ui_kit::button(ui, tr("multiphysics.sound_use_pick"), crate::ui_kit::Button::Small).clicked()
    {
        ui_state.xyz = point.map(|v| format!("{v:.1}"));
    }
    crate::ui_kit::row(ui, tr("multiphysics.light_kind"), |ui| {
        egui::ComboBox::from_id_salt("multiphysics:light_kind").selected_text(tr(KINDS[ui_state.kind.min(2)])).show_ui(ui, |ui| {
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
    fields(ui, &mut ui_state.xyz, "multiphysics:light_point", tr("multiphysics.light_point"));
    fields(ui, &mut ui_state.direction, "multiphysics:light_direction", tr("multiphysics.light_direction"));
    crate::ui_kit::row(ui, tr("multiphysics.sound_name"), |ui| {
        let response = ui.add(egui::TextEdit::singleline(&mut ui_state.name).desired_width(120.0));
        crate::scenario::publish_target("multiphysics:light_name", response.rect);
    });
    let small = |ui: &mut egui::Ui, value: &mut String, hint: &str| {
        ui.add(egui::TextEdit::singleline(value).hint_text(hint).desired_width(56.0));
    };
    match ui_state.kind {
        0 => {
            crate::ui_kit::row(ui, tr("multiphysics.light_power"), |ui| {
                small(ui, &mut ui_state.power, "1");
                ui.label(tr("multiphysics.light_half_angle"));
                small(ui, &mut ui_state.half_angle, "60");
            });
            crate::ui_kit::row(ui, tr("multiphysics.light_rays"), |ui| small(ui, &mut ui_state.rays, "100000"));
        }
        1 => {
            crate::ui_kit::row(ui, tr("multiphysics.light_radius"), |ui| {
                small(ui, &mut ui_state.radius, "1");
                ui.label(tr("multiphysics.light_fov"));
                small(ui, &mut ui_state.fov, "90");
            });
            crate::ui_kit::row(ui, tr("multiphysics.light_paired"), |ui| small(ui, &mut ui_state.paired, ""));
        }
        _ => {
            crate::ui_kit::row(ui, tr("multiphysics.light_size"), |ui| {
                small(ui, &mut ui_state.width, "100");
                ui.label("×");
                small(ui, &mut ui_state.height, "100");
                ui.label("mm");
            });
            crate::ui_kit::row(ui, tr("multiphysics.light_cells"), |ui| small(ui, &mut ui_state.cells, "50"));
        }
    }
    let point = triple(&ui_state.xyz);
    let direction = triple(&ui_state.direction);
    let name = ui_state.name.trim().to_string();
    let ready = point.is_some() && direction.is_some() && !name.is_empty();
    if !super::button(ui, "multiphysics.light_add", "multiphysics:light_add", ready).clicked() {
        return;
    }
    let (Some(point), Some(direction)) = (point, direction) else { return };
    let mut params = base(study);
    params["name"] = json!(name);
    let ui_state = &state.optics_ui;
    let set = |params: &mut Value, key: &str, text: &str| {
        if let Some(v) = number(text) {
            params[key] = json!(v);
        }
    };
    let id = match ui_state.kind {
        0 => {
            params["point_mm"] = json!(point);
            params["direction"] = json!(direction);
            set(&mut params, "power_w", &ui_state.power);
            set(&mut params, "half_angle_deg", &ui_state.half_angle);
            if let Some(rays) = number(&ui_state.rays).filter(|r| *r >= 1.0) {
                params["rays"] = json!(rays.round() as u64);
            }
            "multiphysics.optics.source"
        }
        1 => {
            params["point_mm"] = json!(point);
            params["normal"] = json!(direction);
            set(&mut params, "radius_mm", &ui_state.radius);
            set(&mut params, "half_fov_deg", &ui_state.fov);
            if !ui_state.paired.trim().is_empty() {
                params["paired_source"] = json!(ui_state.paired.trim());
            }
            "multiphysics.optics.receiver"
        }
        _ => {
            params["center_mm"] = json!(point);
            params["normal"] = json!(direction);
            params["width_mm"] = json!(number(&ui_state.width).unwrap_or(100.0));
            params["height_mm"] = json!(number(&ui_state.height).unwrap_or(100.0));
            if let Some(n) = number(&ui_state.cells).filter(|n| *n >= 1.0) {
                let n = n.round() as u64;
                params["cells"] = json!([n, n]);
            }
            "multiphysics.optics.detector"
        }
    };
    if command(app, state, id, params).is_some() {
        state.optics_ui.name.clear();
    }
}

/// The latest run's result with its grids and rays, read once per run.
fn result<'a>(app: &mut SolveApp, state: &'a mut State, study: &Study) -> Option<&'a Result<Read, String>> {
    let run = study.runs.last()?.id.clone();
    let fresh = !matches!(&state.optics_ui.result, Some((id, r, _)) if *id == study.id && *r == run);
    if fresh {
        let reply = app.run("multiphysics.optics.result", json!({"id": study.id, "run_id": run, "maps": true, "rays": true})).and_then(|reply| {
            let parse = |key: &str| reply.get(key).cloned().unwrap_or(Value::Array(vec![]));
            Ok(Read {
                result: serde_json::from_value(reply["result"].clone()).map_err(|e| e.to_string())?,
                maps: serde_json::from_value(parse("maps")).map_err(|e| e.to_string())?,
                rays: serde_json::from_value(parse("rays")).map_err(|e| e.to_string())?,
            })
        });
        state.optics_ui.result = Some((study.id.clone(), run, reply));
    }
    state.optics_ui.result.as_ref().map(|(_, _, reply)| reply)
}

/// Power with a unit that keeps it readable.
fn watts(w: f64) -> String {
    match w.abs() {
        v if v >= 1.0 => format!("{w:.3} W"),
        v if v >= 1e-3 => format!("{:.3} mW", w * 1e3),
        _ => format!("{:.3} µW", w * 1e6),
    }
}

/// The heat-map colour of `value` between `low` and `high`.
fn heat(value: f64, low: f64, high: f64) -> Color32 {
    let t = if high > low { (value - low) / (high - low) } else { 0.0 };
    let [r, g, b] = ColorMap::Turbo.color(t);
    Color32::from_rgb(r, g, b)
}

/// The grid a map shows: lux where asked and present, else W/m².
fn shown(map: &DetectorMap, lux: bool) -> &[f64] {
    match (&map.illuminance_lux, lux) {
        (Some(l), true) => l,
        _ => &map.irradiance_w_per_m2,
    }
}

/// What the run found: the light curtain's receivers, the detector planes, the far field, where
/// the power went.
pub(super) fn results_panel(app: &mut SolveApp, state: &mut State, study: &Study, ui: &mut egui::Ui) {
    let t = Tokens::get();
    let read = match result(app, state, study) {
        None => {
            ui.label(RichText::new(tr("multiphysics.light_no_run")).color(t.text_dim));
            return;
        }
        Some(Err(error)) => {
            ui.colored_label(t.error, error.as_str());
            return;
        }
        Some(Ok(read)) => read.clone(),
    };
    let r = &read.result;
    ui.horizontal(|ui| {
        ui.checkbox(&mut state.optics_ui.show_maps, tr("multiphysics.light_show_maps"));
        ui.checkbox(&mut state.optics_ui.show_rays, tr("multiphysics.light_show_rays"));
        if read.maps.iter().any(|m| m.illuminance_lux.is_some()) {
            ui.checkbox(&mut state.optics_ui.lux, tr("multiphysics.light_in_lux"));
        }
    });

    // The light curtain.
    if !r.receivers.is_empty() {
        ui.strong(tr("multiphysics.light_receivers"));
        let broken = if r.blocked.is_empty() {
            tr("multiphysics.light_none_blocked").to_string()
        } else {
            solidcraft_ui_text::format("multiphysics.light_blocked_list", &[("names", &r.blocked.join(", "))])
        };
        ui.label(RichText::new(broken).color(if r.blocked.is_empty() { t.form_success } else { t.warning }));
        egui::Grid::new("multiphysics:light_receivers").striped(true).show(ui, |ui| {
            for key in ["multiphysics.light_receiver", "multiphysics.light_power", "multiphysics.light_of_clear", "multiphysics.light_crosstalk", ""]
            {
                if key.is_empty() {
                    ui.label("");
                } else {
                    ui.strong(tr(key));
                }
            }
            ui.end_row();
            for rec in &r.receivers {
                ui.label(&rec.name);
                ui.label(watts(rec.power_w));
                ui.label(rec.fraction_of_clear.map_or_else(|| "–".into(), |f| format!("{:.1} %", f * 100.0)));
                ui.label(rec.crosstalk.map_or_else(|| "–".into(), |c| format!("{:.1} %", c * 100.0)));
                match rec.blocked {
                    Some(true) => ui.colored_label(t.warning, tr("multiphysics.light_blocked")),
                    Some(false) => ui.colored_label(t.form_success, tr("multiphysics.light_clear")),
                    None => ui.label(""),
                };
                ui.end_row();
            }
        });
        ui.label(RichText::new(tr("multiphysics.light_curtain_hint")).small().color(t.text_dim));
        ui.separator();
    }

    // Detector planes, each as a small heat map.
    for (stats, map) in r.detectors.iter().filter_map(|d| read.maps.iter().find(|m| m.name == d.name).map(|m| (d, m))) {
        let lux = state.optics_ui.lux && map.illuminance_lux.is_some();
        let unit = if lux { "lx" } else { "W/m²" };
        ui.strong(&stats.name);
        let (peak, mean) =
            if lux { (stats.peak_lux.unwrap_or(0.0), stats.mean_lux.unwrap_or(0.0)) } else { (stats.peak_w_per_m2, stats.mean_w_per_m2) };
        ui.label(format!(
            "{}: {peak:.4} {unit} · {}: {mean:.4} {unit} · {}: {:.2} · {}",
            tr("multiphysics.light_peak"),
            tr("multiphysics.light_mean"),
            tr("multiphysics.light_uniformity"),
            stats.uniformity,
            watts(stats.power_w)
        ));
        let values = shown(map, lux);
        let high = values.iter().cloned().fold(0.0, f64::max);
        let [nx, ny] = map.cells;
        let aspect = (map.height_mm / map.width_mm.max(1e-9)).clamp(0.1, 10.0) as f32;
        let width = ui.available_width().min(260.0);
        let (rect, _) = ui.allocate_exact_size(egui::vec2(width, width * aspect), egui::Sense::hover());
        let painter = ui.painter_at(rect);
        let (cw, ch) = (rect.width() / nx.max(1) as f32, rect.height() / ny.max(1) as f32);
        for (cell, v) in values.iter().enumerate() {
            let (i, j) = (cell % nx.max(1), cell / nx.max(1));
            // Row j runs up the plane; the screen's y runs down.
            let min = egui::pos2(rect.left() + i as f32 * cw, rect.bottom() - (j + 1) as f32 * ch);
            painter.rect_filled(egui::Rect::from_min_size(min, egui::vec2(cw + 0.5, ch + 0.5)), 0.0, heat(*v, 0.0, high));
        }
        painter.rect_stroke(rect, 0.0, Stroke::new(1.0, t.text_dim), egui::StrokeKind::Inside);
        if let Some([x, y, z]) = stats.centroid_mm {
            ui.label(RichText::new(format!("{}: {x:.1}, {y:.1}, {z:.1} mm", tr("multiphysics.light_centroid"))).small().color(t.text_dim));
        }
        ui.separator();
    }

    // The far field.
    let far = &r.far_field;
    if far.peak_w_per_sr > 0.0 {
        ui.strong(tr("multiphysics.light_far_field"));
        let candela = state.optics_ui.lux && !far.intensity_cd.is_empty();
        let curve: Vec<Option<(f64, f64)>> =
            far.angle_deg.iter().zip(if candela { &far.intensity_cd } else { &far.intensity_w_per_sr }).map(|(a, i)| Some((*a, *i))).collect();
        super::plot_series(ui, &[(t.accent, curve)]);
        let angle = |a: Option<f64>| a.map_or_else(|| "–".into(), |a| format!("{a:.1}°"));
        ui.label(format!(
            "{}: {} · {}: {} · {}: {:.4} {}",
            tr("multiphysics.light_beam_angle"),
            angle(far.beam_angle_deg),
            tr("multiphysics.light_field_angle"),
            angle(far.field_angle_deg),
            tr("multiphysics.light_peak"),
            if candela { far.intensity_cd.iter().cloned().fold(0.0, f64::max) } else { far.peak_w_per_sr },
            if candela { "cd" } else { "W/sr" }
        ));
        ui.label(RichText::new(tr("multiphysics.light_far_axes")).small().color(t.text_dim));
        ui.separator();
    }

    // Where the power went.
    ui.strong(tr("multiphysics.light_balance"));
    ui.label(format!(
        "{} {} · {} {} · {} {}",
        tr("multiphysics.light_emitted"),
        watts(r.emitted_w),
        tr("multiphysics.light_escaped"),
        watts(r.escaped_w),
        tr("multiphysics.light_lost"),
        watts(r.lost_w)
    ));
    let mut absorbed: Vec<(&String, &f64)> = r.absorbed_w.iter().filter(|(_, w)| **w > 0.0).collect();
    absorbed.sort_by(|a, b| b.1.total_cmp(a.1));
    for (body, w) in absorbed.iter().take(12) {
        ui.label(format!("{body}: {} ({:.1} %)", watts(**w), 100.0 * **w / r.emitted_w.max(1e-300)));
    }
    for note in &r.notes {
        ui.label(RichText::new(note).small().color(t.text_dim));
    }
}

/// Sources, receivers, detector planes (with their maps) and sample rays drawn over the model.
pub(super) fn overlay(app: &mut SolveApp, state: &mut State, study: &Study, ui: &egui::Ui, rect: egui::Rect) {
    let Some(light) = optics(study).cloned() else { return };
    let t = Tokens::get();
    let proj = crate::viewport::projection(app, rect);
    let painter = ui.painter_at(rect);
    let to_screen = |p: [f64; 3]| proj.to_screen(solidcraft_engine::kernel::api::record::Vec3::new(p[0], p[1], p[2]));
    let read = match &state.optics_ui.result {
        Some((id, run, Ok(read))) if *id == study.id && study.runs.last().is_some_and(|r| r.id == *run) => Some(read),
        _ => None,
    };
    let unit = |d: [f64; 3]| {
        let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        if l > 0.0 { d.map(|v| v / l) } else { [0.0, 0.0, 1.0] }
    };
    // Rays first, so the markers stay on top.
    if let Some(read) = read
        && state.optics_ui.show_rays
    {
        for path in &read.rays {
            let colour = if path.end == "escaped" { t.accent.gamma_multiply(0.45) } else { t.warning.gamma_multiply(0.45) };
            for pair in path.points_mm.windows(2) {
                if let (Some(a), Some(b)) = (to_screen(pair[0]), to_screen(pair[1])) {
                    painter.line_segment([a, b], Stroke::new(1.0, colour));
                }
            }
        }
    }
    // Detector planes: their maps after a run, else their outline.
    for d in &light.detectors {
        let map = read.filter(|_| state.optics_ui.show_maps).and_then(|r| r.maps.iter().find(|m| m.name == d.name));
        if let Some(map) = map {
            let lux = state.optics_ui.lux && map.illuminance_lux.is_some();
            let values = shown(map, lux);
            let high = values.iter().cloned().fold(0.0, f64::max);
            let [nx, ny] = map.cells;
            let corner = |i: f64, j: f64| -> [f64; 3] {
                let (x, y) = ((i / nx as f64 - 0.5) * map.width_mm, (j / ny as f64 - 0.5) * map.height_mm);
                [0, 1, 2].map(|k| map.center_mm[k] + map.across[k] * x + map.up[k] * y)
            };
            for (cell, v) in values.iter().enumerate() {
                if *v <= 0.0 {
                    continue;
                }
                let (i, j) = ((cell % nx.max(1)) as f64, (cell / nx.max(1)) as f64);
                let quad: Option<Vec<egui::Pos2>> =
                    [corner(i, j), corner(i + 1.0, j), corner(i + 1.0, j + 1.0), corner(i, j + 1.0)].into_iter().map(to_screen).collect();
                if let Some(quad) = quad {
                    painter.add(egui::Shape::convex_polygon(quad, heat(*v, 0.0, high).gamma_multiply(0.85), Stroke::NONE));
                }
            }
        }
        let n = unit(d.normal);
        let u = {
            let up = unit(d.up);
            let along = up[0] * n[0] + up[1] * n[1] + up[2] * n[2];
            unit([0, 1, 2].map(|k| up[k] - along * n[k]))
        };
        let a = [u[1] * n[2] - u[2] * n[1], u[2] * n[0] - u[0] * n[2], u[0] * n[1] - u[1] * n[0]];
        let at = |x: f64, y: f64| to_screen([0, 1, 2].map(|k| d.center_mm[k] + a[k] * x * d.width_mm / 2.0 + u[k] * y * d.height_mm / 2.0));
        let outline: Option<Vec<egui::Pos2>> =
            [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0)].into_iter().map(|(x, y)| at(x, y)).collect();
        if let Some(outline) = outline {
            painter.add(egui::Shape::line(outline.clone(), Stroke::new(1.5, t.text_dim)));
            super::model_ui::tag(&painter, rect, outline[2] + egui::vec2(4.0, -4.0), &d.name, t.text_dim);
        }
    }
    // Sources with their beam's axis, receivers ringed in their state's colour.
    for s in &light.sources {
        if let Some(at) = to_screen(s.point_mm) {
            painter.circle_filled(at, 5.0, t.warning);
            let d = unit(s.direction);
            let reach = 20.0;
            if let Some(tip) = to_screen([0, 1, 2].map(|k| s.point_mm[k] + d[k] * reach)) {
                let dir = (tip - at).normalized() * 24.0;
                painter.arrow(at, dir, Stroke::new(2.0, t.warning));
            }
            super::model_ui::tag(&painter, rect, at + egui::vec2(8.0, -8.0), &s.name, t.warning);
        }
    }
    for r in &light.receivers {
        if let Some(at) = to_screen(r.point_mm) {
            let blocked = read.and_then(|read| read.result.receivers.iter().find(|x| x.name == r.name)).and_then(|x| x.blocked);
            let colour = match blocked {
                Some(true) => t.error,
                Some(false) => t.form_success,
                None => t.accent,
            };
            painter.circle_stroke(at, 6.0, Stroke::new(2.5, colour));
            super::model_ui::tag(&painter, rect, at + egui::vec2(8.0, 8.0), &r.name, colour);
        }
    }
    crate::scenario::publish_count("multiphysics:light_marks", (light.sources.len() + light.receivers.len() + light.detectors.len()) as f64);
}
