//! The laptop blower page: a parametric blower and the changes that quieten it, side by side and
//! turned together; the plates over its openings; the matrix of runs and the batch that works
//! through it; and the finished runs held against each other. Everything that changes a study or
//! the design is a `multiphysics.blower.*` command.
use egui::{Color32, Pos2, RichText, Sense, Stroke};
use serde_json::{Value, json};
use solidcraft_engine::multiphysics::blower::{self, BlockPattern, Blockage, BlowerDesign, Surface, Variant};
use solidcraft_engine::multiphysics::blower_report::{Chart, Mark, Series, bars, plot};
use solidcraft_engine::multiphysics::blower_study::{Plan, Row, RunSettings, SHARES, SPEEDS, microphones};
use solidcraft_theme::Tokens;
use solidcraft_ui_text::format;
use web_time::{Duration, Instant};

use super::form::{Field, Form, Kind, Places, field, under};
use super::{State, command, tr};
use crate::SolveApp;

const IMPELLER: &[Field] = &[
    field("multiphysics.blower_impeller_diameter", "/impeller_diameter", 1.0, Kind::Number),
    field("multiphysics.blower_hub_diameter", "/hub_diameter", 1.0, Kind::Number),
    field("multiphysics.blower_blades", "/blades", 1.0, Kind::Count),
    field("multiphysics.blower_blade_thickness", "/blade_thickness", 1.0, Kind::Number),
    field("multiphysics.blower_inlet_angle", "/inlet_angle", 1.0, Kind::Number),
    field("multiphysics.blower_outlet_angle", "/outlet_angle", 1.0, Kind::Number),
    field("multiphysics.blower_cover_gap", "/cover_gap", 1.0, Kind::Number),
];
const HOUSING: &[Field] = &[
    field("multiphysics.blower_housing_height", "/housing_height", 1.0, Kind::Number),
    field("multiphysics.blower_cover_thickness", "/cover_thickness", 1.0, Kind::Number),
    field("multiphysics.blower_wall_thickness", "/wall_thickness", 1.0, Kind::Number),
    field("multiphysics.blower_tongue_gap", "/tongue_gap", 1.0, Kind::Number),
    field("multiphysics.blower_tongue_radius", "/tongue_radius", 1.0, Kind::Number),
    field("multiphysics.blower_tongue_angle", "/tongue_angle", 1.0, Kind::Number),
    field("multiphysics.blower_scroll_start_gap", "/scroll_start_gap", 1.0, Kind::Number),
    field("multiphysics.blower_scroll_gap", "/scroll_gap", 1.0, Kind::Number),
    field("multiphysics.blower_outlet_y", "/outlet_y", 1.0, Kind::Number),
    field("multiphysics.blower_fin_length", "/fin_length", 1.0, Kind::Number),
    field("multiphysics.blower_corner_post", "/corner_post", 1.0, Kind::Number),
    field("multiphysics.blower_inlet_diameter", "/inlet_diameter", 1.0, Kind::Number),
    field("multiphysics.blower_lower_inlet", "/lower_inlet_diameter", 1.0, Kind::Number),
    field("multiphysics.blower_motor_plate", "/motor_plate_diameter", 1.0, Kind::Number),
    field("multiphysics.blower_struts", "/struts", 1.0, Kind::Count),
];
const QUIETER: &[Field] = &[
    field("multiphysics.blower_spacing", "/spacing_change", 1.0, Kind::Number),
    field("multiphysics.blower_spacing_waves", "/spacing_waves", 1.0, Kind::Count),
    field("multiphysics.blower_notch_depth", "/notch_depth", 1.0, Kind::Number),
    field("multiphysics.blower_notches", "/notches", 1.0, Kind::Count),
    field("multiphysics.blower_channels", "/channel_depth", 1.0, Kind::Number),
    field("multiphysics.blower_channel_count", "/channels", 1.0, Kind::Count),
    field("multiphysics.blower_channel_start", "/channel_start", 1.0, Kind::Number),
    field("multiphysics.blower_blade_skew", "/blade_skew", 1.0, Kind::Number),
    field("multiphysics.blower_tongue_slant", "/tongue_slant", 1.0, Kind::Number),
    field("multiphysics.blower_dent_depth", "/dent_depth", 1.0, Kind::Number),
    field("multiphysics.blower_dent_pitch", "/dent_pitch", 1.0, Kind::Number),
    field("multiphysics.blower_wall_texture", "/wall_texture", 1.0, Kind::Text),
    field("multiphysics.blower_inlet_step", "/inlet_step", 1.0, Kind::Number),
];
const FIELDS: [&str; 6] = ["speed_m_per_s", "pressure_pa", "fluctuation_db", "turbulent_energy", "vorticity_per_s", "q_criterion_per_s2"];

#[derive(Clone, Copy, Default, PartialEq)]
enum Page {
    #[default]
    Fan,
    Runs,
    Results,
    Fields,
}

/// Which way both views are looked at from.
#[derive(Clone, Copy)]
struct View {
    turn: f32,
    tilt: f32,
    zoom: f32,
}

type Slice = Result<(usize, usize, Vec<f64>), String>;

pub(super) struct BlowerUi {
    page: Page,
    fans: Vec<Variant>,
    /// The two fans compared, by place in `fans`: before and after.
    pair: [usize; 2],
    /// The form and what it was filled from.
    form: Option<(BlowerDesign, Form)>,
    blockage: Blockage,
    view: View,
    /// The pair's surfaces and the plates, for what they were made from.
    solids: Vec<(BlowerDesign, Blockage, Vec<Surface>)>,
    open: bool,
    directory: String,
    study: Option<(Plan, Value, Instant)>,
    results: Option<(usize, Vec<String>, Vec<Row>, Value)>,
    chosen: std::collections::BTreeSet<String>,
    shares: [[bool; 4]; 2],
    patterns: [bool; 3],
    speeds: [bool; 4],
    rated_rpm: f64,
    settings: RunSettings,
    microphone: usize,
    field: usize,
    height: f64,
    slices: Vec<(String, Slice)>,
    spectra: Vec<(String, Vec<[f64; 2]>)>,
}

impl Default for BlowerUi {
    fn default() -> Self {
        let fans = blower::variants(&BlowerDesign::default());
        Self {
            page: Page::Fan,
            pair: [0, fans.len().saturating_sub(1)],
            chosen: fans.iter().map(|v| v.id.clone()).collect(),
            fans,
            form: None,
            blockage: Blockage::default(),
            view: View { turn: 0.6, tilt: 0.9, zoom: 1.0 },
            solids: Vec::new(),
            open: true,
            directory: String::new(),
            study: None,
            results: None,
            shares: [[true, false, false, false]; 2],
            patterns: [true, false, false],
            speeds: [false, false, false, true],
            rated_rpm: 4000.0,
            settings: RunSettings::default(),
            microphone: microphones().len() - 1,
            field: 0,
            height: 0.5,
            slices: Vec::new(),
            spectra: Vec::new(),
        }
    }
}

fn places() -> Places {
    [IMPELLER, HOUSING, QUIETER].into_iter().flat_map(|f| under("", f)).collect()
}

fn hint(ui: &mut egui::Ui, text: &str) {
    ui.label(RichText::new(text).small().color(Tokens::get().text_dim));
}

fn chip(ui: &mut egui::Ui, id: &str, label: &str, on: bool) -> bool {
    let response = crate::ui_kit::choice_chip(ui, &format!("multiphysics_blower_{id}"), label, on);
    crate::scenario::publish_target(&format!("multiphysics:blower_{id}"), response.rect);
    response.clicked()
}

fn pattern_key(p: BlockPattern) -> &'static str {
    match p {
        BlockPattern::Centred => "multiphysics.blower_centred",
        BlockPattern::Asymmetric => "multiphysics.blower_asymmetric",
        BlockPattern::Distributed => "multiphysics.blower_distributed",
    }
}

/// The page in place of the graphics window.
pub(super) fn show(app: &mut SolveApp, state: &mut State, ui: &mut egui::Ui) {
    let t = Tokens::get();
    ui.add_space(t.space_8);
    ui.horizontal(|ui| {
        ui.add_space(t.space_8);
        ui.heading(tr("multiphysics.blower_title"));
        for (page, id, key) in [
            (Page::Fan, "page_fan", "multiphysics.blower_page_fan"),
            (Page::Runs, "page_runs", "multiphysics.blower_page_runs"),
            (Page::Results, "page_results", "multiphysics.blower_page_results"),
            (Page::Fields, "page_fields", "multiphysics.blower_page_fields"),
        ] {
            if chip(ui, id, tr(key), state.blower_ui.page == page) {
                state.blower_ui.page = page;
            }
        }
        if super::button(ui, "multiphysics.blower_close", "multiphysics:blower_close", true).clicked() {
            state.show_blower = false;
        }
    });
    if let Some(error) = &state.error {
        ui.colored_label(t.error, error);
    } else if let Some(notice) = &state.notice {
        ui.label(notice);
    }
    ui.separator();
    follow(app, state, ui);
    match state.blower_ui.page {
        Page::Fan => fan_page(app, state, ui),
        page => {
            egui::ScrollArea::vertical().id_salt("multiphysics_blower_page").show(ui, |ui| match page {
                Page::Runs => runs_page(app, state, ui),
                Page::Results => results_page(app, state, ui),
                _ => fields_page(app, state, ui),
            });
        }
    }
}

/// Reads an open study again every other second while its batch runs.
fn follow(app: &mut SolveApp, state: &mut State, ui: &egui::Ui) {
    let Some((_, status, read)) = &state.blower_ui.study else { return };
    if status["running"] == true {
        ui.ctx().request_repaint_after(Duration::from_secs(2));
        if read.elapsed() > Duration::from_secs(2) {
            load(app, state, "multiphysics.blower.study.status");
        }
    }
}

/// Runs a command that answers with the study's state, and shows it.
fn load(app: &mut SolveApp, state: &mut State, id: &str) -> bool {
    let directory = state.blower_ui.directory.clone();
    let Some(reply) = command(app, state, id, json!({"directory": directory})) else {
        // A folder that went away is not asked for again and again.
        state.blower_ui.study = None;
        return false;
    };
    take(app, state, reply)
}

fn take(app: &mut SolveApp, state: &mut State, reply: Value) -> bool {
    let Ok(plan) = serde_json::from_value::<Plan>(reply["plan"].clone()) else { return false };
    let own = &mut state.blower_ui;
    let done = reply["runs"].as_array().into_iter().flatten().filter(|r| r["state"] == "done").count();
    if own.study.as_ref().is_none_or(|(before, ..)| before.variants != plan.variants) {
        own.fans.clone_from(&plan.variants);
        own.pair = [0, own.fans.len().saturating_sub(1)];
        own.chosen = own.fans.iter().map(|v| v.id.clone()).collect();
        own.form = None;
        own.slices.clear();
        own.spectra.clear();
        own.results = None;
    }
    own.study = Some((plan, reply, Instant::now()));
    if own.results.as_ref().is_none_or(|(n, ..)| *n != done) {
        let directory = own.directory.clone();
        if let Some(reply) = command(app, state, "multiphysics.blower.study.results", json!({"directory": directory})) {
            let rows = serde_json::from_value(reply["rows"].clone()).unwrap_or_default();
            let names = serde_json::from_value(reply["runs"].clone()).unwrap_or_default();
            state.blower_ui.results = Some((done, names, rows, reply));
        }
    }
    true
}

fn pair_pickers(own: &mut BlowerUi, ui: &mut egui::Ui) {
    for (side, key) in [(0, "multiphysics.blower_before"), (1, "multiphysics.blower_after")] {
        ui.label(tr(key));
        let names: Vec<String> = own.fans.iter().map(|v| v.name.clone()).collect();
        let response = egui::ComboBox::from_id_salt(("multiphysics_blower_pair", side)).selected_text(names.get(own.pair[side]).cloned().unwrap_or_default()).show_ui(ui, |ui| {
            for (i, name) in names.iter().enumerate() {
                let response = ui.selectable_value(&mut own.pair[side], i, name);
                crate::scenario::publish_target(&format!("multiphysics:blower_pair{side}:{i}"), response.rect);
            }
        });
        crate::scenario::publish_target(&format!("multiphysics:blower_pair{side}"), response.response.rect);
    }
}

// ---------------------------------------------------------------- the fan

fn fan_page(app: &mut SolveApp, state: &mut State, ui: &mut egui::Ui) {
    let t = Tokens::get();
    ui.horizontal_wrapped(|ui| {
        pair_pickers(&mut state.blower_ui, ui);
        let own = &mut state.blower_ui;
        if chip(ui, "open_cover", tr("multiphysics.blower_open_cover"), own.open) {
            own.open = !own.open;
        }
    });
    let own = &mut state.blower_ui;
    let after = own.pair[1].min(own.fans.len().saturating_sub(1));
    let Some(shown) = own.fans.get(after).cloned() else { return };
    if own.form.as_ref().is_none_or(|(from, _)| *from != shown.design) {
        let settings = serde_json::to_value(&shown.design).unwrap_or_default();
        own.form = Some((shown.design.clone(), Form::of(&settings, &places())));
    }
    let body = ui.available_rect_before_wrap();
    let wide = (body.width() * 0.32).clamp(230.0, 330.0);
    let left = egui::Rect::from_min_max(body.min, egui::pos2(body.left() + wide, body.bottom()));
    let right = egui::Rect::from_min_max(egui::pos2(left.right() + t.space_8, body.top()), body.max);
    let mut made: Option<Result<BlowerDesign, String>> = None;
    let mut build = false;
    ui.scope_builder(egui::UiBuilder::new().max_rect(left), |ui| {
        egui::ScrollArea::vertical().id_salt("multiphysics_blower_form").show(ui, |ui| {
            if !shown.basis.is_empty() {
                hint(ui, &shown.basis);
            }
            let Some((from, form)) = &mut own.form else { return };
            for (key, fields) in [("multiphysics.blower_quieter", QUIETER), ("multiphysics.blower_impeller", IMPELLER), ("multiphysics.blower_housing", HOUSING)] {
                ui.strong(tr(key));
                form.show(ui, "blower_field", &under("", fields));
            }
            let settings = serde_json::to_value(&*from).unwrap_or_default();
            let changed = *form != Form::of(&settings, &places());
            if super::button(ui, "multiphysics.blower_apply", "multiphysics:blower_apply", changed).clicked() {
                let mut new = settings;
                made = Some(form.onto(&mut new, &places()).and_then(|()| serde_json::from_value::<BlowerDesign>(new).map_err(|e| e.to_string())).and_then(|d| d.check().map(|()| d).map_err(|e| e.to_string())));
            }
            hint(ui, tr("multiphysics.blower_apply_hint"));
            ui.separator();
            ui.strong(tr("multiphysics.blower_blocked"));
            for (share, key, id) in [(&mut own.blockage.inlet, "multiphysics.blower_inlet_blocked", "inlet"), (&mut own.blockage.outlet, "multiphysics.blower_outlet_blocked", "outlet")] {
                ui.label(tr(key));
                let response = ui.add(egui::Slider::new(share, 0.0..=95.0).step_by(1.0).suffix(" %"));
                crate::scenario::publish_target(&format!("multiphysics:blower_{id}"), response.rect);
                ui.horizontal(|ui| {
                    for s in SHARES {
                        if chip(ui, &format!("{id}_{s}"), &format!("{s:.0} %"), *share == s) {
                            *share = s;
                        }
                    }
                });
            }
            ui.horizontal_wrapped(|ui| {
                for p in BlockPattern::ALL {
                    if chip(ui, p.name(), tr(pattern_key(p)), own.blockage.pattern == p) {
                        own.blockage.pattern = p;
                    }
                }
            });
            ui.separator();
            build = super::button(ui, "multiphysics.blower_build", "multiphysics:blower_build", true).clicked();
            hint(ui, tr("multiphysics.blower_build_hint"));
        });
    });
    match made {
        Some(Ok(design)) => add_fan(app, state, &shown, design),
        Some(Err(error)) => state.error = Some(error),
        None => {}
    }
    if build {
        let params = json!({"design": shown.design, "blockage": state.blower_ui.blockage});
        if let Some(reply) = command(app, state, "multiphysics.blower.build", params) {
            let bodies = reply["bodies"].as_array().map_or(0, Vec::len);
            state.notice = Some(format("multiphysics.blower_built", &[("bodies", &bodies.to_string())]));
            state.show_blower = false;
        }
    }
    ui.scope_builder(egui::UiBuilder::new().max_rect(right), |ui| views(&mut state.blower_ui, ui));
}

/// A changed fan is one of its own: runs already made keep the shape they were made with.
fn add_fan(app: &mut SolveApp, state: &mut State, from: &Variant, design: BlowerDesign) {
    let id = (1..).map(|n| format!("own_{n}")).find(|id| !state.blower_ui.fans.iter().any(|v| v.id == *id)).unwrap_or_default();
    let new = Variant { name: format("multiphysics.blower_changed_name", &[("name", &from.name), ("number", id.trim_start_matches("own_"))]), id: id.clone(), basis: String::new(), design };
    if state.blower_ui.study.is_some() {
        let directory = state.blower_ui.directory.clone();
        let Some(reply) = command(app, state, "multiphysics.blower.study.fan", json!({"directory": directory, "variant": new})) else { return };
        let before = state.blower_ui.pair[0];
        take(app, state, reply);
        state.blower_ui.pair[0] = before;
    } else {
        state.blower_ui.fans.push(new);
        state.error = None;
    }
    let own = &mut state.blower_ui;
    own.chosen.insert(id);
    own.pair[1] = own.fans.len() - 1;
}

/// The two fans, turned and zoomed together.
fn views(own: &mut BlowerUi, ui: &mut egui::Ui) {
    let t = Tokens::get();
    let body = ui.available_rect_before_wrap().shrink(t.space_4);
    let response = ui.interact(body, ui.scope_id().with("multiphysics_blower_views"), Sense::click_and_drag());
    crate::scenario::publish_rect("multiphysics:blower_views", body);
    if response.dragged() {
        let d = response.drag_delta();
        own.view.turn -= d.x * 0.01;
        own.view.tilt = (own.view.tilt + d.y * 0.01).clamp(-1.57, 1.57);
    }
    if response.hovered() {
        let scroll = ui.input(|i| i.smooth_scroll_delta().y);
        own.view.zoom = (own.view.zoom * (scroll * 0.002).exp()).clamp(0.3, 8.0);
    }
    if response.double_clicked() {
        own.view = BlowerUi::default().view;
    }
    let blockage = own.blockage;
    for side in 0..2 {
        let half = body.width() * 0.5;
        let rect = egui::Rect::from_min_size(body.min + egui::vec2(half * side as f32, 0.0), egui::vec2(half - t.space_4, body.height()));
        let Some(fan) = own.fans.get(own.pair[side]) else { continue };
        if !own.solids.iter().any(|(d, b, _)| *d == fan.design && *b == blockage) {
            let mut prisms = fan.design.impeller();
            prisms.extend(fan.design.housing());
            prisms.extend(fan.design.plates(&blockage).unwrap_or_default());
            own.solids.insert(0, (fan.design.clone(), blockage, blower::surfaces(&prisms)));
            own.solids.truncate(4);
        }
        let Some((_, _, solids)) = own.solids.iter().find(|(d, b, _)| *d == fan.design && *b == blockage) else { continue };
        let painter = ui.painter_at(rect);
        painter.rect_filled(rect, t.control_radius, t.panel);
        painter.rect_stroke(rect, t.control_radius, Stroke::new(1.0, t.border), egui::StrokeKind::Inside);
        draw(&painter, rect, solids, own.view, own.open, &t);
        let font = egui::FontId::proportional(t.font_small);
        painter.text(rect.left_top() + egui::vec2(t.space_8, t.space_8), egui::Align2::LEFT_TOP, &fan.name, font.clone(), t.text);
        let size = fan.design.outer_size();
        painter.text(rect.left_bottom() + egui::vec2(t.space_8, -t.space_8), egui::Align2::LEFT_BOTTOM, format!("{:.1} × {:.1} × {:.1} mm", size[0], size[1], size[2]), font, t.text_dim);
    }
}

fn draw(painter: &egui::Painter, rect: egui::Rect, solids: &[Surface], view: View, open: bool, t: &Tokens) {
    let ((st, ct), (sp, cp)) = (view.turn.sin_cos(), view.tilt.sin_cos());
    let scale = rect.width().min(rect.height()) / 92.0 * view.zoom;
    // Seen from above and turned: x right, y up the screen, depth towards the eye.
    let turned = |v: &[f64; 3]| {
        let (x, y, z) = (v[0] as f32 - 3.0, v[1] as f32 - 3.0, v[2] as f32 - 2.8);
        let (x, y) = (x * ct - y * st, x * st + y * ct);
        [x, y * sp + z * cp, z * sp - y * cp]
    };
    let mut faces: Vec<(f32, [Pos2; 3], Color32)> = Vec::new();
    for solid in solids {
        if open && solid.name.starts_with("Upper cover") {
            continue;
        }
        let base = if solid.name.starts_with("Hub") || solid.name.starts_with("Blade") {
            t.accent
        } else if solid.name.contains("plate") && !solid.name.starts_with("Motor") {
            t.warning
        } else {
            t.text_dim
        };
        for triangle in &solid.triangles {
            let p = triangle.map(|i| solid.vertices.get(i as usize).map(turned).unwrap_or_default());
            let (a, b) = ([p[1][0] - p[0][0], p[1][1] - p[0][1], p[1][2] - p[0][2]], [p[2][0] - p[0][0], p[2][1] - p[0][1], p[2][2] - p[0][2]]);
            let n = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
            let long = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            // Away from the eye, or no face at all.
            if long < 1e-9 || n[2] <= 0.0 {
                continue;
            }
            let light = 0.35 + 0.65 * (0.3 * n[0] + 0.5 * n[1] + 0.8 * n[2]).max(0.0) / long;
            let c = [base.r(), base.g(), base.b()].map(|v| (f32::from(v) * light.min(1.0)) as u8);
            let place = p.map(|q| rect.center() + egui::vec2(q[0], -q[1]) * scale);
            faces.push(((p[0][2] + p[1][2] + p[2][2]) / 3.0, place, Color32::from_rgb(c[0], c[1], c[2])));
        }
    }
    faces.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut mesh = egui::Mesh::default();
    for (_, p, colour) in faces {
        let at = mesh.vertices.len() as u32;
        for q in p {
            mesh.colored_vertex(q, colour);
        }
        mesh.add_triangle(at, at + 1, at + 2);
    }
    painter.add(mesh);
}

// ---------------------------------------------------------------- the runs

fn runs_page(app: &mut SolveApp, state: &mut State, ui: &mut egui::Ui) {
    ui.strong(tr("multiphysics.blower_study"));
    ui.horizontal_wrapped(|ui| {
        ui.label(tr("multiphysics.blower_folder"));
        let response = ui.add(egui::TextEdit::singleline(&mut state.blower_ui.directory).desired_width(420.0));
        crate::scenario::publish_target("multiphysics:blower_folder", response.rect);
        let named = !state.blower_ui.directory.trim().is_empty();
        if super::button(ui, "multiphysics.blower_open", "multiphysics:blower_open", named).clicked() {
            state.blower_ui.study = None;
            load(app, state, "multiphysics.blower.study.status");
        }
        if super::button(ui, "multiphysics.blower_new", "multiphysics:blower_new", named).clicked() {
            let own = &state.blower_ui;
            let name = std::path::Path::new(own.directory.trim()).file_name().map_or_else(|| tr("multiphysics.blower_title").to_string(), |n| n.to_string_lossy().into_owned());
            let params = json!({"directory": own.directory, "name": name, "variants": own.fans});
            if let Some(reply) = command(app, state, "multiphysics.blower.study.create", params) {
                take(app, state, reply);
            }
        }
    });
    hint(ui, tr("multiphysics.blower_study_hint"));
    if state.blower_ui.study.is_none() {
        return;
    }
    ui.separator();
    matrix(app, state, ui);
    ui.separator();
    batch(app, state, ui);
}

/// What to run: every combination of what is chosen here.
fn matrix(app: &mut SolveApp, state: &mut State, ui: &mut egui::Ui) {
    let own = &mut state.blower_ui;
    ui.strong(tr("multiphysics.blower_matrix"));
    ui.horizontal_wrapped(|ui| {
        for (id, name) in own.fans.iter().map(|v| (v.id.clone(), v.name.clone())).collect::<Vec<_>>() {
            if chip(ui, &format!("fan_{id}"), &name, own.chosen.contains(&id)) && !own.chosen.remove(&id) {
                own.chosen.insert(id);
            }
        }
    });
    for (side, key) in [(0, "multiphysics.blower_inlet_blocked"), (1, "multiphysics.blower_outlet_blocked")] {
        ui.horizontal(|ui| {
            ui.label(tr(key));
            for (i, s) in SHARES.iter().enumerate() {
                if chip(ui, &format!("matrix{side}_{s}"), &format!("{s:.0} %"), own.shares[side][i]) {
                    own.shares[side][i] ^= true;
                }
            }
        });
    }
    ui.horizontal(|ui| {
        ui.label(tr("multiphysics.blower_pattern"));
        for (i, p) in BlockPattern::ALL.into_iter().enumerate() {
            if chip(ui, &format!("matrix_{}", p.name()), tr(pattern_key(p)), own.patterns[i]) {
                own.patterns[i] ^= true;
            }
        }
    });
    ui.horizontal(|ui| {
        ui.label(tr("multiphysics.blower_speed"));
        ui.add(egui::DragValue::new(&mut own.rated_rpm).range(100.0..=30_000.0).speed(10.0).suffix(" rpm"));
        for (i, s) in SPEEDS.iter().enumerate() {
            if chip(ui, &format!("speed_{i}"), &format!("{:.0} %", s * 100.0), own.speeds[i]) {
                own.speeds[i] ^= true;
            }
        }
    });
    ui.horizontal_wrapped(|ui| {
        let s = &mut own.settings;
        for (key, value, range, speed) in [
            ("multiphysics.blower_cell", &mut s.cell_mm, 0.05..=2.0, 0.01),
            ("multiphysics.blower_settle", &mut s.settle_turns, 1.0..=100.0, 0.1),
            ("multiphysics.blower_measure", &mut s.measure_turns, 0.5..=100.0, 0.1),
            ("multiphysics.blower_fins", &mut s.fin_loss, 0.0..=1000.0, 0.1),
        ] {
            ui.label(tr(key));
            ui.add(egui::DragValue::new(value).range(range).speed(speed).max_decimals(3));
        }
    });
    ui.horizontal(|ui| {
        if chip(ui, "noise", tr("multiphysics.blower_noise"), own.settings.noise) {
            own.settings.noise ^= true;
        }
        if chip(ui, "write_fields", tr("multiphysics.blower_write_fields"), own.settings.fields) {
            own.settings.fields ^= true;
        }
    });
    hint(ui, tr("multiphysics.blower_noise_hint"));
    let picked = |on: &[bool], values: &[f64]| on.iter().zip(values).filter(|(on, _)| **on).map(|(_, v)| *v).collect::<Vec<f64>>();
    let (inlet, outlet) = (picked(&own.shares[0], &SHARES), picked(&own.shares[1], &SHARES));
    let rpm: Vec<f64> = picked(&own.speeds, &SPEEDS).iter().map(|s| (s * own.rated_rpm).round()).collect();
    let patterns: Vec<BlockPattern> = BlockPattern::ALL.into_iter().zip(own.patterns).filter(|(_, on)| *on).map(|(p, _)| p).collect();
    let any = !(inlet.is_empty() || outlet.is_empty() || rpm.is_empty() || patterns.is_empty() || own.chosen.is_empty());
    if super::button(ui, "multiphysics.blower_add_runs", "multiphysics:blower_add_runs", any).clicked() {
        let params = json!({"directory": own.directory, "settings": own.settings, "matrix": {
            "variants": own.chosen, "inlet": inlet, "outlet": outlet, "patterns": patterns, "rpm": rpm, "fin_loss": [own.settings.fin_loss]}});
        if let Some(reply) = command(app, state, "multiphysics.blower.study.add", params) {
            let added = reply["added"].as_array().map_or(0, Vec::len);
            load(app, state, "multiphysics.blower.study.status");
            state.notice = Some(format("multiphysics.blower_added", &[("runs", &added.to_string())]));
        }
    }
}

fn batch(app: &mut SolveApp, state: &mut State, ui: &mut egui::Ui) {
    let Some((_, status, _)) = &state.blower_ui.study else { return };
    let status = status.clone();
    let runs = status["runs"].as_array().cloned().unwrap_or_default();
    let count = |s: &str| runs.iter().filter(|r| r["state"] == s).count();
    let running = status["running"] == true;
    ui.horizontal(|ui| {
        ui.strong(tr("multiphysics.blower_batch"));
        ui.label(format("multiphysics.blower_batch_state", &[("done", &count("done").to_string()), ("all", &runs.len().to_string()), ("failed", &count("failed").to_string())]));
        let left = count("waiting") + count("running") > 0;
        if super::button(ui, "multiphysics.blower_start", "multiphysics:blower_start", !running && left && app.session.multiphysics_host_available()).clicked() {
            load(app, state, "multiphysics.blower.study.start");
            // The batch says that it runs a moment after it was started.
            if let Some((_, status, _)) = &mut state.blower_ui.study {
                status["running"] = json!(true);
            }
        }
        if super::button(ui, "multiphysics.blower_stop", "multiphysics:blower_stop", running).clicked() {
            load(app, state, "multiphysics.blower.study.stop");
        }
    });
    if !app.session.multiphysics_host_available() {
        hint(ui, tr("multiphysics.preparation_only"));
    }
    egui::Grid::new("multiphysics_blower_runs").striped(true).show(ui, |ui| {
        ui.style_mut().wrap_mode = Some(egui::TextWrapMode::Extend);
        for run in &runs {
            ui.label(run["name"].as_str().unwrap_or_default());
            let state = run["state"].as_str().unwrap_or_default();
            ui.label(tr(match state {
                "done" => "multiphysics.blower_done",
                "running" => "multiphysics.blower_running",
                "failed" => "multiphysics.blower_failed",
                _ => "multiphysics.blower_waiting",
            }));
            match state {
                "running" => {
                    ui.add(egui::ProgressBar::new(run["progress"].as_f64().unwrap_or(0.0) as f32).desired_width(140.0).show_percentage());
                }
                "failed" => {
                    ui.colored_label(Tokens::get().error, run["message"].as_str().unwrap_or_default().lines().last().unwrap_or_default());
                }
                _ => {
                    ui.label("");
                }
            }
            ui.end_row();
        }
    });
}

// ---------------------------------------------------------------- the results

/// A chart of the report on the screen, its inks in the theme's.
fn chart(ui: &mut egui::Ui, chart: &Chart) {
    let t = Tokens::get();
    ui.strong(&chart.title);
    let scale = (ui.available_width() / chart.size[0] as f32).clamp(0.5, 1.5);
    let (rect, _) = ui.allocate_exact_size(egui::vec2(chart.size[0] as f32, chart.size[1] as f32) * scale, Sense::hover());
    let painter = ui.painter_at(rect);
    let place = |p: &[f64; 2]| rect.min + egui::vec2(p[0] as f32, p[1] as f32) * scale;
    let colour = |c: &[u8; 3]| match *c {
        solidcraft_engine::multiphysics::blower_report::INK => t.text,
        solidcraft_engine::multiphysics::blower_report::DIM => t.text_dim,
        solidcraft_engine::multiphysics::blower_report::GRID => t.border,
        [255, 255, 255] => t.panel,
        [r, g, b] => Color32::from_rgb(r, g, b),
    };
    for mark in &chart.marks {
        match mark {
            Mark::Line { points, colour: c, width } => {
                painter.add(egui::Shape::line(points.iter().map(place).collect(), Stroke::new(*width as f32 * scale, colour(c))));
            }
            Mark::Fill { points, colour: c } => {
                painter.add(egui::Shape::convex_polygon(points.iter().map(place).collect(), colour(c), Stroke::NONE));
            }
            Mark::Text { at, text, size, colour: c, align } => {
                let side = if *align < 0.25 { egui::Align2::LEFT_BOTTOM } else if *align > 0.75 { egui::Align2::RIGHT_BOTTOM } else { egui::Align2::CENTER_BOTTOM };
                painter.text(place(at) + egui::vec2(0.0, 2.0 * scale), side, text, egui::FontId::proportional(*size as f32 * scale), colour(c));
            }
        }
    }
}

fn series_colour(side: usize) -> [u8; 3] {
    solidcraft_engine::multiphysics::blower_report::SERIES[side]
}

fn results_page(app: &mut SolveApp, state: &mut State, ui: &mut egui::Ui) {
    let Some((_, names, rows, reply)) = state.blower_ui.results.clone().filter(|(n, ..)| *n > 0) else {
        ui.label(tr("multiphysics.blower_no_results"));
        return;
    };
    ui.horizontal_wrapped(|ui| {
        pair_pickers(&mut state.blower_ui, ui);
        if super::button(ui, "multiphysics.blower_export", "multiphysics:blower_export", true).clicked() {
            let from = state.blower_ui.directory.trim_end_matches(['/', '\\']).to_owned();
            // The first name that is free: an export never writes over another.
            let to = (1..1000).map(|n| format!("{from}/export-{n}")).find(|to| !std::path::Path::new(to).exists()).unwrap_or_default();
            if command(app, state, "multiphysics.blower.study.export", json!({"directory": from, "to": to})).is_some() {
                state.notice = Some(format("multiphysics.blower_exported", &[("folder", &to)]));
            }
        }
    });
    let own = &state.blower_ui;
    let name = |id: &str| own.fans.iter().find(|v| v.id == id).map_or_else(|| id.to_owned(), |v| v.name.clone());
    let pair: Vec<(String, [u8; 3])> = own.pair.iter().enumerate().filter_map(|(i, at)| own.fans.get(*at).map(|v| (v.id.clone(), series_colour(i)))).collect();
    let open = |r: &Row| r.blockage.inlet == 0.0 && r.blockage.outlet == 0.0;

    let ranked: Vec<(String, f64)> = reply["ranked"].as_array().into_iter().flatten().filter_map(|r| Some((name(r["variant"].as_str()?), r["noise_at_equal_flow_db"].as_f64()?))).collect();
    let mut once: Vec<(String, f64)> = Vec::new();
    for r in ranked {
        if !once.iter().any(|(n, _)| *n == r.0) {
            once.push(r);
        }
    }
    if let Some(c) = bars(tr("multiphysics.blower_ranking"), tr("multiphysics.blower_ranking_unit"), &once) {
        chart(ui, &c);
    }
    let over = |x: &dyn Fn(&Row) -> Option<f64>, y: &dyn Fn(&Row) -> Option<f64>, pick: &dyn Fn(&Row) -> bool| -> Vec<Series> {
        pair.iter()
            .map(|(id, colour)| {
                let mut points: Vec<[f64; 2]> = rows.iter().filter(|r| r.variant == *id && pick(r)).filter_map(|r| Some([x(r)?, y(r)?])).collect();
                points.sort_by(|a, b| a[0].total_cmp(&b[0]));
                Series { name: name(id), points, colour: *colour, dots: true, line: true }
            })
            .filter(|s| !s.points.is_empty())
            .collect()
    };
    let rpm = own.rated_rpm;
    for (title, across, up, series) in [
        ("multiphysics.blower_chart_pq", "multiphysics.blower_axis_flow", "multiphysics.blower_axis_pressure", over(&|r| r.flow_m3_per_h, &|r| r.static_pressure_pa, &|r| open(r) && r.rpm == rpm)),
        ("multiphysics.blower_chart_speed", "multiphysics.blower_axis_rpm", "multiphysics.blower_axis_noise", over(&|r| Some(r.rpm), &Row::mean_dba, &open)),
        ("multiphysics.blower_chart_inlet", "multiphysics.blower_axis_inlet", "multiphysics.blower_axis_noise", over(&|r| Some(r.blockage.inlet), &Row::mean_dba, &|r| r.blockage.outlet == 0.0 && r.rpm == rpm)),
        ("multiphysics.blower_chart_cooling", "multiphysics.blower_axis_cooling", "multiphysics.blower_axis_noise", over(&|r| r.cooling_w_per_k, &Row::mean_dba, &|_| true)),
    ] {
        if let Some(c) = plot(tr(title), tr(across), tr(up), &series, false) {
            chart(ui, &c);
        }
    }
    spectra(app, state, &names, &rows, &pair, ui);
    table(&names, &rows, &reply, ui);
}

/// The two fans' spectra at one microphone; the level under the pointer is read out.
fn spectra(app: &mut SolveApp, state: &mut State, names: &[String], rows: &[Row], pair: &[(String, [u8; 3])], ui: &mut egui::Ui) {
    ui.separator();
    ui.strong(tr("multiphysics.blower_spectra"));
    let mics = microphones();
    ui.horizontal_wrapped(|ui| {
        for (i, (mic, _)) in mics.iter().enumerate() {
            if chip(ui, &format!("microphone_{i}"), tr(&format!("multiphysics.blower_microphone_{i}")), state.blower_ui.microphone == i) {
                state.blower_ui.microphone = i;
            }
            let _ = mic;
        }
    });
    let mic = mics[state.blower_ui.microphone.min(mics.len() - 1)].0;
    let mut series = Vec::new();
    for (id, colour) in pair {
        let blockage = state.blower_ui.blockage;
        // Of the runs with sound, the one with the blockage set on the fan's page, else any.
        let sound = || rows.iter().zip(names).filter(|(r, _)| r.variant == *id && !r.noise_dba.is_empty());
        let Some((row, run)) = sound().find(|(r, _)| r.blockage == blockage).or_else(|| sound().next()) else { continue };
        let key = format!("{run}|{mic}");
        if !state.blower_ui.spectra.iter().any(|(k, _)| *k == key) {
            let directory = state.blower_ui.directory.clone();
            let points = command(app, state, "multiphysics.blower.study.spectrum", json!({"directory": directory, "run": run, "microphone": mic}))
                .and_then(|r| serde_json::from_value::<Vec<[f64; 2]>>(r["points"].clone()).ok())
                .unwrap_or_default();
            state.blower_ui.spectra.push((key.clone(), points));
        }
        let points = state.blower_ui.spectra.iter().find(|(k, _)| *k == key).map(|(_, p)| p.clone()).unwrap_or_default();
        let name = state.blower_ui.fans.iter().find(|v| v.id == *id).map_or_else(|| id.clone(), |v| v.name.clone());
        let label = format!("{name}, {:.1} dB(A)", row.dba(mic).unwrap_or(f64::NAN));
        series.push(Series { name: label, points, colour: *colour, dots: false, line: true });
    }
    let Some(c) = plot(tr("multiphysics.blower_spectrum"), tr("multiphysics.blower_axis_hz"), "dB", &series, true) else {
        ui.label(tr("multiphysics.blower_no_sound"));
        return;
    };
    let before = ui.cursor().min;
    chart(ui, &c);
    let rect = egui::Rect::from_min_max(before, egui::pos2(ui.max_rect().right(), ui.cursor().min.y));
    crate::scenario::publish_rect("multiphysics:blower_spectrum", rect);
    // The plot's frame inside the drawing, as `plot` lays it out.
    let scale = (ui.available_width() / c.size[0] as f32).clamp(0.5, 1.5);
    let Some(pointer) = ui.input(|i| i.pointer.hover_pos()).filter(|p| rect.contains(*p)) else {
        ui.label(tr("multiphysics.blower_spectrum_hint"));
        return;
    };
    let (left, right) = (rect.left() + 46.0 * scale, rect.left() + (c.size[0] as f32 - 10.0) * scale);
    let all = || series.iter().flat_map(|s| s.points.iter().map(|p| p[0].log10()));
    let (low, high) = (all().fold(f64::MAX, f64::min), all().fold(f64::MIN, f64::max));
    let share = f64::from(((pointer.x - left) / (right - left)).clamp(0.0, 1.0));
    let hz = 10f64.powf(low + share * (high - low));
    ui.painter().vline(pointer.x.clamp(left, right), rect.y_range(), Stroke::new(1.0, Tokens::get().text_dim));
    let read: Vec<String> = series
        .iter()
        .filter_map(|s| s.points.iter().min_by(|a, b| (a[0] - hz).abs().total_cmp(&(b[0] - hz).abs())).map(|p| format!("{}: {:.1} dB", s.name, p[1])))
        .collect();
    ui.label(format!("{hz:.0} Hz   {}", read.join("   ")));
}

fn table(names: &[String], rows: &[Row], reply: &Value, ui: &mut egui::Ui) {
    ui.separator();
    ui.strong(tr("multiphysics.blower_all_runs"));
    hint(ui, tr("multiphysics.blower_table_hint"));
    let front: Vec<usize> = serde_json::from_value(reply["pareto"].clone()).unwrap_or_default();
    let show = |v: Option<f64>, places: usize| v.map_or_else(|| "–".into(), |v| format!("{v:.places$}"));
    egui::ScrollArea::horizontal().id_salt("multiphysics_blower_table").show(ui, |ui| {
        egui::Grid::new("multiphysics_blower_results").striped(true).show(ui, |ui| {
            ui.style_mut().wrap_mode = Some(egui::TextWrapMode::Extend);
            for key in ["run", "flow", "pressure", "power", "efficiency", "cooling", "noise", "user", "tones", "drift"] {
                ui.strong(tr(&format!("multiphysics.blower_col_{key}")));
            }
            ui.end_row();
            for (i, (row, name)) in rows.iter().zip(names).enumerate() {
                ui.label(if front.contains(&i) { format!("★ {name}") } else { name.clone() });
                for text in [
                    show(row.flow_m3_per_h, 2),
                    show(row.static_pressure_pa, 1),
                    show(row.shaft_power_w, 3),
                    show(row.efficiency_percent, 1),
                    show(row.cooling_w_per_k, 2),
                    show(row.mean_dba(), 1),
                    show(row.dba("user"), 1),
                    show(row.tone_db("user"), 1),
                    format!("{:+.1}", row.drift_percent),
                ] {
                    ui.label(text);
                }
                ui.end_row();
            }
        });
    });
}

// ---------------------------------------------------------------- the fields

fn fields_page(app: &mut SolveApp, state: &mut State, ui: &mut egui::Ui) {
    let t = Tokens::get();
    let Some((_, names, rows, _)) = state.blower_ui.results.clone() else {
        ui.label(tr("multiphysics.blower_no_results"));
        return;
    };
    ui.horizontal_wrapped(|ui| {
        pair_pickers(&mut state.blower_ui, ui);
        for (i, name) in FIELDS.iter().enumerate() {
            if chip(ui, name, tr(&format!("multiphysics.blower_{name}")), state.blower_ui.field == i) {
                state.blower_ui.field = i;
            }
        }
    });
    ui.horizontal(|ui| {
        ui.label(tr("multiphysics.blower_height"));
        // Read when let go of: each height is read from the run's file.
        let response = ui.add(egui::Slider::new(&mut state.blower_ui.height, 0.0..=1.0).step_by(0.05));
        crate::scenario::publish_target("multiphysics:blower_height", response.rect);
        if response.dragged() {
            state.blower_ui.slices.clear();
        }
    });
    if ui.input(|i| i.pointer.any_down()) && state.blower_ui.slices.is_empty() {
        return;
    }
    let field = FIELDS[state.blower_ui.field.min(FIELDS.len() - 1)];
    let blockage = state.blower_ui.blockage;
    let height = state.blower_ui.height;
    let mut shown = Vec::new();
    for side in 0..2 {
        let Some(id) = state.blower_ui.fans.get(state.blower_ui.pair[side]).map(|v| v.id.clone()) else { continue };
        let of = || rows.iter().zip(&names).filter(|(r, _)| r.variant == id);
        let runs: Vec<&String> = of().filter(|(r, _)| r.blockage == blockage).chain(of()).map(|(_, n)| n).collect();
        let mut last = Err(tr("multiphysics.blower_no_fields").to_string());
        for run in runs.into_iter().take(4) {
            let key = format!("{run}|{field}|{height:.2}");
            if !state.blower_ui.slices.iter().any(|(k, _)| *k == key) {
                let directory = state.blower_ui.directory.clone();
                let slice = match app.run("multiphysics.blower.study.field", json!({"directory": directory, "run": run, "field": field, "height": height})) {
                    Ok(reply) => {
                        let n = |k: &str| reply[k].as_u64().unwrap_or(0) as usize;
                        // Bodies are null.
                        let values = reply["values"].as_array().map(|v| v.iter().map(|v| v.as_f64().unwrap_or(f64::NAN)).collect()).unwrap_or_default();
                        Ok((n("across"), n("up"), values))
                    }
                    Err(error) => Err(error),
                };
                state.blower_ui.slices.push((key.clone(), slice));
            }
            if let Some((_, slice)) = state.blower_ui.slices.iter().find(|(k, _)| *k == key) {
                last = slice.clone().map(|s| (run.clone(), s));
                if last.is_ok() {
                    break;
                }
            }
        }
        shown.push(last);
    }
    // One scale for both, over what lies between the outermost hundredths.
    let mut all: Vec<f64> = shown.iter().flatten().flat_map(|(_, s)| s.2.iter().copied()).filter(|v| v.is_finite()).collect();
    all.sort_by(f64::total_cmp);
    let at = |share: f64| all.get((share * all.len().saturating_sub(1) as f64) as usize).copied().unwrap_or(0.0);
    let (low, high) = (at(0.01), at(0.99).max(at(0.01) + 1e-12));
    let scale = solidcraft_engine::multiphysics::results::ColorScale::default();
    let paint = |v: f64| {
        let [r, g, b] = scale.at(((v - low) / (high - low)).clamp(0.0, 1.0));
        Color32::from_rgb(r, g, b)
    };
    let half = ui.available_width() * 0.5 - t.space_8;
    ui.horizontal_top(|ui| {
        for one in &shown {
            ui.vertical(|ui| {
                ui.set_width(half);
                match one {
                    Err(why) => {
                        ui.label(why);
                    }
                    Ok((run, (across, up, values))) => {
                        ui.label(run);
                        let pixel = half / *across as f32;
                        let (rect, _) = ui.allocate_exact_size(egui::vec2(half, pixel * *up as f32), Sense::hover());
                        let mut mesh = egui::Mesh::default();
                        for (i, v) in values.iter().enumerate() {
                            let c = [i % across, up - 1 - i / across];
                            let from = rect.min + egui::vec2(c[0] as f32, c[1] as f32) * pixel;
                            let colour = if v.is_finite() { paint(*v) } else { t.text_dim };
                            mesh.add_colored_rect(egui::Rect::from_min_size(from, egui::Vec2::splat(pixel)), colour);
                        }
                        ui.painter_at(rect).add(mesh);
                    }
                }
            });
        }
    });
    if !all.is_empty() {
        let (rect, _) = ui.allocate_exact_size(egui::vec2(260.0, 12.0), Sense::hover());
        for i in 0..52 {
            let v = low + (high - low) * f64::from(i) / 51.0;
            ui.painter().rect_filled(egui::Rect::from_min_size(rect.min + egui::vec2(i as f32 * 5.0, 0.0), egui::vec2(5.0, 12.0)), 0.0, paint(v));
        }
        ui.label(format!("{low:.3} … {high:.3}   {}", tr(&format!("multiphysics.blower_{field}"))));
        hint(ui, tr("multiphysics.blower_fields_hint"));
    }
}
