//! A study of electromagnets beside an X-ray tube: the tube, the coils and their currents as a
//! form, and what the run found: a slider for the current, and at it how far the focal spot moved,
//! how much the X-ray beam turned and where it lands, with the coils' resistance, heat and voltage.
//! Every change here is a `multiphysics.xray_tube.*` command.
use egui::RichText;
use serde_json::{Value, json};
use solidcraft_engine::multiphysics::Study;
use solidcraft_engine::multiphysics::tube_steering::{Coil, Setup, SteeringResult, Window, is_tube_steering};
use solidcraft_theme::Tokens;

use super::{State, command, tr};
use crate::SolveApp;

/// What a field holds.
#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Number,
    /// May be left empty.
    Optional,
    /// Numbers separated by commas.
    List,
}

/// A field of the form: its label, its place in the setup's JSON and how many of its units make
/// one of the setup's.
struct Field {
    label: &'static str,
    at: &'static str,
    unit: f64,
    kind: Kind,
}

const fn field(label: &'static str, at: &'static str, unit: f64, kind: Kind) -> Field {
    Field { label, at, unit, kind }
}

const MM: f64 = 1000.0;

const TUBE: [Field; 7] = [
    field("multiphysics.xray_kvp", "/tube/tube_kvp", 1.0, Kind::Number),
    field("multiphysics.tube_ma", "/tube/tube_ma", 1.0, Kind::Optional),
    field("multiphysics.tube_cathode", "/tube/cathode_m", MM, Kind::List),
    field("multiphysics.tube_target", "/tube/target_m", MM, Kind::List),
    field("multiphysics.tube_anode_normal", "/tube/anode_normal", 1.0, Kind::List),
    field("multiphysics.tube_accelerating", "/tube/accelerating_m", MM, Kind::Optional),
    field("multiphysics.tube_spot", "/tube/focal_spot_m", MM, Kind::List),
];
/// Within one coil.
const COIL: [Field; 12] = [
    field("multiphysics.tube_coil_center", "/center_m", MM, Kind::List),
    field("multiphysics.tube_coil_axis", "/axis", 1.0, Kind::List),
    field("multiphysics.tube_turns", "/turns", 1.0, Kind::Number),
    field("multiphysics.tube_inner_radius", "/inner_radius_m", MM, Kind::Number),
    field("multiphysics.tube_outer_radius", "/outer_radius_m", MM, Kind::Number),
    field("multiphysics.tube_coil_length", "/length_m", MM, Kind::Number),
    field("multiphysics.tube_wire", "/wire_diameter_m", MM, Kind::Optional),
    field("multiphysics.tube_current", "/current_a", 1.0, Kind::Number),
    field("multiphysics.tube_core_radius", "/core/radius_m", MM, Kind::Optional),
    field("multiphysics.tube_core_length", "/core/length_m", MM, Kind::Optional),
    field("multiphysics.tube_core_permeability", "/core/relative_permeability", 1.0, Kind::Optional),
    field("multiphysics.tube_core_saturation", "/core/saturation_t", 1.0, Kind::Optional),
];
const SWEEP: [Field; 4] = [
    field("multiphysics.tube_sweep_from", "/sweep/from", 1.0, Kind::Optional),
    field("multiphysics.tube_sweep_to", "/sweep/to", 1.0, Kind::Optional),
    field("multiphysics.tube_sweep_steps", "/sweep/steps", 1.0, Kind::Optional),
    field("multiphysics.tube_switch", "/switch_ms", 1.0, Kind::Optional),
];
const XRAYS: [Field; 6] = [
    field("multiphysics.tube_opening_center", "/aperture/center_m", MM, Kind::List),
    field("multiphysics.tube_opening_width", "/aperture/width_m", MM, Kind::Optional),
    field("multiphysics.tube_opening_height", "/aperture/height_m", MM, Kind::Optional),
    field("multiphysics.tube_detector_center", "/detector/center_m", MM, Kind::List),
    field("multiphysics.tube_detector_width", "/detector/width_m", MM, Kind::Optional),
    field("multiphysics.tube_detector_height", "/detector/height_m", MM, Kind::Optional),
];

/// The setup as typed: each field's place in the JSON and its text.
#[derive(Clone, Default, PartialEq)]
struct Form {
    texts: Vec<(String, String)>,
}

#[derive(Default)]
pub(super) struct TubeSteeringUi {
    /// The form, for the study and revision it was filled from.
    form: Option<(String, u64, Form)>,
    /// The coil whose fields are shown.
    coil: usize,
    /// The last result, for the study and run it was read for.
    result: Option<(String, String, Result<SteeringResult, String>)>,
    /// The current the results are shown for.
    current: f64,
}

pub(super) fn is_tube(study: &Study) -> bool {
    is_tube_steering(&study.case)
}

/// A number as a person writes it, without the last digits a unit's change leaves.
fn text_of(v: f64) -> String {
    ((v * 1e6).round() / 1e6).to_string()
}

fn all_fields(coils: usize) -> impl Iterator<Item = (String, &'static Field)> {
    let shared = TUBE.iter().chain(&SWEEP).chain(&XRAYS).map(|f| (f.at.to_string(), f));
    shared.chain((0..coils).flat_map(|i| COIL.iter().map(move |f| (format!("/coils/{i}{}", f.at), f))))
}

/// Puts a value at a path of object keys and list numbers, making the objects on the way.
fn put(root: &mut Value, at: &str, value: Value) {
    let mut here = root;
    for key in at.split('/').skip(1) {
        if here.is_null() {
            *here = json!({});
        }
        here = match here {
            Value::Array(list) => match key.parse::<usize>().ok().and_then(|i| list.get_mut(i)) {
                Some(next) => next,
                None => return,
            },
            Value::Object(object) => object.entry(key).or_insert(Value::Null),
            _ => return,
        };
    }
    *here = value;
}

impl Form {
    fn of(setup: &Setup) -> Self {
        let json = serde_json::to_value(setup).unwrap_or_default();
        let texts = all_fields(setup.coils.len())
            .map(|(at, f)| {
                let text = match json.pointer(&at) {
                    Some(Value::Array(list)) => list.iter().filter_map(Value::as_f64).map(|v| text_of(v * f.unit)).collect::<Vec<_>>().join(", "),
                    Some(v) => v.as_f64().map_or_else(String::new, |v| text_of(v * f.unit)),
                    None => String::new(),
                };
                (at, text)
            })
            .collect();
        Self { texts }
    }

    /// The study's setup with what was changed in the form; parts the form does not show stay.
    fn onto(&self, setup: &Setup) -> Result<Setup, String> {
        let before = Form::of(setup);
        let mut json = serde_json::to_value(setup).map_err(|e| e.to_string())?;
        for ((at, f), ((_, text), (_, old))) in all_fields(setup.coils.len()).zip(self.texts.iter().zip(&before.texts)) {
            let text = text.trim();
            if text == old.trim() {
                continue;
            }
            let wrong = || solidcraft_ui_text::format("multiphysics.xray_bad_number", &[("field", tr(f.label)), ("value", text)]);
            let number = |t: &str| t.trim().parse::<f64>().ok().filter(|v| v.is_finite()).map(|v| v / f.unit).ok_or_else(wrong);
            let value = match f.kind {
                Kind::Number => json!(number(text)?),
                _ if text.is_empty() => Value::Null,
                Kind::Optional if at.ends_with("/steps") => json!(text.parse::<usize>().map_err(|_| wrong())?),
                Kind::Optional => json!(number(text)?),
                Kind::List => json!(text.split(',').map(number).collect::<Result<Vec<_>, _>>()?),
            };
            put(&mut json, &at, value);
        }
        complete(&mut json, setup);
        serde_json::from_value(json).map_err(|e| e.to_string())
    }
}

/// Leaves out the parts whose first field was emptied, and gives new ones what the form does not ask.
fn complete(json: &mut Value, before: &Setup) {
    let blank = |json: &Value, at: &str| json.pointer(at).is_none_or(Value::is_null);
    for i in 0..before.coils.len() {
        let core = format!("/coils/{i}/core");
        if blank(json, &format!("{core}/radius_m")) {
            put(json, &core, Value::Null);
        } else if blank(json, &format!("{core}/length_m")) {
            let length = json.pointer(&format!("/coils/{i}/length_m")).cloned().unwrap_or_default();
            put(json, &format!("{core}/length_m"), length);
        }
    }
    if blank(json, "/sweep/from") || blank(json, "/sweep/to") {
        put(json, "/sweep", Value::Null);
    } else {
        if before.sweep.is_none() {
            put(json, "/sweep/coil", json!(before.coils.first().map(|c| c.name.clone())));
        }
        if blank(json, "/sweep/steps") {
            put(json, "/sweep/steps", json!(9));
        }
    }
    for (name, size) in [("aperture", [0.02, 0.004]), ("detector", [0.9, 0.04])] {
        if blank(json, &format!("/{name}/center_m")) {
            put(json, &format!("/{name}"), Value::Null);
            continue;
        }
        for (key, v) in [("width_m", size[0]), ("height_m", size[1])] {
            if blank(json, &format!("/{name}/{key}")) {
                put(json, &format!("/{name}/{key}"), json!(v));
            }
        }
        // A new one faces the target, its height along the electron beam.
        if blank(json, &format!("/{name}/normal")) {
            let center = json.pointer(&format!("/{name}/center_m")).and_then(|v| serde_json::from_value::<[f64; 3]>(v.clone()).ok());
            let minus = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
            let t = &before.tube;
            put(json, &format!("/{name}/normal"), json!(minus(t.target_m, center.unwrap_or_default())));
            put(json, &format!("/{name}/up"), json!(minus(t.cathode_m, t.target_m)));
        }
    }
}

/// A coil to start from: beside the beam's middle, facing it.
fn new_coil(setup: &Setup) -> Coil {
    let t = &setup.tube;
    let mut coil = setup.coils.last().cloned().unwrap_or_else(|| Coil {
        name: String::new(),
        center_m: [0, 1, 2].map(|k| 0.5 * (t.cathode_m[k] + t.target_m[k]) + if k == 0 { 0.065 } else { 0.0 }),
        axis: [1.0, 0.0, 0.0],
        turns: 300.0,
        inner_radius_m: 0.009,
        outer_radius_m: 0.017,
        length_m: 0.03,
        current_a: 1.0,
        core: None,
        wire_diameter_m: None,
    });
    let taken = |name: &String| setup.coils.iter().any(|c| c.name == *name);
    coil.name = (1..).map(|n| format!("Magnet {n}")).find(|n| !taken(n)).unwrap_or_default();
    coil
}

fn base(study: &Study) -> Value {
    json!({"id": study.id, "expected_revision": study.revision})
}

/// The setup as a form.
pub(super) fn setup_panel(app: &mut SolveApp, state: &mut State, study: &Study, ui: &mut egui::Ui) {
    let t = Tokens::get();
    ui.label(RichText::new(tr("multiphysics.tube_hint")).small().color(t.text_dim));
    let setup = match Setup::of(&study.case) {
        Ok(setup) => setup,
        Err(error) => {
            ui.colored_label(t.error, error.to_string());
            return;
        }
    };
    let own = &mut state.tube_steering_ui;
    if !matches!(&own.form, Some((id, revision, _)) if *id == study.id && *revision == study.revision) {
        own.form = Some((study.id.clone(), study.revision, Form::of(&setup)));
    }
    own.coil = own.coil.min(setup.coils.len().saturating_sub(1));
    let shown_coil = own.coil;
    let Some((_, _, form)) = &mut own.form else { return };
    let show = |ui: &mut egui::Ui, form: &mut Form, prefix: &str, fields: &[Field]| {
        for f in fields {
            let at = format!("{prefix}{}", f.at);
            let Some((_, text)) = form.texts.iter_mut().find(|(place, _)| *place == at) else { continue };
            crate::ui_kit::row(ui, tr(f.label), |ui| {
                let width = if f.kind == Kind::List { 140.0 } else { 64.0 };
                let response = ui.add(egui::TextEdit::singleline(text).desired_width(width));
                crate::scenario::publish_target(&format!("multiphysics:tube_field:{at}"), response.rect);
            });
        }
    };
    ui.strong(tr("multiphysics.tube_tube"));
    show(ui, form, "", &TUBE);
    ui.separator();
    ui.strong(tr("multiphysics.tube_coils"));
    let (mut pick, mut add, mut remove) = (shown_coil, false, false);
    ui.horizontal(|ui| {
        if let Some(coil) = setup.coils.get(shown_coil) {
            egui::ComboBox::from_id_salt("multiphysics:tube_coil").selected_text(&coil.name).show_ui(ui, |ui| {
                for (i, c) in setup.coils.iter().enumerate() {
                    ui.selectable_value(&mut pick, i, &c.name);
                }
            });
            remove = super::button(ui, "multiphysics.tube_remove_coil", "multiphysics:tube_remove_coil", true).clicked();
        }
        add = super::button(ui, "multiphysics.tube_add_coil", "multiphysics:tube_add_coil", true).clicked();
    });
    show(ui, form, &format!("/coils/{shown_coil}"), &COIL);
    ui.label(RichText::new(tr("multiphysics.tube_coil_hint")).small().color(t.text_dim));
    ui.separator();
    ui.strong(tr("multiphysics.tube_sweep"));
    show(ui, form, "", &SWEEP);
    ui.label(RichText::new(tr("multiphysics.tube_sweep_hint")).small().color(t.text_dim));
    ui.separator();
    ui.strong(tr("multiphysics.tube_xrays"));
    show(ui, form, "", &XRAYS);
    ui.label(RichText::new(tr("multiphysics.tube_xrays_hint")).small().color(t.text_dim));
    let form = form.clone();
    state.tube_steering_ui.coil = pick;
    let changed = form != Form::of(&setup);
    if super::button(ui, "multiphysics.model_apply", "multiphysics:tube_apply", changed).clicked() {
        match form.onto(&setup) {
            Ok(new) => {
                let mut params = base(study);
                params["setup"] = json!(new);
                command(app, state, "multiphysics.xray_tube.set", params);
            }
            Err(error) => state.error = Some(error),
        }
    } else if add {
        let coil = new_coil(&setup);
        let mut params = base(study);
        params["name"] = json!(coil.name);
        params["coil"] = json!(coil);
        if command(app, state, "multiphysics.xray_tube.coil", params).is_some() {
            state.tube_steering_ui.coil = setup.coils.len();
        }
    } else if remove && let Some(coil) = setup.coils.get(shown_coil) {
        let mut params = base(study);
        params["name"] = json!(coil.name);
        params["remove"] = json!(true);
        command(app, state, "multiphysics.xray_tube.coil", params);
    }
}

/// The latest run's result, read once per run.
fn result<'a>(app: &mut SolveApp, state: &'a mut State, study: &Study) -> Option<&'a mut TubeSteeringUi> {
    let run = study.runs.last()?.id.clone();
    let own = &mut state.tube_steering_ui;
    if !matches!(&own.result, Some((id, r, _)) if *id == study.id && *r == run) {
        let reply = app
            .run("multiphysics.xray_tube.result", json!({"id": study.id, "run_id": run}))
            .and_then(|reply| serde_json::from_value::<SteeringResult>(reply["result"].clone()).map_err(|e| e.to_string()));
        // Start at the strongest current: there the beam's turn is plain to see.
        own.current = reply.as_ref().map_or(0.0, |r| r.points.iter().map(|p| p.value).fold(f64::NEG_INFINITY, f64::max));
        own.result = Some((study.id.clone(), run, reply));
    }
    Some(own)
}

/// What the run found.
pub(super) fn results_panel(app: &mut SolveApp, state: &mut State, study: &Study, ui: &mut egui::Ui) {
    let t = Tokens::get();
    let Some(own) = result(app, state, study) else {
        ui.label(RichText::new(tr("multiphysics.tube_no_run")).color(t.text_dim));
        return;
    };
    let r = match &own.result {
        Some((_, _, Ok(r))) => r.clone(),
        Some((_, _, Err(error))) => {
            ui.colored_label(t.error, error.as_str());
            return;
        }
        None => return,
    };
    let setup = Setup::of(&study.case).ok();
    let sweep = setup.as_ref().and_then(|s| s.sweep.as_ref());
    // The values swept are amperes of one coil, or multiples of all coils' currents.
    let coil = sweep.and_then(|s| s.coil.clone());
    let (unit, axis) = if coil.is_some() { ("A", "multiphysics.tube_axis_current") } else { ("×", "multiphysics.tube_axis_factor") };
    let low = r.points.iter().map(|p| p.value).fold(f64::INFINITY, f64::min);
    let high = r.points.iter().map(|p| p.value).fold(f64::NEG_INFINITY, f64::max);
    ui.strong(match &coil {
        Some(name) => solidcraft_ui_text::format("multiphysics.tube_current_of", &[("coil", name)]),
        None => tr("multiphysics.tube_currents").to_string(),
    });
    let mut take = false;
    if low < high {
        own.current = own.current.clamp(low, high);
        let options = crate::ui_kit::Slider { format: |v| format!("{v:.2}"), ..Default::default() };
        let response = crate::ui_kit::slider(ui, &mut own.current, low..=high, options);
        crate::scenario::publish_target("multiphysics:tube_current", response.rect);
        ui.label(format!("{:.3} {unit}", own.current));
        take = coil.is_some() && super::button(ui, "multiphysics.tube_use_current", "multiphysics:tube_use_current", true).clicked();
    }
    let current = own.current;
    let p = r.at(if low < high { current } else { low });
    let table = |ui: &mut egui::Ui, id: &str, rows: &[(&str, String)]| {
        egui::Grid::new(id).striped(true).show(ui, |ui| {
            for (key, value) in rows {
                ui.label(tr(key));
                ui.label(value);
                ui.end_row();
            }
        });
    };
    let mut rows = Vec::new();
    if let Some([x, y]) = p.beam_turn_deg {
        rows.push(("multiphysics.tube_turn", format!("{x:.3}° · {y:.3}°")));
    }
    if let Some([x, y]) = p.detector_shift_m {
        rows.push(("multiphysics.tube_on_detector", format!("{:.2} · {:.2} mm", x * MM, y * MM)));
    }
    match p.shift_m {
        Some([x, y]) => rows.push(("multiphysics.tube_spot_shift", format!("{:.3} · {:.3} mm", x * MM, y * MM))),
        None => rows.push(("multiphysics.tube_spot_shift", tr("multiphysics.tube_lost").to_string())),
    }
    if let Some([w, l]) = p.spot_size_m {
        rows.push(("multiphysics.tube_spot_size", format!("{:.2} × {:.2} mm", w * MM, l * MM)));
    }
    rows.push(("multiphysics.tube_field", format!("{:.2} mT", p.peak_field_t * 1e3)));
    if p.missed_fraction > 0.0 {
        rows.push(("multiphysics.tube_missed", format!("{:.1} %", 100.0 * p.missed_fraction)));
    }
    table(ui, "multiphysics:tube_point", &rows);
    ui.label(RichText::new(tr("multiphysics.tube_result_hint")).small().color(t.text_dim));
    if low < high {
        let line = |pick: &dyn Fn(&solidcraft_engine::multiphysics::tube_steering::SteeringPoint) -> Option<f64>| {
            r.points.iter().map(|p| pick(p).map(|y| (p.value, y))).collect::<Vec<_>>()
        };
        if r.points.iter().any(|p| p.beam_turn_deg.is_some()) {
            let turn = |k: usize| line(&move |p| p.beam_turn_deg.map(|a| a[k]));
            super::plot_series(ui, &[(t.accent, turn(0)), (t.text_dim, turn(1))]);
            ui.label(RichText::new(format!("{} · {}", tr("multiphysics.tube_turn_axes"), tr(axis))).small().color(t.text_dim));
        }
        let shift = |k: usize| line(&move |p| p.shift_m.map(|a| a[k] * MM));
        super::plot_series(ui, &[(t.accent, shift(0)), (t.text_dim, shift(1))]);
        ui.label(RichText::new(format!("{} · {}", tr("multiphysics.tube_shift_axes"), tr(axis))).small().color(t.text_dim));
    }
    ui.separator();
    for c in &r.coils {
        ui.strong(&c.name);
        let mut rows = vec![
            ("multiphysics.tube_ampere_turns", format!("{:.0} A", c.ampere_turns)),
            ("multiphysics.tube_inductance", format!("{:.3} mH", c.inductance_h * 1e3)),
        ];
        for (key, value, unit) in [
            ("multiphysics.tube_resistance", c.resistance_ohm, "Ω"),
            ("multiphysics.tube_heat", c.heat_w, "W"),
            ("multiphysics.tube_density", c.current_density_a_per_mm2, "A/mm²"),
            ("multiphysics.tube_hold", c.hold_v, "V"),
            ("multiphysics.tube_switch_v", c.switch_v, "V"),
        ] {
            if let Some(v) = value {
                rows.push((key, format!("{v:.2} {unit}")));
            }
        }
        table(ui, &format!("multiphysics:tube_coil:{}", c.name), &rows);
    }
    for note in &r.notes {
        ui.label(RichText::new(note).small().color(t.text_dim));
    }
    if take && let Some(name) = coil {
        let mut params = base(study);
        params["coil"] = json!(name);
        params["current_a"] = json!((current * 1e4).round() / 1e4);
        command(app, state, "multiphysics.xray_tube.current", params);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn setup() -> Setup {
        let templates = solidcraft_engine::multiphysics::templates().unwrap();
        Setup::of(&templates.into_iter().find(|t| t.id == "xray-tube-steering").unwrap().case).unwrap()
    }

    fn typed(form: &mut Form, at: &str, text: &str) {
        form.texts.iter_mut().find(|(place, _)| place == at).unwrap().1 = text.into();
    }

    #[test]
    fn the_form_changes_what_was_typed_and_keeps_the_rest() {
        let before = setup();
        let mut form = Form::of(&before);
        assert_eq!(form.onto(&before).unwrap(), before);
        typed(&mut form, "/tube/tube_kvp", "140");
        typed(&mut form, "/coils/0/center_m", "0, -70, 30");
        typed(&mut form, "/coils/0/core/radius_m", "");
        typed(&mut form, "/detector/center_m", "");
        typed(&mut form, "/sweep/steps", "5");
        let after = form.onto(&before).unwrap();
        assert_eq!((after.tube.tube_kvp, after.coils[0].center_m), (140.0, [0.0, -0.07, 0.03]));
        assert!(after.coils[0].core.is_none() && after.detector.is_none() && after.case().is_ok());
        assert_eq!((after.sweep.unwrap().steps, &after.aperture), (5, &before.aperture));
        typed(&mut form, "/coils/0/turns", "many");
        assert!(form.onto(&before).is_err());
    }

    #[test]
    fn parts_the_study_did_not_have_are_filled_in() {
        let mut before = setup();
        (before.detector, before.sweep, before.coils[0].core) = (None, None, None);
        let mut form = Form::of(&before);
        typed(&mut form, "/detector/center_m", "0, 500, 0");
        typed(&mut form, "/sweep/from", "-1");
        typed(&mut form, "/sweep/to", "1");
        typed(&mut form, "/coils/0/core/radius_m", "5");
        let after = form.onto(&before).unwrap();
        assert!(after.case().is_ok(), "{after:?}");
        let Window { normal, width_m, .. } = after.detector.unwrap();
        assert!(normal[1] < 0.0 && width_m > 0.0);
        assert_eq!(after.sweep.unwrap().coil, Some("Magnet".into()));
        assert_eq!(after.coils[0].core.as_ref().unwrap().length_m, before.coils[0].length_m);
        assert_ne!(new_coil(&before).name, before.coils[0].name);
    }
}
