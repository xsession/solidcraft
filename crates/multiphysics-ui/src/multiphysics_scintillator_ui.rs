//! A study of X-rays in a CT detector's scintillator: the beam, the crystal pixels and the room
//! light on them as a form, and what the run found: spectrum, absorbed energy and collected light
//! by depth, crosstalk between pixels, the pixel's signal and noise, and the leaked room light
//! against them. Every change here is a `multiphysics.scintillator.*` command.
use egui::RichText;
use serde_json::{Value, json};
use solidcraft_engine::multiphysics::Study;
use solidcraft_engine::multiphysics::optics::is_optical;
use solidcraft_engine::multiphysics::scintillator::{CRYSTALS, Layer, MATERIALS, Material, ScintillatorResult, Setup, StrayLight, is_scintillator};
use solidcraft_theme::Tokens;

use super::{State, command, tr};
use crate::SolveApp;

/// The numbers of the form, in the order they are shown.
const FIELDS: [&str; 10] = [
    "multiphysics.xray_kvp",
    "multiphysics.xray_hvl",
    "multiphysics.xray_dose_rate",
    "multiphysics.xray_thickness",
    "multiphysics.xray_pitch_x",
    "multiphysics.xray_pitch_y",
    "multiphysics.xray_septum",
    "multiphysics.xray_view",
    "multiphysics.xray_stray_lux",
    "multiphysics.xray_cover",
];

/// The setup as typed.
#[derive(Clone, Default, PartialEq)]
struct Form {
    numbers: [String; 10],
    filters: String,
    object: String,
    crystal: String,
}

#[derive(Default)]
pub(super) struct ScintillatorUi {
    /// The form, for the study and revision it was filled from.
    form: Option<(String, u64, Form)>,
    /// The optical study whose room light is taken over.
    from: Option<String>,
    /// The last result, for the study and run it was read for.
    result: Option<(String, String, Result<ScintillatorResult, String>)>,
}

pub(super) fn is_xray(study: &Study) -> bool {
    is_scintillator(&study.case)
}

fn material_text(material: &Material) -> String {
    match material {
        Material::Named(name) => name.clone(),
        Material::Custom(c) => c.atoms.iter().map(|(symbol, n)| format!("{symbol}{n}")).collect(),
    }
}

fn layers_text(layers: &[Layer]) -> String {
    layers.iter().map(|l| format!("{} {}", material_text(&l.material), l.thickness_mm)).collect::<Vec<_>>().join(", ")
}

/// "aluminium 3, copper 0.1" as layers.
fn typed_layers(text: &str) -> Result<Vec<Layer>, String> {
    text.split(',')
        .map(str::trim)
        .filter(|part| !part.is_empty())
        .map(|part| {
            let (name, mm) = part.rsplit_once(char::is_whitespace).unwrap_or((part, ""));
            match mm.parse::<f64>() {
                Ok(thickness_mm) if MATERIALS.contains(&name.trim()) => {
                    Ok(Layer { material: Material::Named(name.trim().to_string()), thickness_mm })
                }
                _ => Err(solidcraft_ui_text::format("multiphysics.xray_bad_layer", &[("layer", part), ("names", &MATERIALS.join(", "))])),
            }
        })
        .collect()
}

impl Form {
    fn of(setup: &Setup) -> Self {
        let optional = |v: Option<f64>| v.map_or_else(String::new, |v| v.to_string());
        let stray = setup.stray_light.as_ref();
        Self {
            numbers: [
                optional(setup.beam.tube_kvp),
                optional(setup.beam.half_value_layer_mm_al),
                optional(setup.beam.air_kerma_mgy_per_s),
                setup.array.thickness_mm.to_string(),
                setup.array.pitch_mm[0].to_string(),
                setup.array.pitch_mm[1].to_string(),
                setup.array.septum_mm.to_string(),
                optional(setup.view_ms),
                optional(stray.map(|s| s.illuminance_lux)),
                optional(stray.and_then(|s| s.cover_transmittance)),
            ],
            filters: layers_text(&setup.beam.filters),
            object: layers_text(&setup.beam.object),
            crystal: material_text(&setup.array.crystal),
        }
    }

    /// The study's setup with what was changed in the form; parts the form does not show stay.
    fn onto(&self, setup: &Setup) -> Result<Setup, String> {
        let before = Form::of(setup);
        let mut out = setup.clone();
        let number = |at: usize| -> Result<Option<f64>, String> {
            match self.numbers[at].trim() {
                "" => Ok(None),
                text => text
                    .parse::<f64>()
                    .map(Some)
                    .map_err(|_| solidcraft_ui_text::format("multiphysics.xray_bad_number", &[("field", tr(FIELDS[at])), ("value", text)])),
            }
        };
        let needed = |at: usize, old: f64| number(at).map(|v| v.unwrap_or(old));
        out.beam.tube_kvp = number(0)?;
        out.beam.half_value_layer_mm_al = number(1)?;
        out.beam.air_kerma_mgy_per_s = number(2)?;
        out.array.thickness_mm = needed(3, setup.array.thickness_mm)?;
        out.array.pitch_mm = [needed(4, setup.array.pitch_mm[0])?, needed(5, setup.array.pitch_mm[1])?];
        out.array.septum_mm = needed(6, setup.array.septum_mm)?;
        out.view_ms = number(7)?.or(setup.view_ms);
        let cover = number(9)?;
        out.stray_light = number(8)?.filter(|lux| *lux != 0.0).map(|lux| StrayLight {
            illuminance_lux: lux,
            cover_transmittance: cover,
            luminous_efficacy_lm_per_w: setup.stray_light.as_ref().and_then(|s| s.luminous_efficacy_lm_per_w),
            wavelength_nm: setup.stray_light.as_ref().and_then(|s| s.wavelength_nm),
        });
        if self.filters != before.filters {
            out.beam.filters = typed_layers(&self.filters)?;
        }
        if self.object != before.object {
            out.beam.object = typed_layers(&self.object)?;
        }
        if self.crystal != before.crystal {
            out.array.crystal = Material::Named(self.crystal.clone());
        }
        Ok(out)
    }
}

fn base(study: &Study) -> Value {
    json!({"id": study.id, "expected_revision": study.revision})
}

/// The setup as a form.
pub(super) fn setup_panel(app: &mut SolveApp, state: &mut State, study: &Study, ui: &mut egui::Ui) {
    let t = Tokens::get();
    ui.label(RichText::new(tr("multiphysics.xray_hint")).small().color(t.text_dim));
    let setup = match Setup::of(&study.case) {
        Ok(setup) => setup,
        Err(error) => {
            ui.colored_label(t.error, error.to_string());
            return;
        }
    };
    let own = &mut state.scintillator_ui;
    if !matches!(&own.form, Some((id, revision, _)) if *id == study.id && *revision == study.revision) {
        own.form = Some((study.id.clone(), study.revision, Form::of(&setup)));
    }
    let Some((_, _, form)) = &mut own.form else { return };
    let field = |ui: &mut egui::Ui, numbers: &mut [String; 10], at: usize| {
        crate::ui_kit::row(ui, tr(FIELDS[at]), |ui| {
            let response = ui.add(egui::TextEdit::singleline(&mut numbers[at]).desired_width(64.0));
            crate::scenario::publish_target(&format!("multiphysics:xray_field_{at}"), response.rect);
        });
    };
    ui.strong(tr("multiphysics.xray_beam"));
    for at in 0..3 {
        field(ui, &mut form.numbers, at);
    }
    for (key, text) in [("multiphysics.xray_filters", &mut form.filters), ("multiphysics.xray_object", &mut form.object)] {
        crate::ui_kit::row(ui, tr(key), |ui| {
            ui.add(egui::TextEdit::singleline(text).desired_width(160.0));
        });
    }
    ui.label(RichText::new(tr("multiphysics.xray_layers_hint")).small().color(t.text_dim));
    ui.strong(tr("multiphysics.xray_array"));
    crate::ui_kit::row(ui, tr("multiphysics.xray_crystal"), |ui| {
        egui::ComboBox::from_id_salt("multiphysics:xray_crystal").selected_text(form.crystal.to_uppercase()).show_ui(ui, |ui| {
            for name in CRYSTALS {
                ui.selectable_value(&mut form.crystal, (*name).to_string(), name.to_uppercase());
            }
        });
    });
    for at in 3..8 {
        field(ui, &mut form.numbers, at);
    }
    ui.strong(tr("multiphysics.xray_stray"));
    for at in 8..10 {
        field(ui, &mut form.numbers, at);
    }
    let form = form.clone();
    if super::button(ui, "multiphysics.model_apply", "multiphysics:xray_apply", form != Form::of(&setup)).clicked() {
        match form.onto(&setup) {
            Ok(new) => {
                let mut params = base(study);
                params["beam"] = json!(new.beam);
                params["array"] = json!(new.array);
                params["stray_light"] = json!(new.stray_light.unwrap_or(StrayLight {
                    illuminance_lux: 0.0,
                    luminous_efficacy_lm_per_w: None,
                    wavelength_nm: None,
                    cover_transmittance: None
                }));
                if let Some(view) = new.view_ms {
                    params["view_ms"] = json!(view);
                }
                command(app, state, "multiphysics.scintillator.set", params);
            }
            Err(error) => state.error = Some(error),
        }
        return;
    }
    ui.separator();

    // Room light an optical study of the detector's box found.
    ui.label(RichText::new(tr("multiphysics.xray_take_hint")).small().color(t.text_dim));
    let boxes: Vec<(String, String)> = app
        .session
        .doc
        .multiphysics
        .studies
        .iter()
        .filter(|s| is_optical(&s.case) && s.case.get("room_light").is_some() && !s.runs.is_empty())
        .map(|s| (s.id.clone(), s.name.clone()))
        .collect();
    let own = &mut state.scintillator_ui;
    if !boxes.iter().any(|(id, _)| own.from.as_ref() == Some(id)) {
        own.from = boxes.first().map(|(id, _)| id.clone());
    }
    let Some(from) = &mut own.from else {
        ui.label(RichText::new(tr("multiphysics.xray_no_room_light")).color(t.text_dim));
        return;
    };
    let shown = boxes.iter().find(|(id, _)| id == from).map_or("", |(_, name)| name.as_str());
    egui::ComboBox::from_id_salt("multiphysics:xray_from").selected_text(shown).show_ui(ui, |ui| {
        for (id, name) in &boxes {
            ui.selectable_value(from, id.clone(), name);
        }
    });
    let from = from.clone();
    if super::button(ui, "multiphysics.xray_take", "multiphysics:xray_take", true).clicked() {
        let mut params = base(study);
        params["from"] = json!(from);
        command(app, state, "multiphysics.scintillator.room_light", params);
    }
}

/// The latest run's result, read once per run.
fn result<'a>(app: &mut SolveApp, state: &'a mut State, study: &Study) -> Option<&'a Result<ScintillatorResult, String>> {
    let run = study.runs.last()?.id.clone();
    let own = &mut state.scintillator_ui;
    if !matches!(&own.result, Some((id, r, _)) if *id == study.id && *r == run) {
        let reply = app
            .run("multiphysics.scintillator.result", json!({"id": study.id, "run_id": run}))
            .and_then(|reply| serde_json::from_value(reply["result"].clone()).map_err(|e| e.to_string()));
        own.result = Some((study.id.clone(), run, reply));
    }
    own.result.as_ref().map(|(_, _, reply)| reply)
}

/// What the run found.
pub(super) fn results_panel(app: &mut SolveApp, state: &mut State, study: &Study, ui: &mut egui::Ui) {
    let t = Tokens::get();
    let r = match result(app, state, study) {
        None => {
            ui.label(RichText::new(tr("multiphysics.xray_no_run")).color(t.text_dim));
            return;
        }
        Some(Err(error)) => {
            ui.colored_label(t.error, error.as_str());
            return;
        }
        Some(Ok(r)) => r.clone(),
    };
    let percent = |v: f64| format!("{:.1} %", 100.0 * v);
    let table = |ui: &mut egui::Ui, id: &str, rows: &[(&str, String)]| {
        egui::Grid::new(id).striped(true).show(ui, |ui| {
            for (key, value) in rows {
                ui.label(tr(key));
                ui.label(value);
                ui.end_row();
            }
        });
    };
    let curve = |points: &[[f64; 2]]| points.iter().map(|p| Some((p[0], p[1]))).collect::<Vec<_>>();

    // The room light against the X-rays comes first: it is what the two studies are for.
    if let Some(s) = &r.stray_light {
        ui.strong(tr("multiphysics.xray_stray"));
        let mut rows = vec![
            ("multiphysics.xray_stray_lux", super::optics_ui::lux_text(s.illuminance_lux)),
            ("multiphysics.xray_current", format!("{:.3e} nA", s.current_na)),
        ];
        if let Some(v) = s.over_xray_signal {
            rows.push(("multiphysics.xray_stray_signal", format!("{:.2e} %", 100.0 * v)));
        }
        if let Some(v) = s.shot_noise_over_xray_noise {
            rows.push(("multiphysics.xray_stray_noise", format!("{:.2e} %", 100.0 * v)));
        }
        if let Some(v) = s.lux_for_a_thousandth_of_the_signal {
            rows.push(("multiphysics.xray_stray_limit", super::optics_ui::lux_text(v)));
        }
        table(ui, "multiphysics:xray_stray", &rows);
        ui.label(RichText::new(tr("multiphysics.xray_stray_hint")).small().color(t.text_dim));
        ui.separator();
    }
    if let Some(s) = &r.signal {
        ui.strong(tr("multiphysics.xray_signal"));
        let rows = [
            ("multiphysics.xray_current", format!("{:.3} nA", s.current_na)),
            ("multiphysics.xray_photons", format!("{:.3e} 1/s", s.photons_per_pixel_s)),
            ("multiphysics.xray_electrons", format!("{:.3e} ± {:.2e}", s.electrons_per_view, s.noise_electrons_per_view)),
            ("multiphysics.xray_snr", format!("{:.1}", s.signal_to_noise)),
        ];
        table(ui, "multiphysics:xray_signal", &rows);
        ui.separator();
    }
    ui.strong(tr("multiphysics.xray_beam"));
    let rows = [
        ("multiphysics.xray_mean_open", format!("{:.1} keV", r.beam.mean_kev_without_object)),
        ("multiphysics.xray_mean_behind", format!("{:.1} keV", r.beam.mean_kev_at_detector)),
        ("multiphysics.xray_hvl", format!("{:.2}", r.beam.half_value_layer_mm_al)),
        ("multiphysics.xray_through_object", percent(r.beam.object_transmission)),
    ];
    table(ui, "multiphysics:xray_beam", &rows);
    super::plot_series(ui, &[(t.accent, curve(&r.beam.spectrum_at_detector)), (t.text_dim, curve(&r.beam.spectrum_without_object))]);
    ui.label(RichText::new(tr("multiphysics.xray_spectrum_axes")).small().color(t.text_dim));
    ui.separator();

    ui.strong(tr("multiphysics.xray_array"));
    let rows = [
        ("multiphysics.xray_stopped", percent(r.xray.interacting_fraction)),
        ("multiphysics.xray_absorbed", percent(r.xray.energy_absorbed_in_crystal)),
        ("multiphysics.xray_in_septa", percent(r.xray.energy_absorbed_in_septa)),
        ("multiphysics.xray_out_below", percent(r.xray.energy_through)),
        ("multiphysics.xray_collected", percent(r.light.collected_mean)),
        ("multiphysics.xray_crosstalk", percent(r.detector.crosstalk)),
        ("multiphysics.xray_dqe", percent(r.detector.detective_quantum_efficiency)),
    ];
    table(ui, "multiphysics:xray_array", &rows);
    super::plot_series(ui, &[(t.accent, curve(&r.xray.energy_by_depth))]);
    ui.label(RichText::new(tr("multiphysics.xray_depth_axes")).small().color(t.text_dim));
    super::plot_series(ui, &[(t.accent, curve(&r.light.collected_by_depth))]);
    ui.label(RichText::new(tr("multiphysics.xray_light_axes")).small().color(t.text_dim));
    ui.strong(tr("multiphysics.xray_by_pixel"));
    egui::Grid::new("multiphysics:xray_pixels").striped(true).show(ui, |ui| {
        // Rows run along y, upwards as the crystal's own axis does.
        for row in r.detector.signal_by_pixel.iter().rev() {
            for share in row {
                ui.label(format!("{:.2}", 100.0 * share));
            }
            ui.end_row();
        }
    });
    for note in &r.notes {
        ui.label(RichText::new(note).small().color(t.text_dim));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn setup() -> Setup {
        let templates = solidcraft_engine::multiphysics::templates().unwrap();
        Setup::of(&templates.into_iter().find(|t| t.id == "ct-scintillator").unwrap().case).unwrap()
    }

    #[test]
    fn the_form_changes_what_was_typed_and_keeps_the_rest() {
        let before = setup();
        let mut form = Form::of(&before);
        assert_eq!(form.onto(&before).unwrap(), before);
        form.numbers[0] = "140".into();
        form.numbers[8].clear();
        form.filters = "aluminium 2, titanium 0.5".into();
        let after = form.onto(&before).unwrap();
        assert_eq!((after.beam.tube_kvp, after.beam.filters.len(), after.stray_light.is_none()), (Some(140.0), 2, true));
        assert_eq!((&after.beam.object, &after.array, &after.light), (&before.beam.object, &before.array, &before.light));
        form.object = "cheese 3".into();
        assert!(form.onto(&before).is_err());
    }
}
