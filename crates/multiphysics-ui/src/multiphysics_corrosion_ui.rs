//! A study of corroding contacts: connectors, slip rings, coated terminals. The air's periods,
//! the surfaces' coatings and the contact as a form, and what the run found: the film and the
//! metal eaten over the years, and how the contact's resistance rises.
//! Every change here is a `multiphysics.corrosion.*` command.
use egui::RichText;
use serde_json::json;
use solidcraft_engine::multiphysics::Study;
use solidcraft_engine::multiphysics::contact_corrosion::{Air, Contact, CorrosionResult, Layer, Metal, Period, Setup, Surface, is_corrosion};
use solidcraft_theme::Tokens;

use super::form::{Field, Form, Kind, Places, field, text_of, under};
use super::{State, command, tr};
use crate::SolveApp;

const UM: f64 = 1e6;
const NM: f64 = 1e9;

const YEARS: &[Field] = &[field("multiphysics.corrosion_years", "/years", 1.0, Kind::Number)];
/// Within one period.
const PERIOD: &[Field] = &[
    field("multiphysics.corrosion_name", "/name", 1.0, Kind::Text),
    field("multiphysics.corrosion_days", "/days", 1.0, Kind::Number),
    field("multiphysics.corrosion_temperature", "/temperature_c", 1.0, Kind::Number),
    field("multiphysics.corrosion_humidity", "/relative_humidity_pct", 1.0, Kind::Number),
    field("multiphysics.corrosion_h2s", "/air/h2s_ppb", 1.0, Kind::Number),
    field("multiphysics.corrosion_no2", "/air/no2_ppb", 1.0, Kind::Number),
    field("multiphysics.corrosion_so2", "/air/so2_ppb", 1.0, Kind::Number),
    field("multiphysics.corrosion_hcl", "/air/hcl_ppb", 1.0, Kind::Number),
    field("multiphysics.corrosion_o3", "/air/o3_ppb", 1.0, Kind::Number),
    field("multiphysics.corrosion_salt", "/air/chloride_mg_per_m2_day", 1.0, Kind::Number),
    field("multiphysics.corrosion_rise", "/surface_rise_k", 1.0, Kind::Number),
    field("multiphysics.corrosion_current", "/current_a", 1.0, Kind::Number),
    field("multiphysics.corrosion_passes", "/passes_per_day", 1.0, Kind::Number),
];
/// Within one surface; its layers are a text of their own.
const SURFACE: [Field; 2] =
    [field("multiphysics.corrosion_name", "/name", 1.0, Kind::Text), field("multiphysics.corrosion_wear", "/wear_m_per_pass", NM, Kind::Number)];
const CONTACT: &[Field] = &[
    field("multiphysics.corrosion_force", "/contact/force_n", 1.0, Kind::Number),
    field("multiphysics.corrosion_limit", "/contact/limit_ohm", 1000.0, Kind::Optional),
    field("multiphysics.corrosion_heating", "/contact/heating_k_per_w", 1.0, Kind::Number),
    field("multiphysics.corrosion_resistivity", "/contact/film_resistivity_ohm_m", 1.0, Kind::Optional),
    field("multiphysics.corrosion_wiped", "/contact/film_wiped_m_per_pass", NM, Kind::Optional),
];

#[derive(Default)]
pub(super) struct CorrosionUi {
    /// The form and the layers' texts, for the study and revision they were filled from.
    form: Option<(String, u64, Form, Vec<String>)>,
    period: usize,
    surface: usize,
    /// The last result, for the study and run it was read for.
    result: Option<(String, String, Result<CorrosionResult, String>)>,
    /// The surface whose film is plotted.
    plotted: usize,
}

pub(super) fn is_contact(study: &Study) -> bool {
    is_corrosion(&study.case)
}

fn places(setup: &Setup) -> Places {
    let mut out = under("", YEARS);
    out.extend((0..setup.periods.len()).flat_map(|i| under(&format!("/periods/{i}"), PERIOD)));
    out.extend((0..setup.surfaces.len()).flat_map(|i| under(&format!("/surfaces/{i}"), &SURFACE)));
    if setup.contact.is_some() {
        out.extend(under("", CONTACT));
    }
    out
}

/// Layers as typed, from the outside in: `gold 0.4 300; nickel 2 60; copper` is the metal, its
/// thickness in µm and its pores per cm².
fn layers_text(layers: &[Layer]) -> String {
    let one = |l: &Layer| {
        let mut text = l.metal.id().to_string();
        if let Some(t) = l.thickness_m {
            text += &format!(" {}", text_of(t * UM));
            if l.pores_per_cm2 > 0.0 {
                text += &format!(" {}", text_of(l.pores_per_cm2));
            }
        }
        text
    };
    layers.iter().map(one).collect::<Vec<_>>().join("; ")
}

/// Reads layers as typed; a layer that keeps its place and metal keeps its rate factor.
fn layers_of(text: &str, before: &[Layer]) -> Result<Vec<Layer>, String> {
    let wrong = |part: &str| solidcraft_ui_text::format("multiphysics.corrosion_bad_layer", &[("layer", part.trim())]);
    let parts: Vec<&str> = text.split(';').filter(|p| !p.trim().is_empty()).collect();
    let mut out = Vec::new();
    for (i, part) in parts.iter().enumerate() {
        let mut words = part.split_whitespace();
        let name = words.next().unwrap_or_default().to_lowercase();
        let metal = Metal::ALL.into_iter().find(|m| m.id() == name).ok_or_else(|| wrong(part))?;
        let numbers = words.map(str::parse::<f64>).collect::<Result<Vec<_>, _>>().map_err(|_| wrong(part))?;
        let (thickness, pores) = match (numbers.as_slice(), i + 1 == parts.len()) {
            ([], true) => (None, 0.0),
            ([t], false) => (Some(t / UM), 0.0),
            ([t, p], false) => (Some(t / UM), *p),
            _ => return Err(wrong(part)),
        };
        let rate_factor = before.get(i).filter(|l| l.metal == metal).and_then(|l| l.rate_factor);
        out.push(Layer { metal, thickness_m: thickness, pores_per_cm2: pores, rate_factor });
    }
    Ok(out)
}

/// The study's settings with what was changed in the form.
fn typed(setup: &Setup, form: &Form, layers: &[String]) -> Result<Setup, String> {
    let mut json = serde_json::to_value(setup).map_err(|e| e.to_string())?;
    form.onto(&mut json, &places(setup))?;
    let mut new: Setup = serde_json::from_value(json).map_err(|e| e.to_string())?;
    for (surface, text) in new.surfaces.iter_mut().zip(layers) {
        // Digits the text does not show stay when nothing was typed.
        if *text != layers_text(&surface.layers) {
            surface.layers = layers_of(text, &surface.layers)?;
        }
    }
    // The contact follows its surfaces to their new names.
    if let Some(contact) = &mut new.contact {
        for name in &mut contact.surfaces {
            if let Some(i) = setup.surfaces.iter().position(|s| s.name == *name)
                && let Some(s) = new.surfaces.get(i)
            {
                name.clone_from(&s.name);
            }
        }
    }
    Ok(new)
}

/// A name nothing has yet.
fn free_name(what: &str, taken: impl Fn(&str) -> bool) -> String {
    (1..).map(|n| format!("{what} {n}")).find(|n| !taken(n)).unwrap_or_default()
}

fn new_period(setup: &Setup) -> Period {
    let mut p = setup.periods.last().cloned().unwrap_or(Period {
        name: String::new(),
        days: 30.0,
        temperature_c: 20.0,
        relative_humidity_pct: 50.0,
        air: Air::default(),
        outdoor: false,
        surface_rise_k: 0.0,
        current_a: 0.0,
        passes_per_day: 0.0,
    });
    p.name = free_name("Period", |n| setup.periods.iter().any(|o| o.name == n));
    p
}

fn new_surface(setup: &Setup) -> Surface {
    let layer = |metal, thickness_m, pores_per_cm2| Layer { metal, thickness_m, pores_per_cm2, rate_factor: None };
    Surface {
        name: free_name("Surface", |n| setup.surfaces.iter().any(|o| o.name == n)),
        layers: vec![layer(Metal::Tin, Some(5e-6), 0.0), layer(Metal::Copper, None, 0.0)],
        wear_m_per_pass: 0.0,
    }
}

fn new_contact(setup: &Setup) -> Option<Contact> {
    let [a, b, ..] = setup.surfaces.as_slice() else { return None };
    Some(Contact {
        surfaces: [a.name.clone(), b.name.clone()],
        force_n: 1.0,
        hardness_pa: None,
        film_broken_m: None,
        film_resistivity_ohm_m: None,
        film_breakdown_v_per_m: None,
        film_wiped_m_per_pass: None,
        heating_k_per_w: 0.0,
        limit_ohm: None,
    })
}

/// The picker of one of a list, with its buttons to add and remove: what was done.
#[derive(Default)]
struct Picked {
    at: usize,
    add: bool,
    remove: bool,
}

fn picker<'a>(ui: &mut egui::Ui, id: &str, at: usize, names: impl Iterator<Item = &'a str> + Clone) -> Picked {
    let mut out = Picked { at, ..Default::default() };
    ui.horizontal(|ui| {
        egui::ComboBox::from_id_salt(format!("multiphysics:corrosion_{id}")).selected_text(names.clone().nth(at).unwrap_or_default()).show_ui(
            ui,
            |ui| {
                for (i, name) in names.clone().enumerate() {
                    ui.selectable_value(&mut out.at, i, name);
                }
            },
        );
        let many = names.clone().count() > 1;
        out.remove = super::button(ui, "multiphysics.corrosion_remove", &format!("multiphysics:corrosion_remove_{id}"), many).clicked();
        out.add = super::button(ui, "multiphysics.corrosion_add", &format!("multiphysics:corrosion_add_{id}"), true).clicked();
    });
    out
}

/// The study's settings as a form.
pub(super) fn setup_panel(app: &mut SolveApp, state: &mut State, study: &Study, ui: &mut egui::Ui) {
    let t = Tokens::get();
    let hint = |ui: &mut egui::Ui, key: &'static str| ui.label(RichText::new(tr(key)).small().color(t.text_dim));
    hint(ui, "multiphysics.corrosion_hint");
    let setup = match Setup::of(&study.case) {
        Ok(setup) => setup,
        Err(error) => {
            ui.colored_label(t.error, error.to_string());
            return;
        }
    };
    let filled = || {
        let json = serde_json::to_value(&setup).unwrap_or_default();
        (Form::of(&json, &places(&setup)), setup.surfaces.iter().map(|s| layers_text(&s.layers)).collect::<Vec<_>>())
    };
    let own = &mut state.corrosion_ui;
    if !matches!(&own.form, Some((id, revision, ..)) if *id == study.id && *revision == study.revision) {
        let (form, layers) = filled();
        own.form = Some((study.id.clone(), study.revision, form, layers));
    }
    own.period = own.period.min(setup.periods.len().saturating_sub(1));
    own.surface = own.surface.min(setup.surfaces.len().saturating_sub(1));
    let (period, surface) = (own.period, own.surface);
    let Some((_, _, form, layers)) = &mut own.form else { return };
    // What a click changes at once, besides the form's Apply.
    let mut at_once: Option<Setup> = None;
    let change = |edit: &dyn Fn(&mut Setup)| {
        let mut new = setup.clone();
        edit(&mut new);
        Some(new)
    };

    form.show(ui, "corrosion_field", &under("", YEARS));
    ui.separator();
    ui.strong(tr("multiphysics.corrosion_air"));
    let periods = picker(ui, "period", period, setup.periods.iter().map(|p| p.name.as_str()));
    form.show(ui, "corrosion_field", &under(&format!("/periods/{period}"), PERIOD));
    if let Some(p) = setup.periods.get(period) {
        let mut outdoor = p.outdoor;
        if crate::ui_kit::checkbox(ui, tr("multiphysics.corrosion_outdoor"), &mut outdoor).changed() {
            at_once = change(&|s| s.periods[period].outdoor = outdoor);
        }
    }
    hint(ui, "multiphysics.corrosion_air_hint");
    ui.separator();
    ui.strong(tr("multiphysics.corrosion_surfaces"));
    let surfaces = picker(ui, "surface", surface, setup.surfaces.iter().map(|s| s.name.as_str()));
    form.show(ui, "corrosion_field", &under(&format!("/surfaces/{surface}"), &SURFACE));
    if let Some(text) = layers.get_mut(surface) {
        ui.label(tr("multiphysics.corrosion_layers"));
        let response = ui.add(egui::TextEdit::singleline(text).desired_width(f32::INFINITY));
        crate::scenario::publish_target("multiphysics:corrosion_layers", response.rect);
    }
    let metals = Metal::ALL.map(Metal::id).join(", ");
    ui.label(RichText::new(solidcraft_ui_text::format("multiphysics.corrosion_layers_hint", &[("metals", &metals)])).small().color(t.text_dim));
    ui.separator();
    ui.strong(tr("multiphysics.corrosion_contact"));
    match &setup.contact {
        Some(contact) => {
            for (side, name) in contact.surfaces.iter().enumerate() {
                let mut pick = name.clone();
                egui::ComboBox::from_id_salt(("multiphysics:corrosion_side", side)).selected_text(name).show_ui(ui, |ui| {
                    for s in setup.surfaces.iter().filter(|s| s.name != contact.surfaces[1 - side]) {
                        ui.selectable_value(&mut pick, s.name.clone(), &s.name);
                    }
                });
                if pick != *name {
                    at_once = change(&|s| {
                        if let Some(c) = &mut s.contact {
                            c.surfaces[side].clone_from(&pick);
                        }
                    });
                }
            }
            form.show(ui, "corrosion_field", &under("", CONTACT));
            hint(ui, "multiphysics.corrosion_contact_hint");
            if super::button(ui, "multiphysics.corrosion_no_contact", "multiphysics:corrosion_no_contact", true).clicked() {
                at_once = change(&|s| s.contact = None);
            }
        }
        None => {
            let two = setup.surfaces.len() > 1;
            if super::button(ui, "multiphysics.corrosion_add_contact", "multiphysics:corrosion_add_contact", two).clicked() {
                at_once = change(&|s| s.contact = new_contact(s));
            }
        }
    }
    if periods.add {
        at_once = change(&|s| s.periods.push(new_period(s)));
    } else if periods.remove {
        at_once = change(&|s| drop(s.periods.remove(period)));
    } else if surfaces.add {
        at_once = change(&|s| s.surfaces.push(new_surface(s)));
    } else if surfaces.remove {
        at_once = change(&|s| {
            let gone = s.surfaces.remove(surface);
            if s.contact.as_ref().is_some_and(|c| c.surfaces.contains(&gone.name)) {
                s.contact = None;
            }
        });
    }
    let (form, layers) = (form.clone(), layers.clone());
    let changed = (form.clone(), layers.clone()) != filled();
    state.corrosion_ui.period = if periods.add { setup.periods.len() } else { periods.at };
    state.corrosion_ui.surface = if surfaces.add { setup.surfaces.len() } else { surfaces.at };
    let new = if super::button(ui, "multiphysics.model_apply", "multiphysics:corrosion_apply", changed).clicked() {
        typed(&setup, &form, &layers).map(Some)
    } else {
        Ok(at_once)
    };
    match new {
        Ok(Some(new)) => {
            let params = json!({"id": study.id, "expected_revision": study.revision, "setup": new});
            command(app, state, "multiphysics.corrosion.set", params);
        }
        Ok(None) => {}
        Err(error) => state.error = Some(error),
    }
}

/// The latest run's result, read once per run.
fn result<'a>(app: &mut SolveApp, state: &'a mut State, study: &Study) -> Option<&'a mut CorrosionUi> {
    let run = study.runs.last()?.id.clone();
    let own = &mut state.corrosion_ui;
    if !matches!(&own.result, Some((id, r, _)) if *id == study.id && *r == run) {
        let reply = app
            .run("multiphysics.corrosion.result", json!({"id": study.id, "run_id": run}))
            .and_then(|reply| serde_json::from_value::<CorrosionResult>(reply["result"].clone()).map_err(|e: serde_json::Error| e.to_string()));
        own.result = Some((study.id.clone(), run, reply));
    }
    Some(own)
}

/// Days as a person says them.
fn after(days: f64) -> String {
    solidcraft_ui_text::format("multiphysics.corrosion_after_days", &[("days", &format!("{days:.0}"))])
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
    let table = |ui: &mut egui::Ui, id: &str, rows: &[(&str, String)]| {
        egui::Grid::new(id).striped(true).show(ui, |ui| {
            for (key, value) in rows {
                ui.label(tr(key));
                ui.label(value);
                ui.end_row();
            }
        });
    };
    let caption = |ui: &mut egui::Ui, key: &str| ui.label(RichText::new(tr(key)).small().color(t.text_dim));
    let line = |values: &[f64], unit: f64| r.days.iter().zip(values).map(|(d, v)| Some((*d, v * unit))).collect::<Vec<_>>();
    if let Some(c) = &r.contact {
        ui.strong(tr("multiphysics.corrosion_contact"));
        let mohm = |v: f64| format!("{:.3} mΩ", v * 1000.0);
        let mut rows = vec![
            ("multiphysics.corrosion_first", mohm(c.resistance_ohm.first().copied().unwrap_or_default())),
            ("multiphysics.corrosion_last", mohm(c.resistance_ohm.last().copied().unwrap_or_default())),
            ("multiphysics.corrosion_highest", format!("{} · {}", mohm(c.highest_ohm), after(c.highest_after_days))),
            ("multiphysics.corrosion_hottest", format!("{:.1} °C", c.hottest_c)),
            ("multiphysics.corrosion_galvanic", format!("{:.2} V", c.galvanic_v)),
        ];
        if let Some(d) = c.limit_reached_after_days {
            rows.push(("multiphysics.corrosion_failed", after(d)));
        }
        table(ui, "multiphysics:corrosion_contact", &rows);
        if c.galvanic_risk {
            ui.colored_label(t.warning, tr("multiphysics.corrosion_galvanic_risk"));
        }
        super::plot_series(ui, &[(t.accent, line(&c.resistance_ohm, 1000.0))]);
        caption(ui, "multiphysics.corrosion_resistance_axes");
        ui.separator();
    }
    ui.strong(tr("multiphysics.corrosion_surfaces"));
    own.plotted = own.plotted.min(r.surfaces.len().saturating_sub(1));
    if let Some(s) = r.surfaces.get(own.plotted) {
        egui::ComboBox::from_id_salt("multiphysics:corrosion_plotted").selected_text(&s.name).show_ui(ui, |ui| {
            for (i, s) in r.surfaces.iter().enumerate() {
                ui.selectable_value(&mut own.plotted, i, &s.name);
            }
        });
        let last = |v: &[f64]| v.last().copied().unwrap_or_default();
        let mut rows = vec![
            ("multiphysics.corrosion_film", format!("{:.1} nm", last(&s.film_m) * NM)),
            ("multiphysics.corrosion_lost", format!("{:.3} µm", last(&s.metal_lost_m) * UM)),
            ("multiphysics.corrosion_outside", s.outside_now.clone()),
        ];
        if last(&s.pore_cover) > 0.0 {
            rows.push(("multiphysics.corrosion_pores", format!("{:.1} %", last(&s.pore_cover) * 100.0)));
        }
        for d in &s.layers_gone_after_days {
            rows.push(("multiphysics.corrosion_layer_gone", after(*d)));
        }
        table(ui, "multiphysics:corrosion_surface", &rows);
        super::plot_series(ui, &[(t.accent, line(&s.film_m, NM))]);
        caption(ui, "multiphysics.corrosion_film_axes");
    }
    ui.separator();
    ui.strong(tr("multiphysics.corrosion_air"));
    egui::Grid::new("multiphysics:corrosion_periods").striped(true).show(ui, |ui| {
        for key in [
            "multiphysics.corrosion_period",
            "multiphysics.corrosion_class",
            "multiphysics.corrosion_at_surface",
            "multiphysics.corrosion_silver",
            "multiphysics.corrosion_copper",
        ] {
            caption(ui, key);
        }
        ui.end_row();
        for p in &r.periods {
            ui.label(&p.name);
            ui.label(&p.severity);
            let dew = if p.dew { format!(" · {}", tr("multiphysics.corrosion_dew")) } else { String::new() };
            ui.label(format!("{:.0} %{dew}", p.surface_humidity_pct));
            ui.label(format!("{:.0}", p.silver_film_angstrom_per_30_days));
            ui.label(format!("{:.0}", p.copper_film_angstrom_per_30_days));
            ui.end_row();
        }
    });
    caption(ui, "multiphysics.corrosion_class_hint");
    for note in &r.notes {
        ui.label(RichText::new(note).small().color(t.text_dim));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn setup() -> Setup {
        let templates = solidcraft_engine::multiphysics::templates().unwrap();
        Setup::of(&templates.into_iter().find(|t| t.id == "contact-corrosion").unwrap().case).unwrap()
    }

    #[test]
    fn coatings_are_typed_as_metal_thickness_and_pores() {
        let s = setup();
        let pin = s.surfaces.iter().find(|s| s.name == "Connector pin").unwrap();
        let text = layers_text(&pin.layers);
        assert_eq!(text, "gold 0.4 300; nickel 2 60; copper");
        for (read, kept) in layers_of(&text, &pin.layers).unwrap().iter().zip(&pin.layers) {
            assert_eq!((read.metal, read.pores_per_cm2), (kept.metal, kept.pores_per_cm2));
            assert!((read.thickness_m.unwrap_or_default() - kept.thickness_m.unwrap_or_default()).abs() < 1e-15);
        }
        for wrong in ["unobtainium 1; copper", "gold; copper", "gold 1 2 3; copper", "gold 1; copper 5", "gold thick; copper"] {
            assert!(layers_of(wrong, &[]).is_err(), "{wrong}");
        }
    }

    #[test]
    fn the_form_keeps_what_was_not_typed_and_renames_the_contacts_surface() {
        let before = setup();
        let json = serde_json::to_value(&before).unwrap();
        let mut form = Form::of(&json, &places(&before));
        let mut layers: Vec<String> = before.surfaces.iter().map(|s| layers_text(&s.layers)).collect();
        assert_eq!(typed(&before, &form, &layers).unwrap(), before);
        *form.text_mut("/surfaces/0/name").unwrap() = "Ring".into();
        *form.text_mut("/periods/1/air/h2s_ppb").unwrap() = "12".into();
        *form.text_mut("/contact/limit_ohm").unwrap() = "20".into();
        layers[0] = "gold 1; nickel 3; copper".into();
        let after = typed(&before, &form, &layers).unwrap();
        assert!(after.case().is_ok(), "{after:?}");
        assert_eq!((after.periods[1].air.h2s_ppb, after.surfaces[0].layers.len()), (12.0, 3));
        let contact = after.contact.unwrap();
        assert_eq!((contact.surfaces[0].as_str(), contact.limit_ohm), ("Ring", Some(0.02)));
    }

    #[test]
    fn what_the_buttons_add_is_a_valid_study() {
        let mut s = setup();
        s.periods.push(new_period(&s));
        s.surfaces.push(new_surface(&s));
        s.contact = new_contact(&s);
        assert!(s.case().is_ok(), "{s:?}");
    }
}
