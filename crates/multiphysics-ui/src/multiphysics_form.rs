//! A form over a study's settings as JSON: rows of text fields, each with its place in the
//! settings and its unit. Only what was typed changes; settings the form does not show stay.
use serde_json::{Value, json};

use super::tr;

/// Results as a label and its value in each row, none broken over lines: a table's columns start
/// narrow, and its labels would otherwise wrap to that.
pub(super) fn results(ui: &mut egui::Ui, id: &str, rows: &[(&str, String)]) {
    egui::Grid::new(id).striped(true).show(ui, |ui| {
        ui.style_mut().wrap_mode = Some(egui::TextWrapMode::Extend);
        for (key, value) in rows {
            ui.label(tr(key));
            ui.label(value);
            ui.end_row();
        }
    });
}

/// A name nothing has yet.
pub(super) fn free_name(what: &str, taken: impl Fn(&str) -> bool) -> String {
    (1..).map(|n| format!("{what} {n}")).find(|n| !taken(n)).unwrap_or_default()
}

/// The picker of one of a list, with its buttons to add and remove: what was done.
#[derive(Default)]
pub(super) struct Picked {
    pub at: usize,
    pub add: bool,
    pub remove: bool,
}

/// `study` and `id` name the picker and its buttons for scenarios: `multiphysics:{study}_add_{id}`.
pub(super) fn picker<'a>(ui: &mut egui::Ui, study: &str, id: &str, at: usize, names: impl Iterator<Item = &'a str> + Clone) -> Picked {
    let mut out = Picked { at, ..Default::default() };
    ui.horizontal(|ui| {
        egui::ComboBox::from_id_salt(format!("multiphysics:{study}_{id}")).selected_text(names.clone().nth(at).unwrap_or_default()).show_ui(
            ui,
            |ui| {
                for (i, name) in names.clone().enumerate() {
                    ui.selectable_value(&mut out.at, i, name);
                }
            },
        );
        let many = names.clone().count() > 1;
        out.remove = super::button(ui, "multiphysics.corrosion_remove", &format!("multiphysics:{study}_remove_{id}"), many).clicked();
        out.add = super::button(ui, "multiphysics.corrosion_add", &format!("multiphysics:{study}_add_{id}"), true).clicked();
    });
    out
}

/// What a field holds.
#[derive(Clone, Copy, PartialEq)]
pub(super) enum Kind {
    Number,
    /// A number that may be left empty.
    Optional,
    /// Numbers separated by commas.
    List,
    /// A whole number that may be left empty.
    Count,
    Text,
}

/// A field of the form: its label, its place in the JSON and how many of its units make one of
/// the settings'.
pub(super) struct Field {
    pub label: &'static str,
    pub at: &'static str,
    unit: f64,
    kind: Kind,
}

pub(super) const fn field(label: &'static str, at: &'static str, unit: f64, kind: Kind) -> Field {
    Field { label, at, unit, kind }
}

/// Fields with their full places.
pub(super) type Places = Vec<(String, &'static Field)>;

/// Fields that stand under `prefix`.
pub(super) fn under(prefix: &str, fields: &'static [Field]) -> Places {
    fields.iter().map(|f| (format!("{prefix}{}", f.at), f)).collect()
}

/// A number as a person writes it, without the last digits a unit's change leaves.
pub(super) fn text_of(v: f64) -> String {
    let digits = if v == 0.0 { 0 } else { (9 - v.abs().log10().floor() as i32).clamp(0, 15) } as usize;
    let text = format!("{v:.digits$}");
    if text.contains('.') { text.trim_end_matches('0').trim_end_matches('.').to_string() } else { text }
}

/// Puts a value at a path of object keys and list numbers, making the objects on the way.
pub(super) fn put(root: &mut Value, at: &str, value: Value) {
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

/// The settings as typed: each field's place and its text.
#[derive(Clone, Default, PartialEq)]
pub(super) struct Form {
    texts: Vec<(String, String)>,
}

impl Form {
    pub fn of(settings: &Value, places: &Places) -> Self {
        let texts = places
            .iter()
            .map(|(at, f)| {
                let text = match settings.pointer(at) {
                    Some(Value::Array(list)) => list.iter().filter_map(Value::as_f64).map(|v| text_of(v * f.unit)).collect::<Vec<_>>().join(", "),
                    Some(Value::String(text)) => text.clone(),
                    Some(v) => v.as_f64().map_or_else(String::new, |v| text_of(v * f.unit)),
                    None => String::new(),
                };
                (at.clone(), text)
            })
            .collect();
        Self { texts }
    }

    /// Puts what was changed into `settings`, which the form was filled from.
    pub fn onto(&self, settings: &mut Value, places: &Places) -> Result<(), String> {
        let before = Form::of(settings, places);
        for (at, f) in places {
            let (Some(text), Some(old)) = (self.text(at), before.text(at)) else { continue };
            let text = text.trim();
            if text == old.trim() {
                continue;
            }
            let wrong = || solidcraft_ui_text::format("multiphysics.xray_bad_number", &[("field", tr(f.label)), ("value", text)]);
            let number = |t: &str| t.trim().parse::<f64>().ok().filter(|v| v.is_finite()).map(|v| v / f.unit).ok_or_else(wrong);
            let value = match f.kind {
                Kind::Text => json!(text),
                Kind::Number => json!(number(text)?),
                _ if text.is_empty() => Value::Null,
                Kind::Optional => json!(number(text)?),
                Kind::Count => json!(text.parse::<usize>().map_err(|_| wrong())?),
                Kind::List => json!(text.split(',').map(number).collect::<Result<Vec<_>, _>>()?),
            };
            put(settings, at, value);
        }
        Ok(())
    }

    fn text(&self, at: &str) -> Option<&str> {
        self.texts.iter().find(|(place, _)| place == at).map(|(_, text)| text.as_str())
    }

    pub fn text_mut(&mut self, at: &str) -> Option<&mut String> {
        self.texts.iter_mut().find(|(place, _)| place == at).map(|(_, text)| text)
    }

    /// A row for each field; `target` names them for scenarios.
    pub fn show(&mut self, ui: &mut egui::Ui, target: &str, places: &Places) {
        for (at, f) in places {
            let Some(text) = self.text_mut(at) else { continue };
            crate::ui_kit::row(ui, tr(f.label), |ui| {
                let width = if matches!(f.kind, Kind::List | Kind::Text) { 140.0 } else { 64.0 };
                let response = ui.add(egui::TextEdit::singleline(text).desired_width(width));
                crate::scenario::publish_target(&format!("multiphysics:{target}:{at}"), response.rect);
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const FIELDS: [Field; 4] = [
        field("a", "/a", 1e9, Kind::Number),
        field("b", "/deep/b", 1.0, Kind::Optional),
        field("c", "/c", 1000.0, Kind::List),
        field("n", "/name", 1.0, Kind::Text),
    ];

    #[test]
    fn what_was_typed_is_put_in_its_unit_and_the_rest_stays() {
        let before = json!({"a": 3e-12, "c": [0.0015, 2.0], "name": "x", "other": 7});
        let places = under("", &FIELDS);
        let mut form = Form::of(&before, &places);
        assert_eq!((form.text("/a"), form.text("/c"), form.text("/deep/b")), (Some("0.003"), Some("1.5, 2000"), Some("")));
        let mut same = before.clone();
        form.onto(&mut same, &places).unwrap();
        assert_eq!(same, before);
        *form.text_mut("/deep/b").unwrap() = "2.5".into();
        *form.text_mut("/c").unwrap() = "1, 2, 3".into();
        *form.text_mut("/name").unwrap() = "y".into();
        form.onto(&mut same, &places).unwrap();
        assert_eq!(same, json!({"a": 3e-12, "c": [0.001, 0.002, 0.003], "name": "y", "other": 7, "deep": {"b": 2.5}}));
        *form.text_mut("/a").unwrap() = "many".into();
        assert!(form.onto(&mut same, &places).is_err());
    }
}
