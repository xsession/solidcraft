//! The engineering database's fans: the catalogue's pressure-flow curves, scaled to the speed
//! typed by the fan laws. The Fans page of the database shows them; the fan tools of a case and of
//! a model study use the same picker to fill their curve field.
use solidcraft_engine::multiphysics::fans::{FANS, Fan, SPEED_RANGE};
use solidcraft_theme::Tokens;
use solidcraft_ui_text::tr;

/// The chosen database fan and the speed typed for it.
#[derive(Clone, Debug)]
pub(crate) struct Picker {
    pub(crate) fan: usize,
    pub(crate) rpm: String,
}

impl Default for Picker {
    fn default() -> Self {
        Self { fan: 0, rpm: FANS.first().map(|fan| rpm_text(fan.rated_rpm)).unwrap_or_default() }
    }
}

/// The fan's shown name, from the message catalog (the database's own name is English).
fn name(fan: &Fan) -> String {
    tr(&format!("multiphysics.fan_name_{}", fan.id)).to_string()
}

fn kind(fan: &Fan) -> String {
    tr(&format!("multiphysics.fan_kind_{}", fan.kind)).to_string()
}

fn rpm_text(rpm: f64) -> String {
    format!("{rpm:.0}")
}

impl Picker {
    fn chosen(&self) -> Option<&'static Fan> {
        FANS.get(self.fan)
    }

    /// The speed typed, when it is a number inside the database's speed range.
    fn speed(&self) -> Option<f64> {
        self.rpm.trim().parse::<f64>().ok().filter(|rpm| rpm.is_finite() && (SPEED_RANGE.0..=SPEED_RANGE.1).contains(rpm))
    }

    /// The chosen fan's curve at the typed speed, in m³/s and Pa.
    pub(crate) fn curve(&self) -> Option<Vec<[f64; 2]>> {
        self.chosen()?.curve_at(self.speed()?)
    }
}

/// The fan chips and the speed field; returns the scaled curve when "Use curve" is clicked.
pub(crate) fn picker(ui: &mut egui::Ui, picker: &mut Picker, salt: &str) -> Option<Vec<[f64; 2]>> {
    let t = Tokens::get();
    ui.label(egui::RichText::new(tr("multiphysics.fan_database_pick")).small().color(t.text_dim));
    choices(ui, picker, salt);
    let mut used = None;
    ui.horizontal(|ui| {
        ui.label(tr("multiphysics.fan_database_rpm"));
        let response = ui.add(egui::TextEdit::singleline(&mut picker.rpm).desired_width(t.control_height * 2.5).char_limit(8));
        crate::scenario::publish_target(&format!("multiphysics:{salt}_fan_rpm"), response.rect);
        let curve = picker.curve();
        let response = crate::ui_kit::button(ui, tr("multiphysics.fan_database_use"), crate::ui_kit::Button::Enabled(curve.is_some()));
        crate::scenario::publish_target(&format!("multiphysics:{salt}_fan_use"), response.rect);
        if response.clicked() {
            used = curve;
        }
    });
    if picker.speed().is_none() {
        ui.colored_label(t.error, speed_hint());
    }
    used
}

fn speed_hint() -> String {
    solidcraft_ui_text::format("multiphysics.fan_database_rpm_range", &[("low", &rpm_text(SPEED_RANGE.0)), ("high", &rpm_text(SPEED_RANGE.1))])
}

fn choices(ui: &mut egui::Ui, picker: &mut Picker, salt: &str) {
    ui.horizontal_wrapped(|ui| {
        for (index, fan) in FANS.iter().enumerate() {
            let response = crate::ui_kit::choice_chip(ui, &format!("multiphysics_{salt}_fan_{}", fan.id), &name(fan), picker.fan == index);
            crate::scenario::publish_target(&format!("multiphysics:{salt}_fan:{}", fan.id), response.rect);
            if response.clicked() && picker.fan != index {
                picker.fan = index;
                picker.rpm = rpm_text(fan.rated_rpm);
            }
        }
    });
}

/// The database's Fans page: the catalogue table, then the chosen fan's data and its curve at the
/// typed speed beside the rated one.
pub(crate) fn page(ui: &mut egui::Ui, picker: &mut Picker) {
    let t = Tokens::get();
    crate::multiphysics_property_grid::band(ui, tr("multiphysics.fan_database_title"));
    ui.small(tr("multiphysics.fan_database_hint"));
    ui.add_space(t.space_4);
    let shares = [0.5, 0.25, 0.25];
    crate::multiphysics_property_grid::header(
        ui,
        &[tr("multiphysics.materials_col_name"), tr("multiphysics.fan_database_diameter"), tr("multiphysics.fan_database_rated")],
        &shares,
    );
    for (index, fan) in FANS.iter().enumerate() {
        let response = crate::multiphysics_property_grid::item(
            ui,
            &[&name(fan), &format!("{:.0} mm", fan.diameter_mm), &format!("{:.0} rpm", fan.rated_rpm)],
            &shares,
            picker.fan == index,
            index % 2 == 1,
        );
        crate::scenario::publish_target(&format!("multiphysics:fan_database:{}", fan.id), response.rect);
        if response.clicked() && picker.fan != index {
            picker.fan = index;
            picker.rpm = rpm_text(fan.rated_rpm);
        }
    }
    let Some(fan) = picker.chosen() else { return };
    ui.add_space(t.space_8);
    egui::ScrollArea::vertical().id_salt("multiphysics_fan_database_detail").show(ui, |ui| {
        crate::multiphysics_property_grid::heading(ui, 0, &name(fan));
        crate::multiphysics_property_grid::row(ui, 1, tr("multiphysics.fan_database_kind"), false, |ui| ui.label(kind(fan)));
        crate::multiphysics_property_grid::row(ui, 1, tr("multiphysics.fan_database_diameter"), true, |ui| {
            ui.label(format!("{:.0} mm", fan.diameter_mm))
        });
        crate::multiphysics_property_grid::row(ui, 1, tr("multiphysics.fan_database_hub"), false, |ui| ui.label(format!("{:.0} mm", fan.hub_mm)));
        crate::multiphysics_property_grid::row(ui, 1, tr("multiphysics.fan_database_rated"), true, |ui| {
            ui.label(format!("{:.0} rpm", fan.rated_rpm))
        });
        let (response, _) = crate::multiphysics_property_grid::row(ui, 1, tr("multiphysics.fan_database_rpm"), false, |ui| {
            ui.add(egui::TextEdit::singleline(&mut picker.rpm).desired_width(t.control_height * 2.5).char_limit(8))
        });
        crate::scenario::publish_target("multiphysics:fan_database_rpm", response.rect);
        if picker.speed().is_none() {
            ui.colored_label(t.error, speed_hint());
        }
        let curve = picker.curve();
        if let Some(curve) = &curve {
            ui.add_space(t.space_4);
            plot(ui, fan.curve, curve);
            ui.add_space(t.space_4);
            let shares = [0.5, 0.5];
            crate::multiphysics_property_grid::header(ui, &[tr("multiphysics.fan_database_flow"), tr("multiphysics.fan_database_pressure")], &shares);
            for (index, [flow, pressure]) in curve.iter().enumerate() {
                crate::multiphysics_property_grid::item(ui, &[&format!("{flow:.4}"), &format!("{pressure:.1}")], &shares, false, index % 2 == 1);
            }
        }
    });
}

/// Pressure against flow: the rated curve thin and dimmed, the curve at the typed speed in the accent.
fn plot(ui: &mut egui::Ui, rated: &[[f64; 2]], scaled: &[[f64; 2]]) {
    let t = Tokens::get();
    let width = ui.available_width().min(t.control_height * 16.0);
    let (rect, _) = ui.allocate_exact_size(egui::vec2(width, width * 0.5), egui::Sense::hover());
    let painter = ui.painter_at(rect);
    painter.rect_filled(rect, t.control_radius, t.panel);
    painter.rect_stroke(rect, t.control_radius, egui::Stroke::new(1.0, t.border), egui::StrokeKind::Inside);
    let area = rect.shrink2(egui::vec2(t.space_8 * 5.0, t.space_8 * 2.0));
    let top_q = rated.iter().chain(scaled).map(|p| p[0]).fold(0.0_f64, f64::max).max(1e-9);
    let top_p = rated.iter().chain(scaled).map(|p| p[1]).fold(0.0_f64, f64::max).max(1e-9);
    let at = |p: &[f64; 2]| egui::pos2(area.left() + (p[0] / top_q) as f32 * area.width(), area.bottom() - (p[1] / top_p) as f32 * area.height());
    let axis = egui::Stroke::new(1.0, t.text_dim);
    painter.line_segment([area.left_bottom(), area.right_bottom()], axis);
    painter.line_segment([area.left_bottom(), area.left_top()], axis);
    painter.add(egui::Shape::line(rated.iter().map(at).collect(), egui::Stroke::new(1.0, t.text_dim)));
    painter.add(egui::Shape::line(scaled.iter().map(at).collect(), egui::Stroke::new(2.0, t.accent)));
    let font = egui::FontId::proportional(t.font_small);
    painter.text(area.left_top() - egui::vec2(t.space_4, 0.0), egui::Align2::RIGHT_TOP, format!("{top_p:.0} Pa"), font.clone(), t.text_dim);
    painter.text(area.right_bottom() + egui::vec2(0.0, t.space_4), egui::Align2::RIGHT_TOP, format!("{top_q:.3} m³/s"), font, t.text_dim);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_picker_scales_the_chosen_curve_and_refuses_odd_speeds() {
        let mut picker = Picker::default();
        let rated = picker.curve().unwrap_or_default();
        assert_eq!(rated.len(), FANS[0].curve.len());
        picker.rpm = "2200".into();
        let slow = picker.curve().unwrap_or_default();
        let ratio = 2200.0 / FANS[0].rated_rpm;
        assert!((slow[0][1] - FANS[0].curve[0][1] * ratio * ratio).abs() < 1e-9);
        for text in ["", "fast", "-5", "1e9", "NaN"] {
            picker.rpm = text.into();
            assert!(picker.curve().is_none(), "{text}");
        }
    }
}
