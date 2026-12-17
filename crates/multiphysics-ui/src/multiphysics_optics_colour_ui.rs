//! The colours of an optical study: the cameras' pictures, the spectrum meters' curves with the
//! colour the eye sees, and a camera made from the view of the moment.
use egui::{Color32, RichText};
use serde_json::{Value, json};
use solidcraft_engine::multiphysics::Study;
use solidcraft_engine::multiphysics::optics::{ModelOptics, Picture, SpectrumResult};
use solidcraft_theme::Tokens;

use super::tr;
use crate::SolveApp;

/// A view without perspective is taken with a lens of this angle, degrees.
const FLAT_VIEW_ANGLE: f64 = 20.0;

/// Where a camera stands that shows a view: its place, what it looks at, up and the angle.
fn lens(cam: &solidcraft_viewport::Camera) -> ([f64; 3], [f64; 3], [f64; 3], f64) {
    let (_, up, back) = cam.basis();
    let (angle, distance) = if cam.fov > 0.0 {
        (cam.fov.to_degrees(), cam.distance)
    } else {
        // As far away as makes the target as tall as it is in the view.
        (FLAT_VIEW_ANGLE, cam.half_height() / (0.5 * FLAT_VIEW_ANGLE.to_radians()).tan())
    };
    let eye = cam.target + back * distance;
    ([eye.x, eye.y, eye.z], [cam.target.x, cam.target.y, cam.target.z], [up.x, up.y, up.z], angle)
}

/// What `multiphysics.optics.camera` is given to take the picture the design's view shows now.
pub(super) fn camera_of_view(app: &SolveApp, study: &Study, light: &ModelOptics) -> Value {
    let name = (1..).map(|n| format!("Camera {n}")).find(|n| light.cameras.iter().all(|c| c.name != *n)).unwrap_or_default();
    let (eye, target, up, angle) = lens(&app.cam);
    let mut params = super::optics_ui::base(study);
    for (key, value) in [("name", json!(name)), ("eye_mm", json!(eye)), ("target_mm", json!(target)), ("up", json!(up)), ("angle_deg", json!(angle))]
    {
        params[key] = value;
    }
    params
}

/// The run's pictures, as wide as the panel.
pub(super) fn pictures(textures: &mut Option<(String, Vec<(String, egui::TextureHandle)>)>, run: &str, pictures: &[Picture], ui: &mut egui::Ui) {
    if pictures.is_empty() {
        return;
    }
    let t = Tokens::get();
    if textures.as_ref().is_none_or(|(of, _)| of != run) {
        let most = ui.ctx().input(|i| i.max_texture_side);
        let upload = |p: &Picture| {
            let rgb = p.rgb().filter(|_| p.width <= most && p.height <= most)?;
            let image = egui::ColorImage::from_rgb([p.width, p.height], &rgb);
            Some((p.name.clone(), ui.ctx().load_texture(format!("multiphysics:picture:{}", p.name), image, egui::TextureOptions::LINEAR)))
        };
        *textures = Some((run.to_string(), pictures.iter().filter_map(upload).collect()));
    }
    ui.strong(tr("multiphysics.light_pictures"));
    for (name, texture) in textures.iter().flat_map(|(_, list)| list) {
        let [w, h] = texture.size();
        let width = ui.available_width().min(w as f32);
        let response = ui.add(egui::Image::new((texture.id(), egui::vec2(width, width * h as f32 / w.max(1) as f32))));
        crate::scenario::publish_rect("multiphysics:light_picture", response.rect);
        let white = pictures.iter().find(|p| p.name == *name).map_or_else(String::new, |p| {
            let unit = if p.white_unit == "cd/m2" { "cd/m²" } else { "W/(m² sr)" };
            format!(" · {}", solidcraft_ui_text::format("multiphysics.light_picture_white", &[("level", &format!("{:.3} {unit}", p.white_level))]))
        });
        ui.label(RichText::new(format!("{name}{white}")).small().color(t.text_dim));
    }
    ui.separator();
}

/// What each spectrum meter counted: its curve, and the light's colour.
pub(super) fn spectra(meters: &[SpectrumResult], ui: &mut egui::Ui) {
    if meters.is_empty() {
        return;
    }
    let t = Tokens::get();
    ui.strong(tr("multiphysics.light_spectra"));
    for s in meters {
        ui.horizontal(|ui| {
            if let Some([r, g, b]) = s.srgb {
                let (rect, _) = ui.allocate_exact_size(egui::vec2(14.0, 14.0), egui::Sense::hover());
                ui.painter().rect_filled(rect, 2.0, Color32::from_rgb(r, g, b));
            }
            ui.label(&s.name);
        });
        if s.irradiance_w_per_m2 <= 0.0 {
            ui.label(RichText::new(tr("multiphysics.light_spectrum_dark")).color(t.text_dim));
            continue;
        }
        super::plot_series(ui, &[(t.accent, s.wavelength_nm.iter().zip(&s.irradiance_w_per_m2_nm).map(|(x, y)| Some((*x, *y))).collect())]);
        ui.label(RichText::new(tr("multiphysics.light_spectrum_axes")).small().color(t.text_dim));
        let mut rows = vec![
            ("multiphysics.light_spectrum_all", format!("{:.4} W/m²", s.irradiance_w_per_m2)),
            ("multiphysics.light_spectrum_eye", super::optics_ui::lux_text(s.eye_lux)),
        ];
        if let (Some(peak), Some(mean)) = (s.peak_nm, s.mean_nm) {
            rows.push(("multiphysics.light_spectrum_peak", format!("{peak:.0} nm · {mean:.0} nm")));
        }
        if let Some([x, y]) = s.cie_xy {
            rows.push(("multiphysics.light_spectrum_cie", format!("{x:.3}, {y:.3}")));
        }
        if let Some(k) = s.colour_temperature_k {
            rows.push(("multiphysics.light_spectrum_kelvin", format!("{k:.0} K")));
        }
        if s.without_wavelength_w_per_m2 > 0.0 {
            rows.push(("multiphysics.light_spectrum_uncoloured", format!("{:.4} W/m²", s.without_wavelength_w_per_m2)));
        }
        egui::Grid::new(format!("multiphysics:light_spectrum:{}", s.name)).striped(true).show(ui, |ui| {
            for (key, value) in rows {
                ui.label(tr(key));
                ui.label(value);
                ui.end_row();
            }
        });
    }
    ui.separator();
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_flat_views_camera_shows_the_target_as_tall_as_the_view_does() {
        let flat = solidcraft_viewport::Camera::default();
        let (eye, target, _, angle) = lens(&flat);
        let distance = (0..3).map(|k| (eye[k] - target[k]).powi(2)).sum::<f64>().sqrt();
        assert!((distance * (0.5 * angle.to_radians()).tan() - flat.half_height()).abs() < 1e-9);
        let deep = solidcraft_viewport::Camera { fov: 0.7, ..flat };
        let (eye, _, _, angle) = lens(&deep);
        assert!((angle - 0.7f64.to_degrees()).abs() < 1e-12 && (eye[2] - deep.eye().z).abs() < 1e-9);
    }
}
