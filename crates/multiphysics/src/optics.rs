//! Light among the loaded model's bodies: an `optics_raytrace3d` case built from the design's
//! bodies, with light sources, receivers and detector planes placed in the design (mm). For LED
//! lighting (reflectors, lenses, light guides, illuminance on a target) and infrared light
//! curtains (emitter and receiver pairs, which beams a test object breaks, crosstalk).
//!
//! The case is the companion's (`optics_raytrace3d_v1`): the bodies as closed triangle surfaces
//! in metres, each with an optical surface, traced by Monte Carlo rays. The tessellation is the
//! solver's input only. Results are read from the run's report (`optics_report.json`), its
//! detector grids (`detectors.json`) and sample rays (`ray_paths.json`); the case is in metres
//! from the design's origin, so a point in mm is the case's times 1000.
use std::collections::{BTreeMap, BTreeSet};

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::case_scene::{self, part_name};
use crate::model::{Built, ModelInput, ModelLink};
use crate::{Error, Result};

/// The companion solver of these studies.
pub const SOLVER: &str = "optics_raytrace3d";
/// The template an optical study starts from.
pub const TEMPLATE: &str = "light-curtain";
/// The companion's limits on one run (see its `raytrace3d` module).
pub const MAX_SOURCES: usize = 64;
pub const MAX_RECEIVERS: usize = 256;
pub const MAX_DETECTORS: usize = 8;
pub const MAX_DETECTOR_CELLS: usize = 65_536;
pub const MAX_RAYS: usize = 4_000_000;
pub const MAX_BOUNCES: usize = 200;
pub const MAX_PATHS: usize = 2_000;

fn lambertian() -> f64 {
    60.0
}
fn default_rays() -> usize {
    100_000
}
fn ninety() -> f64 {
    90.0
}
fn bounces() -> usize {
    50
}
fn paths() -> usize {
    200
}
fn half() -> f64 {
    0.5
}
fn is_zero(v: &f64) -> bool {
    *v == 0.0
}
fn is_false(v: &bool) -> bool {
    !*v
}

/// What a body's surface does with light.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum OpticalSurface {
    /// Absorbs all light (black, or unknown).
    #[default]
    Absorb,
    /// Reflects `reflectance` (0 to 1) like a mirror: polished metal, a metallised reflector.
    Mirror { reflectance: f64 },
    /// Reflects `reflectance` (0 to 1) evenly in all directions: white plastic, paint, paper.
    Diffuse { reflectance: f64 },
    /// A clear material of refractive index `index` (PMMA 1.49, polycarbonate 1.585, glass
    /// 1.52), whose bulk absorbs `absorption_per_m`.
    Refract {
        index: f64,
        #[serde(default, skip_serializing_if = "is_zero")]
        absorption_per_m: f64,
    },
}

impl OpticalSurface {
    fn validate(&self, body: &str) -> Result<()> {
        let fraction = |r: f64| r.is_finite() && (0.0..=1.0).contains(&r);
        match self {
            Self::Absorb => Ok(()),
            Self::Mirror { reflectance } | Self::Diffuse { reflectance } if !fraction(*reflectance) => {
                Err(bad(format!("{body}: reflectance is 0 to 1")))
            }
            Self::Refract { index, .. } if !(index.is_finite() && (1.0..=4.0).contains(index)) => {
                Err(bad(format!("{body}: the refractive index is 1 to 4")))
            }
            Self::Refract { absorption_per_m, .. } if !(absorption_per_m.is_finite() && (0.0..=1e6).contains(absorption_per_m)) => {
                Err(bad(format!("{body}: bulk absorption is 0 to 1e6 per metre")))
            }
            _ => Ok(()),
        }
    }
}

/// A light source: an LED or an infrared emitter.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelLightSource {
    pub name: String,
    /// Where it is in the design, mm.
    pub point_mm: [f64; 3],
    /// The way its beam points.
    pub direction: [f64; 3],
    /// The angle from the axis where the intensity is half the axis's, degrees (60: Lambertian,
    /// a bare LED die; a datasheet's "viewing angle" is twice this).
    #[serde(default = "lambertian")]
    pub half_angle_deg: f64,
    /// Radiant power, W.
    pub power_w: f64,
    #[serde(default = "default_rays")]
    pub rays: usize,
    /// The radius of the emitting area, mm (0: a point).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub radius_mm: f64,
    /// lm per W of its light, for lux and candela (about 300 for a white LED).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub luminous_efficacy_lm_per_w: Option<f64>,
    /// For the record (infrared curtains: 850 or 940 nm).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wavelength_nm: Option<f64>,
}

/// A receiver: a photodiode's sensitive disc.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelReceiver {
    pub name: String,
    pub point_mm: [f64; 3],
    /// The way it faces (light arrives against it).
    pub normal: [f64; 3],
    pub radius_mm: f64,
    /// It counts light within this angle of its normal, degrees.
    #[serde(default = "ninety")]
    pub half_fov_deg: f64,
    /// The source whose beam it watches (a light curtain's pair).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub paired_source: Option<String>,
}

/// A detector plane: irradiance and illuminance on a grid.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelDetector {
    pub name: String,
    pub center_mm: [f64; 3],
    /// Light is counted on the side it faces.
    pub normal: [f64; 3],
    /// The plane's height direction; its width runs along `up × normal`.
    pub up: [f64; 3],
    pub width_mm: f64,
    pub height_mm: f64,
    /// Cells across the width and the height.
    pub cells: [usize; 2],
    #[serde(default, skip_serializing_if = "is_false")]
    pub two_sided: bool,
}

/// The light of a study of the model.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelOptics {
    /// The surface of bodies without their own.
    #[serde(default)]
    pub default_surface: OpticalSurface,
    /// Surfaces of single bodies, by name.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub surfaces: BTreeMap<String, OpticalSurface>,
    /// Bodies standing for what a light curtain must detect: a second trace without them gives
    /// each receiver's clear-path power.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub test_objects: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub sources: Vec<ModelLightSource>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub receivers: Vec<ModelReceiver>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub detectors: Vec<ModelDetector>,
    #[serde(default = "bounces")]
    pub max_bounces: usize,
    /// Sample rays kept to draw in the view.
    #[serde(default = "paths")]
    pub path_rays: usize,
    /// A receiver is blocked below this fraction of its clear-path power from its pair.
    #[serde(default = "half")]
    pub switch_fraction: f64,
    #[serde(default)]
    pub seed: u64,
}

impl Default for ModelOptics {
    fn default() -> Self {
        Self {
            default_surface: OpticalSurface::Absorb,
            surfaces: BTreeMap::new(),
            test_objects: Vec::new(),
            sources: Vec::new(),
            receivers: Vec::new(),
            detectors: Vec::new(),
            max_bounces: bounces(),
            path_rays: paths(),
            switch_fraction: half(),
            seed: 0,
        }
    }
}

fn bad(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

fn name_ok(name: &str) -> bool {
    !name.trim().is_empty() && name.chars().count() <= 80 && !name.chars().any(char::is_control)
}

fn point_ok(p: &[f64; 3]) -> bool {
    p.iter().all(|v| v.is_finite() && v.abs() < 1e9)
}

fn direction_ok(d: &[f64; 3]) -> bool {
    point_ok(d) && d.iter().map(|v| v * v).sum::<f64>() > 1e-18
}

fn positive(v: f64, most: f64) -> bool {
    v.is_finite() && v > 0.0 && v <= most
}

impl ModelOptics {
    /// The settings alone; which bodies the names match is checked when the case is built.
    pub fn validate(&self) -> Result<()> {
        if self.sources.len() > MAX_SOURCES {
            return Err(bad(format!("at most {MAX_SOURCES} light sources")));
        }
        if self.receivers.len() > MAX_RECEIVERS {
            return Err(bad(format!("at most {MAX_RECEIVERS} receivers")));
        }
        if self.detectors.len() > MAX_DETECTORS {
            return Err(bad(format!("at most {MAX_DETECTORS} detector planes")));
        }
        if !(1..=MAX_BOUNCES).contains(&self.max_bounces) {
            return Err(bad(format!("light bounces 1 to {MAX_BOUNCES} times")));
        }
        if self.path_rays > MAX_PATHS {
            return Err(bad(format!("at most {MAX_PATHS} rays are kept to draw")));
        }
        if !(self.switch_fraction.is_finite() && self.switch_fraction > 0.0 && self.switch_fraction < 1.0) {
            return Err(bad("the switching fraction is between 0 and 1"));
        }
        self.default_surface.validate("the default surface")?;
        if self.surfaces.len() > crate::model::MAX_BODIES || self.test_objects.len() > crate::model::MAX_BODIES {
            return Err(bad("too many bodies named"));
        }
        for (body, surface) in &self.surfaces {
            if !name_ok(body) {
                return Err(bad("a body's name is 1 to 80 characters"));
            }
            surface.validate(body)?;
        }
        if self.test_objects.iter().any(|b| !name_ok(b)) {
            return Err(bad("a test object's name is 1 to 80 characters"));
        }
        let mut names = BTreeSet::new();
        let mut rays = 0usize;
        for s in &self.sources {
            if !name_ok(&s.name) || !names.insert(s.name.as_str()) {
                return Err(bad("light sources need different names of 1 to 80 characters"));
            }
            if !point_ok(&s.point_mm) || !direction_ok(&s.direction) {
                return Err(bad(format!("{}: a finite point and a direction", s.name)));
            }
            if !(s.half_angle_deg.is_finite() && (0.5..=89.5).contains(&s.half_angle_deg)) {
                return Err(bad(format!("{}: the half-intensity angle is 0.5 to 89.5 degrees", s.name)));
            }
            if !positive(s.power_w, 1e6) {
                return Err(bad(format!("{}: the power is above 0 W", s.name)));
            }
            if !(1..=MAX_RAYS).contains(&s.rays) {
                return Err(bad(format!("{}: 1 to {MAX_RAYS} rays", s.name)));
            }
            if !(s.radius_mm.is_finite() && (0.0..=1e6).contains(&s.radius_mm)) {
                return Err(bad(format!("{}: the radius is 0 mm or more", s.name)));
            }
            if s.luminous_efficacy_lm_per_w.is_some_and(|e| !(e.is_finite() && (0.0..=683.0).contains(&e))) {
                return Err(bad(format!("{}: the luminous efficacy is 0 to 683 lm/W", s.name)));
            }
            if s.wavelength_nm.is_some_and(|w| !positive(w, 1e5)) {
                return Err(bad(format!("{}: the wavelength is above 0 nm", s.name)));
            }
            rays = rays.saturating_add(s.rays);
        }
        if rays > MAX_RAYS {
            return Err(bad(format!("{rays} rays in all; at most {MAX_RAYS}")));
        }
        let sources = names;
        let mut names = BTreeSet::new();
        for r in &self.receivers {
            if !name_ok(&r.name) || !names.insert(r.name.as_str()) {
                return Err(bad("receivers need different names of 1 to 80 characters"));
            }
            if !point_ok(&r.point_mm) || !direction_ok(&r.normal) {
                return Err(bad(format!("{}: a finite point and a facing direction", r.name)));
            }
            if !positive(r.radius_mm, 1e6) {
                return Err(bad(format!("{}: the radius is above 0 mm", r.name)));
            }
            if !positive(r.half_fov_deg, 90.0) {
                return Err(bad(format!("{}: the field of view is 0 to 90 degrees", r.name)));
            }
            if let Some(p) = &r.paired_source
                && !sources.contains(p.as_str())
            {
                return Err(bad(format!("{}: its paired source {p} is not a light source", r.name)));
            }
        }
        let mut names = BTreeSet::new();
        let mut cells = 0usize;
        for d in &self.detectors {
            if !name_ok(&d.name) || !names.insert(d.name.as_str()) {
                return Err(bad("detector planes need different names of 1 to 80 characters"));
            }
            if !point_ok(&d.center_mm) || !direction_ok(&d.normal) || !direction_ok(&d.up) {
                return Err(bad(format!("{}: a finite centre, a normal and an up direction", d.name)));
            }
            let (n, u) = (d.normal, d.up);
            let cross = [n[1] * u[2] - n[2] * u[1], n[2] * u[0] - n[0] * u[2], n[0] * u[1] - n[1] * u[0]];
            let along = cross.iter().map(|v| v * v).sum::<f64>() / (n.iter().map(|v| v * v).sum::<f64>() * u.iter().map(|v| v * v).sum::<f64>());
            if along.is_nan() || along < 1e-6 {
                return Err(bad(format!("{}: up must not be along the normal", d.name)));
            }
            if !positive(d.width_mm, 1e9) || !positive(d.height_mm, 1e9) {
                return Err(bad(format!("{}: a size above 0 mm", d.name)));
            }
            if d.cells[0] == 0 || d.cells[1] == 0 {
                return Err(bad(format!("{}: at least one cell each way", d.name)));
            }
            cells = cells.saturating_add(d.cells[0].saturating_mul(d.cells[1]));
        }
        if cells > MAX_DETECTOR_CELLS {
            return Err(bad(format!("{cells} detector cells; at most {MAX_DETECTOR_CELLS}")));
        }
        Ok(())
    }

    /// Rays all sources emit together.
    pub fn rays(&self) -> usize {
        self.sources.iter().map(|s| s.rays).fold(0, usize::saturating_add)
    }
}

/// Whether a study's case is an optical one.
pub fn is_optical(case: &Value) -> bool {
    case.get("solver").and_then(Value::as_str) == Some(SOLVER)
}

fn m(p: &[f64; 3]) -> [f64; 3] {
    p.map(|v| v / 1000.0)
}

/// Build the optical case of `link` from the design's bodies.
pub fn build(base: &Value, link: &ModelLink, input: &ModelInput) -> Result<Built> {
    link.validate()?;
    if !is_optical(base) {
        return Err(bad("an optical study needs an optics_raytrace3d case"));
    }
    let optics = link.optics.clone().unwrap_or_default();
    optics.validate()?;
    let mut notes = Vec::new();
    let mut issues = Vec::new();
    let objects = case_scene::parse_obj(&input.obj)?;
    let mut bodies = Vec::new();
    let mut names = BTreeSet::new();
    for object in &objects {
        let name = part_name(&object.name);
        if !names.insert(name.clone()) {
            return Err(bad(format!("two bodies become {name}; rename one in the CAD model")));
        }
        let vertices: Vec<[f64; 3]> = object.vertices.iter().map(m).collect();
        bodies.push(json!({"name": name, "vertices": vertices, "triangles": object.triangles}));
    }
    let mut surfaces = serde_json::Map::new();
    for (body, surface) in &optics.surfaces {
        let name = part_name(body);
        if !names.contains(&name) {
            issues.push(format!("{body} has its own surface but is not one of the study's bodies"));
            continue;
        }
        surfaces.insert(name, json!(surface));
    }
    let mut test_objects = Vec::new();
    for body in &optics.test_objects {
        let name = part_name(body);
        if names.contains(&name) {
            test_objects.push(name);
        } else {
            issues.push(format!("the test object {body} is not one of the study's bodies"));
        }
    }
    let sources: Vec<Value> = optics
        .sources
        .iter()
        .map(|s| {
            let mut v = json!({
                "name": s.name, "position_m": m(&s.point_mm), "direction": s.direction, "half_angle_deg": s.half_angle_deg,
                "power_w": s.power_w, "rays": s.rays, "radius_m": s.radius_mm / 1000.0,
            });
            if let Some(object) = v.as_object_mut() {
                if let Some(e) = s.luminous_efficacy_lm_per_w {
                    object.insert("luminous_efficacy_lm_per_w".into(), json!(e));
                }
                if let Some(w) = s.wavelength_nm {
                    object.insert("wavelength_nm".into(), json!(w));
                }
            }
            v
        })
        .collect();
    let receivers: Vec<Value> = optics
        .receivers
        .iter()
        .map(|r| {
            let mut v = json!({"name": r.name, "position_m": m(&r.point_mm), "normal": r.normal, "radius_m": r.radius_mm / 1000.0, "half_fov_deg": r.half_fov_deg});
            if let (Some(object), Some(p)) = (v.as_object_mut(), &r.paired_source) {
                object.insert("paired_source".into(), json!(p));
            }
            v
        })
        .collect();
    let detectors: Vec<Value> = optics
        .detectors
        .iter()
        .map(|d| {
            json!({
                "name": d.name, "center_m": m(&d.center_mm), "normal": d.normal, "up": d.up,
                "width_m": d.width_mm / 1000.0, "height_m": d.height_mm / 1000.0, "cells": d.cells, "two_sided": d.two_sided,
            })
        })
        .collect();
    if optics.sources.is_empty() {
        notes.push("add a light source before running".into());
    }
    if !test_objects.is_empty() && optics.receivers.iter().all(|r| r.paired_source.is_none()) {
        notes.push("test objects only tell which beams they break when receivers are paired with sources".into());
    }
    let rays = optics.rays();
    notes.push(format!(
        "{rays} rays from {} sources{}; a count of N rays varies by about 1/√N",
        optics.sources.len(),
        if test_objects.is_empty() || optics.receivers.is_empty() { "" } else { ", traced with and without the test objects" }
    ));
    let mut case = base.clone();
    if let Some(object) = case.as_object_mut() {
        object.retain(|k, _| k == "solver");
        object.insert("solver".into(), json!(SOLVER));
        object.insert("bodies".into(), Value::Array(bodies));
        object.insert("default_surface".into(), json!(optics.default_surface));
        object.insert("surfaces".into(), Value::Object(surfaces));
        object.insert("test_objects".into(), json!(test_objects));
        object.insert("sources".into(), Value::Array(sources));
        object.insert("receivers".into(), Value::Array(receivers));
        object.insert("detectors".into(), Value::Array(detectors));
        object.insert("max_bounces".into(), json!(optics.max_bounces));
        object.insert("path_rays".into(), json!(optics.path_rays));
        object.insert("switch_fraction".into(), json!(optics.switch_fraction));
        object.insert("seed".into(), json!(optics.seed));
    }
    if let Err(error) = crate::validate_case(&case) {
        issues.push(error.to_string());
    }
    Ok(Built { case, digest: input.digest(link)?, origin_mm: [0.0; 3], placed: Vec::new(), solid_fraction: 1.0, fluid_regions: 1, notes, issues })
}

// ---------------------------------------------------------------- results

/// What one receiver got.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct ReceiverResult {
    pub name: String,
    pub power_w: f64,
    pub irradiance_w_per_m2: f64,
    /// Power from each source, W.
    pub from_sources: BTreeMap<String, f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub paired_source: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub paired_power_w: Option<f64>,
    /// The other sources' power over the paired source's.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub crosstalk: Option<f64>,
    /// Without the test objects, W.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub clear_power_w: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub clear_paired_power_w: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fraction_of_clear: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub blocked: Option<bool>,
}

/// A detector plane's figures.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct DetectorResult {
    pub name: String,
    pub cells: [usize; 2],
    pub power_w: f64,
    pub peak_w_per_m2: f64,
    pub mean_w_per_m2: f64,
    pub min_w_per_m2: f64,
    /// The weakest cell over the mean.
    pub uniformity: f64,
    /// Where the light falls on average, in the design (mm).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub centroid_mm: Option<[f64; 3]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub peak_lux: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mean_lux: Option<f64>,
}

/// Light leaving the scene by direction, averaged over azimuth about `axis`.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct FarFieldResult {
    pub axis: [f64; 3],
    pub angle_deg: Vec<f64>,
    pub intensity_w_per_sr: Vec<f64>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub intensity_cd: Vec<f64>,
    pub peak_w_per_sr: f64,
    pub peak_angle_deg: f64,
    /// The full angle within half the peak intensity, degrees.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub beam_angle_deg: Option<f64>,
    /// The full angle within a tenth of it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub field_angle_deg: Option<f64>,
    pub power_w: f64,
}

/// What an optical run found.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct OpticsResult {
    pub emitted_w: f64,
    pub escaped_w: f64,
    /// Still bouncing at the bounce limit, or too weak to follow.
    pub lost_w: f64,
    /// Per body, W: the heat the light leaves in it.
    pub absorbed_w: BTreeMap<String, f64>,
    pub receivers: Vec<ReceiverResult>,
    /// Receivers whose beam a test object breaks.
    pub blocked: Vec<String>,
    pub detectors: Vec<DetectorResult>,
    pub far_field: FarFieldResult,
    pub notes: Vec<String>,
}

/// A detector's grid, in the design (mm); row `j` of `cells[1]` runs along `up`.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct DetectorMap {
    pub name: String,
    pub center_mm: [f64; 3],
    /// Unit vectors along the width and the height.
    pub across: [f64; 3],
    pub up: [f64; 3],
    pub width_mm: f64,
    pub height_mm: f64,
    pub cells: [usize; 2],
    pub irradiance_w_per_m2: Vec<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub illuminance_lux: Option<Vec<f64>>,
}

/// A sample ray, in the design (mm).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct RayPath {
    pub source: String,
    pub points_mm: Vec<[f64; 3]>,
    /// `escaped`, `absorbed` (by `body`) or `lost`.
    pub end: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub body: Option<String>,
}

fn number(value: &Value, key: &str) -> Result<f64> {
    value.get(key).and_then(Value::as_f64).filter(|v| v.is_finite()).ok_or_else(|| bad(format!("the optical report has no {key}")))
}

fn point(value: Option<&Value>) -> Option<[f64; 3]> {
    let a = value?.as_array()?;
    if a.len() != 3 {
        return None;
    }
    let v: Vec<f64> = a.iter().filter_map(Value::as_f64).filter(|v| v.is_finite()).collect();
    (v.len() == 3).then(|| [v[0], v[1], v[2]])
}

fn mm(p: [f64; 3]) -> [f64; 3] {
    p.map(|v| v * 1000.0)
}

fn rows<T: for<'de> Deserialize<'de>>(report: &Value, key: &str) -> Result<Vec<T>> {
    serde_json::from_value(report.get(key).cloned().unwrap_or(Value::Array(vec![]))).map_err(|e| bad(format!("the optical report's {key}: {e}")))
}

/// Read a run's `optics_report.json`.
pub fn read_report(text: &str) -> Result<OpticsResult> {
    let report = crate::parse_json(text)?;
    let receivers: Vec<ReceiverResult> = rows(&report, "receivers")?;
    let mut detectors: Vec<DetectorResult> = Vec::new();
    for row in report.get("detectors").and_then(Value::as_array).into_iter().flatten() {
        let mut d: DetectorResult = serde_json::from_value(row.clone()).map_err(|e| bad(format!("the optical report's detectors: {e}")))?;
        d.centroid_mm = point(row.get("centroid_m")).map(mm);
        detectors.push(d);
    }
    let far_field: FarFieldResult = serde_json::from_value(report.get("far_field").cloned().unwrap_or(Value::Null))
        .map_err(|e| bad(format!("the optical report's far field: {e}")))?;
    if far_field.angle_deg.len() != far_field.intensity_w_per_sr.len() {
        return Err(bad("the optical report's far field has angles and intensities of different lengths"));
    }
    let absorbed_w: BTreeMap<String, f64> = serde_json::from_value(report.get("absorbed_w").cloned().unwrap_or(json!({})))
        .map_err(|e| bad(format!("the optical report's absorbed power: {e}")))?;
    let strings = |key: &str| -> Vec<String> {
        report.get(key).and_then(Value::as_array).into_iter().flatten().filter_map(Value::as_str).map(str::to_owned).collect()
    };
    Ok(OpticsResult {
        emitted_w: number(&report, "emitted_w")?,
        escaped_w: number(&report, "escaped_w")?,
        lost_w: number(&report, "lost_w")?,
        absorbed_w,
        receivers,
        blocked: strings("blocked"),
        detectors,
        far_field,
        notes: strings("notes"),
    })
}

/// Read a run's `detectors.json`.
pub fn read_maps(text: &str) -> Result<Vec<DetectorMap>> {
    let value = crate::parse_json(text)?;
    let mut maps = Vec::new();
    for row in value.as_array().ok_or_else(|| bad("the detector grids are not a list"))? {
        let get = |key: &str| point(row.get(key)).ok_or_else(|| bad(format!("a detector grid has no {key}")));
        let cells: [usize; 2] =
            serde_json::from_value(row.get("cells").cloned().unwrap_or(Value::Null)).map_err(|_| bad("a detector grid has no cells"))?;
        let values = |key: &str| -> Option<Vec<f64>> {
            let v: Vec<f64> = row.get(key)?.as_array()?.iter().map(|v| v.as_f64().filter(|v| v.is_finite())).collect::<Option<_>>()?;
            Some(v)
        };
        let count = cells[0]
            .checked_mul(cells[1])
            .filter(|n| *n > 0 && *n <= MAX_DETECTOR_CELLS)
            .ok_or_else(|| bad("a detector grid's size is out of range"))?;
        let irradiance = values("irradiance_w_per_m2").filter(|v| v.len() == count).ok_or_else(|| bad("a detector grid's values do not fill it"))?;
        let illuminance = values("illuminance_lux").filter(|v| v.len() == count);
        maps.push(DetectorMap {
            name: row.get("name").and_then(Value::as_str).unwrap_or_default().to_owned(),
            center_mm: mm(get("center_m")?),
            across: get("across")?,
            up: get("up")?,
            width_mm: number(row, "width_m")? * 1000.0,
            height_mm: number(row, "height_m")? * 1000.0,
            cells,
            irradiance_w_per_m2: irradiance,
            illuminance_lux: illuminance,
        });
    }
    Ok(maps)
}

/// Read a run's `ray_paths.json`.
pub fn read_paths(text: &str) -> Result<Vec<RayPath>> {
    let value = crate::parse_json(text)?;
    let mut paths = Vec::new();
    for row in value.as_array().ok_or_else(|| bad("the ray paths are not a list"))?.iter().take(MAX_PATHS) {
        let points: Vec<[f64; 3]> =
            row.get("points").and_then(Value::as_array).into_iter().flatten().filter_map(|p| point(Some(p))).map(mm).collect();
        if points.len() < 2 {
            continue;
        }
        paths.push(RayPath {
            source: row.get("source").and_then(Value::as_str).unwrap_or_default().to_owned(),
            points_mm: points,
            end: row.get("end").and_then(Value::as_str).unwrap_or("lost").to_owned(),
            body: row.get("body").and_then(Value::as_str).map(str::to_owned),
        });
    }
    Ok(paths)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{Analysis, ModelInput};

    /// A 100 mm cube from the origin, as the OBJ export writes it.
    fn cube() -> ModelInput {
        let mut obj = String::from("o Lens Body\n");
        for i in 0..8 {
            obj += &format!("v {} {} {}\n", (i & 1) * 100, ((i >> 1) & 1) * 100, ((i >> 2) & 1) * 100);
        }
        for f in ["1 3 4", "1 4 2", "5 6 8", "5 8 7", "1 2 6", "1 6 5", "3 7 8", "3 8 4", "1 5 7", "1 7 3", "2 4 8", "2 8 6"] {
            obj += &format!("f {f}\n");
        }
        ModelInput { obj, bounds_mm: [[0.0; 3], [100.0; 3]], volume_mm3: 1e6, faces: vec![], porous_boxes: vec![] }
    }

    fn base() -> Value {
        crate::templates().unwrap().into_iter().find(|t| t.id == TEMPLATE).unwrap().case
    }

    fn link(optics: ModelOptics) -> ModelLink {
        ModelLink { analysis: Analysis::External, optics: Some(optics), ..Default::default() }
    }

    fn light() -> ModelOptics {
        ModelOptics {
            surfaces: BTreeMap::from([("Lens Body".into(), OpticalSurface::Refract { index: 1.49, absorption_per_m: 0.0 })]),
            test_objects: vec![],
            sources: vec![ModelLightSource {
                name: "led".into(),
                point_mm: [50.0, 50.0, -10.0],
                direction: [0.0, 0.0, 1.0],
                half_angle_deg: 60.0,
                power_w: 0.5,
                rays: 1000,
                radius_mm: 0.5,
                luminous_efficacy_lm_per_w: Some(300.0),
                wavelength_nm: None,
            }],
            receivers: vec![ModelReceiver {
                name: "pd".into(),
                point_mm: [50.0, 50.0, 500.0],
                normal: [0.0, 0.0, -1.0],
                radius_mm: 2.0,
                half_fov_deg: 30.0,
                paired_source: Some("led".into()),
            }],
            detectors: vec![ModelDetector {
                name: "target".into(),
                center_mm: [50.0, 50.0, 1000.0],
                normal: [0.0, 0.0, -1.0],
                up: [0.0, 1.0, 0.0],
                width_mm: 500.0,
                height_mm: 500.0,
                cells: [50, 50],
                two_sided: false,
            }],
            ..Default::default()
        }
    }

    #[test]
    fn the_case_holds_the_bodies_sources_receivers_and_detectors_in_metres() {
        let built = build(&base(), &link(light()), &cube()).unwrap();
        assert!(built.issues.is_empty(), "{:?}", built.issues);
        let case = &built.case;
        assert_eq!(case["solver"], SOLVER);
        assert_eq!(built.origin_mm, [0.0; 3]);
        // The template's own bodies and beams are replaced by the model's.
        assert_eq!(case["bodies"].as_array().unwrap().len(), 1);
        assert_eq!(case["bodies"][0]["name"], "Lens_Body");
        // mm become m: the cube's far corner is at 0.1 m.
        assert!(case["bodies"][0]["vertices"].as_array().unwrap().contains(&json!([0.1, 0.1, 0.1])));
        assert_eq!(case["surfaces"]["Lens_Body"], json!({"kind": "refract", "index": 1.49}));
        assert_eq!(case["sources"][0]["position_m"], json!([0.05, 0.05, -0.01]));
        assert_eq!(case["sources"][0]["radius_m"], json!(0.0005));
        assert_eq!(case["sources"][0]["luminous_efficacy_lm_per_w"], json!(300.0));
        assert_eq!(case["receivers"][0]["paired_source"], "led");
        assert_eq!(case["detectors"][0]["width_m"], json!(0.5));
        assert_eq!(crate::airflow::requirements(case), vec![crate::airflow::OPTICS_RAYTRACE3D]);
        assert_eq!(crate::profile_for_solver(SOLVER), Some("optical-rays"));
        assert!(crate::validate_case(case).is_ok());
    }

    #[test]
    fn names_that_match_no_body_and_bad_settings_are_refused() {
        let mut o = light();
        o.surfaces.insert("ghost".into(), OpticalSurface::Absorb);
        o.test_objects = vec!["rod".into()];
        let built = build(&base(), &link(o), &cube()).unwrap();
        assert!(built.issues.iter().any(|i| i.contains("ghost")) && built.issues.iter().any(|i| i.contains("rod")), "{:?}", built.issues);
        let empty = build(&base(), &link(ModelOptics::default()), &cube()).unwrap();
        // A new study has no light source yet; that is for the user to add, not a refusal.
        assert!(empty.issues.is_empty() && empty.notes.iter().any(|n| n.contains("light source")), "{:?}", empty.issues);
        for edit in [
            (|o: &mut ModelOptics| o.sources[0].half_angle_deg = 90.0) as fn(&mut ModelOptics),
            |o| o.sources[0].direction = [0.0; 3],
            |o| o.sources[0].power_w = f64::NAN,
            |o| o.sources[0].rays = MAX_RAYS + 1,
            |o| o.sources.push(o.sources[0].clone()),
            |o| o.receivers[0].paired_source = Some("nobody".into()),
            |o| o.receivers[0].radius_mm = 0.0,
            |o| o.detectors[0].up = [0.0, 0.0, 2.0],
            |o| o.detectors[0].cells = [300, 300],
            |o| o.default_surface = OpticalSurface::Mirror { reflectance: 1.5 },
            |o| o.switch_fraction = 1.0,
            |o| o.max_bounces = 0,
        ] {
            let mut o = light();
            edit(&mut o);
            assert!(build(&base(), &link(o), &cube()).is_err());
        }
    }

    #[test]
    fn a_report_its_grids_and_its_rays_read_back_in_the_design() {
        let text = json!({
            "emitted_w": 1.0, "escaped_w": 0.6, "lost_w": 0.0, "absorbed_w": {"rod": 0.4},
            "receivers": [{"name": "rx", "position_m": [1, 0, 0], "power_w": 0.001, "irradiance_w_per_m2": 30.0,
                           "from_sources": {"ir": 0.001}, "paired_source": "ir", "paired_power_w": 0.001, "crosstalk": 0.0,
                           "clear_power_w": 0.002, "clear_paired_power_w": 0.002, "fraction_of_clear": 0.5, "blocked": false}],
            "blocked": [],
            "detectors": [{"name": "d", "cells": [2, 1], "power_w": 0.1, "peak_w_per_m2": 2.0, "mean_w_per_m2": 1.0, "min_w_per_m2": 0.0,
                           "uniformity": 0.0, "centroid_m": [0.1, 0.2, 0.3]}],
            "far_field": {"axis": [0, 0, 1], "angle_deg": [1.0, 3.0], "intensity_w_per_sr": [0.3, 0.2], "peak_w_per_sr": 0.3,
                          "peak_angle_deg": 1.0, "beam_angle_deg": 120.0, "power_w": 0.6},
            "notes": ["a note"],
        })
        .to_string();
        let r = read_report(&text).unwrap();
        assert_eq!(r.receivers[0].fraction_of_clear, Some(0.5));
        assert_eq!(r.detectors[0].centroid_mm, Some([100.0, 200.0, 300.0]));
        assert_eq!(r.far_field.beam_angle_deg, Some(120.0));
        assert_eq!(r.absorbed_w["rod"], 0.4);
        assert!(read_report("{}").is_err() && read_report("not json").is_err());
        let maps = json!([{"name": "d", "center_m": [0, 0, 1], "across": [1, 0, 0], "up": [0, 1, 0], "width_m": 0.5, "height_m": 0.25,
                           "cells": [2, 1], "irradiance_w_per_m2": [1.0, 2.0], "illuminance_lux": null}]);
        let maps = read_maps(&maps.to_string()).unwrap();
        assert_eq!((maps[0].center_mm, maps[0].width_mm, maps[0].illuminance_lux.is_none()), ([0.0, 0.0, 1000.0], 500.0, true));
        let short = json!([{"name": "d", "center_m": [0, 0, 1], "across": [1, 0, 0], "up": [0, 1, 0], "width_m": 0.5, "height_m": 0.25,
                            "cells": [2, 2], "irradiance_w_per_m2": [1.0, 2.0]}]);
        assert!(read_maps(&short.to_string()).is_err());
        let paths =
            json!([{"source": "ir", "points": [[0, 0, 0], [1, 0, 0]], "end": "escaped"}, {"source": "ir", "points": [[0, 0, 0]], "end": "lost"}]);
        let paths = read_paths(&paths.to_string()).unwrap();
        assert_eq!(paths.len(), 1);
        assert_eq!(paths[0].points_mm[1], [1000.0, 0.0, 0.0]);
    }
}
