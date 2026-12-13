//! How the loaded model's bodies vibrate: a `structural_modal3d` case built from the design's
//! bodies, with materials, supports, forces and measuring points placed in the design (mm). For
//! the resonances of a casing's walls, a bracket or a board on its standoffs.
//!
//! The case is the companion's (`structural_modal3d_v1`): the bodies as closed triangle surfaces
//! in metres, filled with cubic cells. The tessellation is the solver's input only. Results are
//! read from the run's report (`modal_report.json`) and its frequency response (`frf.json`); the
//! mode shapes (`modes.vti`) are fields like any other run's. The case is in metres from the low
//! corner of the bodies' box, which is the built case's origin.
use std::collections::{BTreeMap, BTreeSet};

use cad_geom::det;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::case_scene::{self, MeshObject, part_name};
use crate::model::{Analysis, Built, ModelInput, ModelLink};
use crate::{Error, Result};

/// The companion solver of these studies.
pub const SOLVER: &str = "structural_modal3d";
/// The template a vibration study starts from.
pub const TEMPLATE: &str = "casing-modes";
/// The companion's limits on one run (see its `modal3d` module).
pub const MAX_BODIES: usize = 64;
pub const MAX_MODES: usize = 50;
pub const MAX_SUPPORTS: usize = 64;
pub const MAX_FORCES: usize = 16;
pub const MAX_PROBES: usize = 64;
pub const MAX_FRF_POINTS: usize = 4_000;
pub const MAX_GRID_CELLS: f64 = 4_000_000.0;
/// Solid cells the default cell size aims to stay below, so a run takes a minute or so.
const DEFAULT_SOLID_CELLS: f64 = 50_000.0;
/// Grid cells the default cell size aims to stay below.
const DEFAULT_GRID_CELLS: f64 = 1_000_000.0;

fn ten() -> usize {
    10
}
fn two_percent() -> f64 {
    0.02
}
fn one() -> f64 {
    1.0
}

/// An isotropic, linear elastic material.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ElasticMaterial {
    /// Young's modulus, GPa.
    pub young_modulus_gpa: f64,
    pub poisson_ratio: f64,
    pub density_kg_per_m3: f64,
}

impl ElasticMaterial {
    pub const STEEL: Self = Self { young_modulus_gpa: 200.0, poisson_ratio: 0.3, density_kg_per_m3: 7850.0 };
    pub const ALUMINIUM: Self = Self { young_modulus_gpa: 69.0, poisson_ratio: 0.33, density_kg_per_m3: 2700.0 };
    pub const ABS: Self = Self { young_modulus_gpa: 2.2, poisson_ratio: 0.36, density_kg_per_m3: 1050.0 };
    pub const POLYCARBONATE: Self = Self { young_modulus_gpa: 2.35, poisson_ratio: 0.37, density_kg_per_m3: 1200.0 };
    pub const FR4: Self = Self { young_modulus_gpa: 22.0, poisson_ratio: 0.15, density_kg_per_m3: 1850.0 };
    pub const RUBBER: Self = Self { young_modulus_gpa: 0.01, poisson_ratio: 0.45, density_kg_per_m3: 1100.0 };

    fn validate(&self, body: &str) -> Result<()> {
        if !positive(self.young_modulus_gpa, 1e4) {
            return Err(bad(format!("{body}: Young's modulus is above 0 and at most 10 000 GPa")));
        }
        if !(self.poisson_ratio.is_finite() && (0.0..=0.49).contains(&self.poisson_ratio)) {
            return Err(bad(format!("{body}: Poisson's ratio is 0 to 0.49")));
        }
        if !positive(self.density_kg_per_m3, 1e5) {
            return Err(bad(format!("{body}: the density is above 0 and at most 100 000 kg/m³")));
        }
        Ok(())
    }

    fn case(&self) -> Value {
        json!({"young_modulus_pa": self.young_modulus_gpa * 1e9, "poisson_ratio": self.poisson_ratio, "density_kg_per_m3": self.density_kg_per_m3})
    }
}

impl Default for ElasticMaterial {
    fn default() -> Self {
        Self::STEEL
    }
}

/// What a support holds still.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Hold {
    /// A whole body: a mounting plate, a screw.
    Body { body: String },
    /// The material inside a box of the design, mm.
    Box { min_mm: [f64; 3], max_mm: [f64; 3] },
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelSupport {
    pub name: String,
    pub hold: Hold,
}

/// A force that shakes the model at a point, its frequency swept over the response's range.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelForce {
    pub name: String,
    pub point_mm: [f64; 3],
    pub direction: [f64; 3],
    #[serde(default = "one")]
    pub amplitude_n: f64,
}

/// A point whose motion is measured, as by an accelerometer.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelProbe {
    pub name: String,
    pub point_mm: [f64; 3],
    /// Measure along this direction; none: the whole motion.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub direction: Option<[f64; 3]>,
}

/// The vibration settings of a study of the model.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelVibration {
    /// The side of a cell, mm; none: the thinnest wall, or larger where that is too many cells.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cell_mm: Option<f64>,
    /// The material of bodies without their own.
    #[serde(default)]
    pub default_material: ElasticMaterial,
    /// Materials of single bodies, by name.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub materials: BTreeMap<String, ElasticMaterial>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub supports: Vec<ModelSupport>,
    #[serde(default = "ten")]
    pub modes: usize,
    /// Damping of every mode as a fraction of critical (0.02: 2 %, Q = 25).
    #[serde(default = "two_percent")]
    pub damping_ratio: f64,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub forces: Vec<ModelForce>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub probes: Vec<ModelProbe>,
    /// The response's highest frequency, Hz; none: 1.2 times the highest mode.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub response_stop_hz: Option<f64>,
}

impl Default for ModelVibration {
    fn default() -> Self {
        Self {
            cell_mm: None,
            default_material: ElasticMaterial::default(),
            materials: BTreeMap::new(),
            supports: Vec::new(),
            modes: ten(),
            damping_ratio: two_percent(),
            forces: Vec::new(),
            probes: Vec::new(),
            response_stop_hz: None,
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
    p.iter().all(|v| v.is_finite() && v.abs() < 1e8)
}

fn direction_ok(d: &[f64; 3]) -> bool {
    point_ok(d) && d.iter().map(|v| v * v).sum::<f64>() > 1e-18
}

fn positive(v: f64, most: f64) -> bool {
    v.is_finite() && v > 0.0 && v <= most
}

impl ModelVibration {
    /// The settings alone; which bodies the names match is checked when the case is built.
    pub fn validate(&self) -> Result<()> {
        if self.cell_mm.is_some_and(|h| !positive(h, 1e4)) {
            return Err(bad("the cell size is above 0 and at most 10 000 mm"));
        }
        self.default_material.validate("the default material")?;
        if self.materials.len() > crate::model::MAX_BODIES {
            return Err(bad("too many bodies named"));
        }
        for (body, material) in &self.materials {
            if !name_ok(body) {
                return Err(bad("a body's name is 1 to 80 characters"));
            }
            material.validate(body)?;
        }
        if !(1..=MAX_MODES).contains(&self.modes) {
            return Err(bad(format!("1 to {MAX_MODES} modes")));
        }
        if !(self.damping_ratio.is_finite() && (1e-5..=0.5).contains(&self.damping_ratio)) {
            return Err(bad("the damping ratio is 0.00001 to 0.5"));
        }
        if self.response_stop_hz.is_some_and(|f| !positive(f, 1e7)) {
            return Err(bad("the response's highest frequency is above 0 Hz"));
        }
        if self.supports.len() > MAX_SUPPORTS || self.forces.len() > MAX_FORCES || self.probes.len() > MAX_PROBES {
            return Err(bad(format!("at most {MAX_SUPPORTS} supports, {MAX_FORCES} forces and {MAX_PROBES} measuring points")));
        }
        let mut names = BTreeSet::new();
        for s in &self.supports {
            if !name_ok(&s.name) || !names.insert(s.name.as_str()) {
                return Err(bad("supports need different names of 1 to 80 characters"));
            }
            match &s.hold {
                Hold::Body { body } if !name_ok(body) => return Err(bad(format!("{}: name the body it holds", s.name))),
                Hold::Box { min_mm, max_mm } if !point_ok(min_mm) || !point_ok(max_mm) || (0..3).any(|a| min_mm[a] > max_mm[a]) => {
                    return Err(bad(format!("{}: the box's low corner must be below its high corner", s.name)));
                }
                _ => {}
            }
        }
        // Forces and measuring points share their names in the companion.
        let mut names = BTreeSet::new();
        for (name, point) in self.forces.iter().map(|f| (&f.name, &f.point_mm)).chain(self.probes.iter().map(|p| (&p.name, &p.point_mm))) {
            if !name_ok(name) || !names.insert(name.as_str()) {
                return Err(bad("forces and measuring points need different names of 1 to 80 characters"));
            }
            if !point_ok(point) {
                return Err(bad(format!("{name}: a finite point")));
            }
        }
        for f in &self.forces {
            if !direction_ok(&f.direction) || f.amplitude_n == 0.0 || !f.amplitude_n.is_finite() || f.amplitude_n.abs() > 1e9 {
                return Err(bad(format!("{}: a direction and a force other than 0 N", f.name)));
            }
        }
        if let Some(p) = self.probes.iter().find(|p| p.direction.is_some_and(|d| !direction_ok(&d))) {
            return Err(bad(format!("{}: a direction other than zero, or none", p.name)));
        }
        Ok(())
    }
}

/// Whether a study's case is a vibration one.
pub fn is_vibration(case: &Value) -> bool {
    case.get("solver").and_then(Value::as_str) == Some(SOLVER)
}

/// A body's volume (mm³) and surface (mm²), from the triangles the solver gets.
fn volume_and_area(object: &MeshObject) -> (f64, f64) {
    let (mut volume, mut area) = (0.0, 0.0);
    for t in &object.triangles {
        let [Some(a), Some(b), Some(c)] = t.map(|i| object.vertices.get(i)) else { continue };
        let (u, v) = ([0, 1, 2].map(|k| b[k] - a[k]), [0, 1, 2].map(|k| c[k] - a[k]));
        let n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
        area += 0.5 * (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        volume += (a[0] * n[0] + a[1] * n[1] + a[2] * n[2]) / 6.0;
    }
    (volume.abs(), area)
}

/// The cell size (mm) for these bodies: the thinnest body's mean wall (twice its volume over its
/// surface), or larger where that would be too many cells; and whether it had to be larger.
fn default_cell(objects: &[MeshObject], size: [f64; 3]) -> Option<(f64, bool)> {
    let (mut wall, mut volume) = (f64::INFINITY, 0.0);
    for object in objects {
        let (v, a) = volume_and_area(object);
        if v > 0.0 && a > 0.0 {
            wall = wall.min(2.0 * v / a);
            volume += v;
        }
    }
    let least = det::cbrt(volume / DEFAULT_SOLID_CELLS).max(det::cbrt(size[0] * size[1] * size[2] / DEFAULT_GRID_CELLS));
    let cell = wall.max(least);
    (cell.is_finite() && cell > 0.0).then_some((cell, least > wall))
}

/// Build the vibration case of `link` from the design's bodies.
pub fn build(base: &Value, link: &ModelLink, input: &ModelInput) -> Result<Built> {
    link.validate()?;
    if !is_vibration(base) {
        return Err(bad("a vibration study needs a structural_modal3d case"));
    }
    let settings = link.vibration.clone().unwrap_or_default();
    settings.validate()?;
    let mut notes = Vec::new();
    let mut issues = Vec::new();
    let objects = case_scene::parse_obj(&input.obj)?;
    if objects.len() > MAX_BODIES {
        return Err(bad(format!("{} bodies; a vibration study takes at most {MAX_BODIES}", objects.len())));
    }
    let [low, high] = input.bounds_mm;
    if low.iter().chain(&high).any(|v| !v.is_finite()) || objects.iter().all(|o| o.vertices.is_empty()) {
        return Err(bad("the study has no body to vibrate"));
    }
    // The origin every result is placed by: the study domain's low corner.
    let margin = if link.analysis == Analysis::External { link.margin_mm } else { 0.0 };
    let size = [0, 1, 2].map(|a| high[a] - low[a]);
    let low = low.map(|v| v - margin);
    // The case is in metres from there.
    let m = |p: &[f64; 3]| [0, 1, 2].map(|a| (p[a] - low[a]) / 1000.0);
    let cell = match settings.cell_mm {
        Some(h) => h,
        None => {
            let (h, coarse) = default_cell(&objects, size).ok_or_else(|| bad("the bodies enclose no volume"))?;
            if coarse {
                notes.push(format!(
                    "cells of {h:.2} mm, to keep the run short, are thicker than the thinnest wall; give a smaller cell size for accurate frequencies"
                ));
            }
            h
        }
    };
    let grid: f64 = size.iter().map(|s| (s / cell).ceil().max(1.0)).product();
    if grid > MAX_GRID_CELLS {
        issues.push(format!("{grid:.0} cells; at most {MAX_GRID_CELLS:.0}: use larger cells or fewer bodies"));
    }
    notes.push(format!(
        "cells of {cell:.2} mm; a wall should be a whole number of cells thick, as its stiffness grows with the cube of its thickness"
    ));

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
    if bodies.len() > 1 {
        notes.push("bodies that touch are joined as if glued; bodies with a gap between them vibrate apart".into());
    }
    let mut materials = serde_json::Map::new();
    for (body, material) in &settings.materials {
        let name = part_name(body);
        if names.contains(&name) {
            materials.insert(name, material.case());
        } else {
            issues.push(format!("{body} has its own material but is not one of the study's bodies"));
        }
    }
    let mut supports = Vec::new();
    for s in &settings.supports {
        match &s.hold {
            Hold::Body { body } => {
                let name = part_name(body);
                if names.contains(&name) {
                    supports.push(json!({"kind": "body", "name": s.name, "body": name}));
                } else {
                    issues.push(format!("the support {} holds {body}, which is not one of the study's bodies", s.name));
                }
            }
            Hold::Box { min_mm, max_mm } => supports.push(json!({"kind": "box", "name": s.name, "min_m": m(min_mm), "max_m": m(max_mm)})),
        }
    }
    if settings.supports.is_empty() {
        notes.push("nothing holds the model: its free vibration, as if hung on soft strings".into());
    }
    let forces: Vec<Value> = settings
        .forces
        .iter()
        .map(|f| json!({"name": f.name, "position_m": m(&f.point_mm), "direction": f.direction, "amplitude_n": f.amplitude_n}))
        .collect();
    let probes: Vec<Value> = settings
        .probes
        .iter()
        .map(|p| {
            let mut v = json!({"name": p.name, "position_m": m(&p.point_mm)});
            if let (Some(object), Some(d)) = (v.as_object_mut(), p.direction) {
                object.insert("direction".into(), json!(d));
            }
            v
        })
        .collect();
    if forces.is_empty() != probes.is_empty() {
        notes.push("a frequency response needs a force and a measuring point; the modes are found either way".into());
    }
    let mut case = base.clone();
    if let Some(object) = case.as_object_mut() {
        object.retain(|k, _| k == "solver");
        object.insert("cell_m".into(), json!(cell / 1000.0));
        object.insert("bodies".into(), Value::Array(bodies));
        object.insert("default_material".into(), settings.default_material.case());
        object.insert("materials".into(), Value::Object(materials));
        object.insert("supports".into(), Value::Array(supports));
        object.insert("modes".into(), json!(settings.modes));
        object.insert("damping_ratio".into(), json!(settings.damping_ratio));
        object.insert("forces".into(), Value::Array(forces));
        object.insert("probes".into(), Value::Array(probes));
        if let Some(stop) = settings.response_stop_hz {
            object.insert("frf".into(), json!({"stop_hz": stop}));
        }
    }
    if let Err(error) = crate::validate_case(&case) {
        issues.push(error.to_string());
    }
    Ok(Built { case, digest: input.digest(link)?, origin_mm: low, placed: Vec::new(), solid_fraction: 1.0, fluid_regions: 1, notes, issues })
}

// ---------------------------------------------------------------- results

/// One way the model vibrates.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct ModeResult {
    pub number: usize,
    pub frequency_hz: f64,
    /// The share of the moving mass this mode carries along x, y and z.
    pub effective_mass_fraction: [f64; 3],
    /// The share of the mode's motion (kinetic energy) in each body.
    pub body_energy: BTreeMap<String, f64>,
    pub dominant_body: String,
    /// Where it moves most, in the design (mm).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_motion_at_mm: Option<[f64; 3]>,
}

/// A resonance a measuring point shows.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct ResponsePeak {
    pub frequency_hz: f64,
    pub displacement_m: f64,
    pub acceleration_m_per_s2: f64,
    /// Frequency over the half-power bandwidth.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub q: Option<f64>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct ProbePeaks {
    pub name: String,
    /// Highest acceleration first.
    pub peaks: Vec<ResponsePeak>,
}

/// What a vibration run found.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct VibrationResult {
    pub modes: Vec<ModeResult>,
    /// Modes of the model moving as a whole, left out.
    pub rigid_modes: usize,
    pub total_mass_kg: f64,
    pub cell_mm: f64,
    /// Whether every mode met the solver's tolerance.
    pub converged: bool,
    pub probes: Vec<ProbePeaks>,
    pub notes: Vec<String>,
}

/// A measuring point's motion against frequency, for the study's forces.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct Response {
    pub name: String,
    pub frequencies_hz: Vec<f64>,
    pub displacement_m: Vec<f64>,
    pub acceleration_m_per_s2: Vec<f64>,
}

fn number(value: &Value, key: &str) -> Result<f64> {
    value.get(key).and_then(Value::as_f64).filter(|v| v.is_finite()).ok_or_else(|| bad(format!("the vibration report has no {key}")))
}

fn list<'a>(value: &'a Value, key: &str) -> impl Iterator<Item = &'a Value> {
    value.get(key).and_then(Value::as_array).into_iter().flatten()
}

/// Read a run's `modal_report.json`; `origin_mm` is the built case's origin in the design.
pub fn read_report(text: &str, origin_mm: [f64; 3]) -> Result<VibrationResult> {
    let report = crate::parse_json(text)?;
    let mut modes = Vec::new();
    for row in list(&report, "modes").take(MAX_MODES) {
        let mut mode: ModeResult = serde_json::from_value(row.clone()).map_err(|e| bad(format!("the vibration report's modes: {e}")))?;
        let at: Option<[f64; 3]> = row.get("max_motion_at_m").and_then(|v| serde_json::from_value(v.clone()).ok());
        mode.max_motion_at_mm = at.map(|p| [0, 1, 2].map(|a| p[a] * 1000.0 + origin_mm[a]));
        modes.push(mode);
    }
    let probes = list(&report, "probes")
        .map(|row| serde_json::from_value(row.clone()).map_err(|e| bad(format!("the vibration report's measuring points: {e}"))))
        .collect::<Result<Vec<ProbePeaks>>>()?;
    Ok(VibrationResult {
        modes,
        rigid_modes: number(&report, "rigid_modes")? as usize,
        total_mass_kg: number(&report, "total_mass_kg")?,
        cell_mm: number(&report, "cell_m")? * 1000.0,
        converged: report.get("converged").and_then(Value::as_bool).unwrap_or(false),
        probes,
        notes: list(&report, "notes").filter_map(Value::as_str).map(str::to_owned).collect(),
    })
}

/// Read a run's `frf.json`.
pub fn read_response(text: &str) -> Result<Vec<Response>> {
    let value = crate::parse_json(text)?;
    let numbers = |value: &Value, key: &str| -> Result<Vec<f64>> {
        list(value, key).map(|v| v.as_f64().filter(|v| v.is_finite()).ok_or_else(|| bad(format!("the response's {key} are not numbers")))).collect()
    };
    let frequencies = numbers(&value, "frequencies_hz")?;
    if frequencies.is_empty() || frequencies.len() > MAX_FRF_POINTS + MAX_MODES {
        return Err(bad("the response's frequencies are out of range"));
    }
    list(&value, "probes")
        .take(MAX_PROBES)
        .map(|row| {
            let (displacement, acceleration) = (numbers(row, "displacement_m")?, numbers(row, "acceleration_m_per_s2")?);
            if displacement.len() != frequencies.len() || acceleration.len() != frequencies.len() {
                return Err(bad("the response's motion and frequencies have different lengths"));
            }
            Ok(Response {
                name: row.get("name").and_then(Value::as_str).unwrap_or_default().to_owned(),
                frequencies_hz: frequencies.clone(),
                displacement_m: displacement,
                acceleration_m_per_s2: acceleration,
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A 100 × 60 × 2 mm plate with its low corner at (10, 20, 30), as the OBJ export writes it.
    fn plate() -> ModelInput {
        let mut obj = String::from("o Side Wall\n");
        for i in 0..8 {
            obj += &format!("v {} {} {}\n", 10 + (i & 1) * 100, 20 + ((i >> 1) & 1) * 60, 30 + ((i >> 2) & 1) * 2);
        }
        for f in ["1 3 4", "1 4 2", "5 6 8", "5 8 7", "1 2 6", "1 6 5", "3 7 8", "3 8 4", "1 5 7", "1 7 3", "2 4 8", "2 8 6"] {
            obj += &format!("f {f}\n");
        }
        ModelInput { obj, bounds_mm: [[10.0, 20.0, 30.0], [110.0, 80.0, 32.0]], volume_mm3: 12_000.0, faces: vec![], porous_boxes: vec![] }
    }

    fn base() -> Value {
        crate::templates().unwrap().into_iter().find(|t| t.id == TEMPLATE).unwrap().case
    }

    fn link(vibration: ModelVibration) -> ModelLink {
        ModelLink { vibration: Some(vibration), ..Default::default() }
    }

    fn shaken() -> ModelVibration {
        ModelVibration {
            materials: BTreeMap::from([("Side Wall".into(), ElasticMaterial::ALUMINIUM)]),
            supports: vec![ModelSupport { name: "edge".into(), hold: Hold::Box { min_mm: [0.0, 0.0, 0.0], max_mm: [12.0, 100.0, 100.0] } }],
            forces: vec![ModelForce { name: "shaker".into(), point_mm: [110.0, 50.0, 31.0], direction: [0.0, 0.0, 1.0], amplitude_n: 2.0 }],
            probes: vec![ModelProbe { name: "tip".into(), point_mm: [110.0, 20.0, 31.0], direction: None }],
            ..Default::default()
        }
    }

    #[test]
    fn the_case_holds_the_bodies_in_metres_from_their_low_corner() {
        let built = build(&base(), &link(shaken()), &plate()).unwrap();
        assert!(built.issues.is_empty(), "{:?}", built.issues);
        let case = &built.case;
        assert_eq!(built.origin_mm, [10.0, 20.0, 30.0]);
        assert_eq!(case["bodies"].as_array().unwrap().len(), 1);
        assert_eq!(case["bodies"][0]["name"], "Side_Wall");
        assert!(case["bodies"][0]["vertices"].as_array().unwrap().contains(&json!([0.1, 0.06, 0.002])));
        assert_eq!(case["materials"]["Side_Wall"]["young_modulus_pa"], json!(69e9));
        assert_eq!(case["supports"][0]["max_m"], json!([0.002, 0.08, 0.07]));
        assert_eq!(case["forces"][0]["position_m"], json!([0.1, 0.03, 0.001]));
        assert!(case["probes"][0].get("direction").is_none());
        // Twice the volume over the surface is just below the plate's 2 mm.
        let cell = case["cell_m"].as_f64().unwrap() * 1000.0;
        assert!(cell > 1.8 && cell <= 2.0, "{cell}");
        assert_eq!(crate::airflow::requirements(case), vec![crate::airflow::STRUCTURAL_MODAL3D]);
        assert!(crate::profile_for_solver(SOLVER).is_some());
        assert!(crate::validate_case(case).is_ok());
    }

    #[test]
    fn names_that_match_no_body_and_bad_settings_are_refused() {
        let mut v = shaken();
        v.materials.insert("ghost".into(), ElasticMaterial::ABS);
        v.supports.push(ModelSupport { name: "foot".into(), hold: Hold::Body { body: "spectre".into() } });
        let built = build(&base(), &link(v), &plate()).unwrap();
        assert!(built.issues.iter().any(|i| i.contains("ghost")) && built.issues.iter().any(|i| i.contains("spectre")), "{:?}", built.issues);
        let tiny = ModelVibration { cell_mm: Some(0.01), ..shaken() };
        assert!(build(&base(), &link(tiny), &plate()).unwrap().issues.iter().any(|i| i.contains("larger cells")));
        for edit in [
            (|v: &mut ModelVibration| v.modes = 0) as fn(&mut ModelVibration),
            |v| v.modes = MAX_MODES + 1,
            |v| v.cell_mm = Some(f64::NAN),
            |v| v.damping_ratio = 0.0,
            |v| v.default_material.poisson_ratio = 0.5,
            |v| v.default_material.young_modulus_gpa = -1.0,
            |v| v.forces[0].direction = [0.0; 3],
            |v| v.forces[0].amplitude_n = 0.0,
            |v| v.probes[0].name = "shaker".into(),
            |v| v.supports[0].hold = Hold::Box { min_mm: [1.0; 3], max_mm: [0.0; 3] },
            |v| v.supports.push(v.supports[0].clone()),
        ] {
            let mut v = shaken();
            edit(&mut v);
            assert!(build(&base(), &link(v), &plate()).is_err());
        }
    }

    #[test]
    fn a_report_and_a_response_read_back_in_the_design() {
        let text = json!({
            "cell_m": 0.002, "rigid_modes": 0, "total_mass_kg": 0.5, "converged": true, "notes": ["a note"],
            "modes": [{"number": 1, "frequency_hz": 120.0, "effective_mass_fraction": [0.0, 0.0, 0.6], "body_energy": {"lid": 1.0},
                       "dominant_body": "lid", "max_motion_at_m": [0.1, 0.0, 0.0], "relative_residual": 1e-8}],
            "probes": [{"name": "tip", "position_m": [0, 0, 0], "node_m": [0, 0, 0],
                        "peaks": [{"frequency_hz": 120.0, "displacement_m": 1e-6, "acceleration_m_per_s2": 0.5, "q": null}]}],
        })
        .to_string();
        let r = read_report(&text, [10.0, 20.0, 30.0]).unwrap();
        assert_eq!(r.modes[0].max_motion_at_mm, Some([110.0, 20.0, 30.0]));
        assert_eq!((r.cell_mm, r.probes[0].peaks[0].q), (2.0, None));
        assert!(read_report("{}", [0.0; 3]).is_err() && read_report("not json", [0.0; 3]).is_err());
        let frf =
            json!({"frequencies_hz": [1.0, 2.0], "probes": [{"name": "tip", "displacement_m": [1e-6, 2e-6], "acceleration_m_per_s2": [0.1, 0.2]}]});
        assert_eq!(read_response(&frf.to_string()).unwrap()[0].acceleration_m_per_s2, [0.1, 0.2]);
        let short = json!({"frequencies_hz": [1.0, 2.0], "probes": [{"name": "tip", "displacement_m": [1e-6], "acceleration_m_per_s2": [0.1, 0.2]}]});
        assert!(read_response(&short.to_string()).is_err());
    }
}
