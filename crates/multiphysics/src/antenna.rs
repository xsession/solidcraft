//! Antennas, microstrip and radiated emissions of the loaded model: an `antenna_fdtd3d` case
//! built from the design's bodies, each a conductor or a dielectric, with ports in the gaps
//! between conductors and field probes at points of the design (mm).
//!
//! The case is the companion's (`antenna_fdtd3d_v1`). It meshes the bodies itself: a conductor
//! thinner than `sheet_mm`, such as a board's copper, is a sheet. Results are read from the
//! run's report (`antenna_report.json`), its Touchstone file (`antenna.sNp`), its pattern
//! (`pattern.csv`) and its field maps (`antenna.vti`, and `antenna_layer.vti` in the port's layer).
use std::collections::{BTreeMap, BTreeSet};

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::case_scene::{self, part_name};
use crate::model::{Built, ModelInput, ModelLink};
use crate::{Error, Result};

/// The companion solver of these studies.
pub const SOLVER: &str = "antenna_fdtd3d";
/// The template an antenna study starts from.
pub const TEMPLATE: &str = "patch-antenna";
/// The run's report.
pub const REPORT: &str = "antenna_report.json";
/// The companion's limits (see its `antenna3d` module).
pub const MAX_PORTS: usize = 8;
pub const MAX_PROBES: usize = 32;
pub const MAX_LUMPED: usize = 64;
pub const MAX_FIELD_FREQUENCIES: usize = 4;

/// What a body is made of, for radio waves.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum RadioMaterial {
    /// Metal: no field inside; it loses heat along its surface.
    Conductor {
        #[serde(default = "copper")]
        conductivity_s_per_m: f64,
    },
    /// A board, plastic, glass or tissue.
    Dielectric {
        relative_permittivity: f64,
        #[serde(default)]
        loss_tangent: f64,
        #[serde(default)]
        conductivity_s_per_m: f64,
    },
}

/// A source with a resistance, in the gap between two conductors.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelPort {
    pub name: String,
    /// The gap's two ends, on the two conductors, mm; they differ along one axis.
    pub from_mm: [f64; 3],
    pub to_mm: [f64; 3],
    /// How far it reaches across, centred on its points, along one other axis, mm: the width of
    /// the strip it feeds. 0: a single line.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub across_mm: Option<[f64; 3]>,
    /// Its resistance and the reference impedance of its scattering parameters, ohm.
    pub resistance_ohm: f64,
    /// Sends a pulse in a run of its own; otherwise it only ends in its resistance.
    pub excited: bool,
}

/// A resistor, coil and capacitor, in series or side by side, between two conductors. What is not
/// given is not there.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelLumped {
    pub name: String,
    /// Its two ends, on the two conductors, mm; they differ along one axis.
    pub from_mm: [f64; 3],
    pub to_mm: [f64; 3],
    /// Its width along one other axis, mm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub across_mm: Option<[f64; 3]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resistance_ohm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inductance_h: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub capacitance_f: Option<f64>,
    #[serde(default)]
    pub parallel: bool,
}

/// A point whose field strength is recorded over the band.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelFieldProbe {
    pub name: String,
    pub point_mm: [f64; 3],
}

fn copper() -> f64 {
    5.8e7
}

/// The radio side of a study of the model.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields, default)]
pub struct ModelAntenna {
    pub start_hz: f64,
    pub stop_hz: f64,
    /// Points of the frequency sweep.
    pub points: usize,
    /// Cells to the shortest wavelength.
    pub cells_per_wavelength: f64,
    /// Conductors thinner than this along an axis are sheets, mm; none: by the wavelength.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sheet_mm: Option<f64>,
    /// The run ends when the energy left is this many dB under its highest.
    pub settle_db: f64,
    /// Frequencies of the pattern, the field maps and the heat; none: mid-band.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub field_hz: Vec<f64>,
    /// Frequencies over the band at which the field strength at a distance is found.
    pub emission_points: usize,
    pub distance_m: f64,
    /// Power the first excited port's source can deliver, W: fields and heat are for it.
    pub power_w: f64,
    /// What each body is made of; a body not named is copper.
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub materials: BTreeMap<String, RadioMaterial>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub ports: Vec<ModelPort>,
    /// Parts soldered in.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub lumped: Vec<ModelLumped>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub probes: Vec<ModelFieldProbe>,
}

impl Default for ModelAntenna {
    fn default() -> Self {
        Self {
            start_hz: 2.0e9,
            stop_hz: 3.0e9,
            points: 201,
            cells_per_wavelength: 18.0,
            sheet_mm: None,
            settle_db: 40.0,
            field_hz: Vec::new(),
            emission_points: 21,
            distance_m: 3.0,
            power_w: 1.0,
            materials: BTreeMap::new(),
            ports: Vec::new(),
            lumped: Vec::new(),
            probes: Vec::new(),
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

fn positive(v: f64) -> bool {
    v.is_finite() && v > 0.0
}

/// The axis along which two points differ, when it is the only one.
fn only_axis(a: &[f64; 3], b: &[f64; 3]) -> Option<usize> {
    let mut apart = a.iter().zip(b).enumerate().filter(|(_, (p, q))| (**p - **q).abs() > 1e-6).map(|(axis, _)| axis);
    let axis = apart.next()?;
    apart.next().is_none().then_some(axis)
}

impl ModelAntenna {
    /// The settings alone; the bodies are checked when the case is built.
    pub fn validate(&self) -> Result<()> {
        if !(positive(self.start_hz) && positive(self.stop_hz) && self.stop_hz > self.start_hz && self.stop_hz <= 1e12) {
            return Err(bad("the band runs from more than 0 Hz up to at most 1 THz"));
        }
        if !(2..=2001).contains(&self.points) {
            return Err(bad("2 to 2001 frequency points"));
        }
        if !(8.0..=60.0).contains(&self.cells_per_wavelength) {
            return Err(bad("8 to 60 cells to the wavelength"));
        }
        if !(10.0..=80.0).contains(&self.settle_db) {
            return Err(bad("the run settles to 10 to 80 dB under its highest energy"));
        }
        if self.sheet_mm.is_some_and(|s| !positive(s)) {
            return Err(bad("the sheet thickness is more than 0 mm"));
        }
        if self.field_hz.len() > MAX_FIELD_FREQUENCIES || self.field_hz.iter().any(|f| !(self.start_hz..=self.stop_hz).contains(f)) {
            return Err(bad(format!("at most {MAX_FIELD_FREQUENCIES} field frequencies, inside the band")));
        }
        if self.emission_points == 1 || self.emission_points > 61 {
            return Err(bad("0 or 2 to 61 emission points"));
        }
        if !(positive(self.distance_m) && self.distance_m <= 1e6 && positive(self.power_w) && self.power_w <= 1e6) {
            return Err(bad("the distance and the source's power are more than 0"));
        }
        if self.materials.len() > crate::model::MAX_BODIES {
            return Err(bad("too many bodies with a material"));
        }
        for (body, m) in &self.materials {
            let fine = match m {
                RadioMaterial::Conductor { conductivity_s_per_m: s } => positive(*s),
                RadioMaterial::Dielectric { relative_permittivity: e, loss_tangent: t, conductivity_s_per_m: s } => {
                    (1.0..=200.0).contains(e) && (0.0..=2.0).contains(t) && s.is_finite() && *s >= 0.0
                }
            };
            if !name_ok(body) || !fine {
                return Err(bad(format!("{body}: permittivity 1 to 200, loss tangent 0 to 2, a metal's conductivity more than 0")));
            }
        }
        if self.ports.len() > MAX_PORTS || self.probes.len() > MAX_PROBES {
            return Err(bad(format!("at most {MAX_PORTS} ports and {MAX_PROBES} probes")));
        }
        let mut names = BTreeSet::new();
        for p in &self.ports {
            if !name_ok(&p.name) || !names.insert(p.name.as_str()) {
                return Err(bad("ports need different names of 1 to 80 characters"));
            }
            if !(point_ok(&p.from_mm) && point_ok(&p.to_mm)) {
                return Err(bad(format!("{}: the port's points are not finite", p.name)));
            }
            let Some(axis) = only_axis(&p.from_mm, &p.to_mm) else {
                return Err(bad(format!("{}: a port's two points differ along exactly one of X, Y and Z", p.name)));
            };
            if let Some(w) = p.across_mm
                && !(w.iter().all(|v| v.is_finite() && *v >= 0.0) && w[axis] == 0.0 && w.iter().filter(|v| **v > 0.0).count() <= 1)
            {
                return Err(bad(format!("{}: a port reaches across along one axis other than its own", p.name)));
            }
            if !(0.1..=1e5).contains(&p.resistance_ohm) {
                return Err(bad(format!("{}: the resistance is 0.1 ohm to 100 kohm", p.name)));
            }
        }
        if self.lumped.len() > MAX_LUMPED {
            return Err(bad(format!("at most {MAX_LUMPED} lumped parts")));
        }
        for p in &self.lumped {
            if !name_ok(&p.name) || !names.insert(p.name.as_str()) {
                return Err(bad("lumped parts need names of 1 to 80 characters that no port and no other part has"));
            }
            if !(point_ok(&p.from_mm) && point_ok(&p.to_mm)) {
                return Err(bad(format!("{}: its points are not finite", p.name)));
            }
            let Some(axis) = only_axis(&p.from_mm, &p.to_mm) else {
                return Err(bad(format!("{}: its two points differ along exactly one of X, Y and Z", p.name)));
            };
            if let Some(w) = p.across_mm
                && !(w.iter().all(|v| v.is_finite() && *v >= 0.0) && w[axis] == 0.0 && w.iter().filter(|v| **v > 0.0).count() <= 1)
            {
                return Err(bad(format!("{}: it reaches across along one axis other than its own", p.name)));
            }
            let values = [p.resistance_ohm, p.inductance_h, p.capacitance_f];
            if values.iter().flatten().count() == 0 || !values.iter().flatten().all(|v| positive(*v)) {
                return Err(bad(format!("{}: a resistance, an inductance or a capacitance above 0", p.name)));
            }
        }
        names.clear();
        for p in &self.probes {
            if !name_ok(&p.name) || !names.insert(p.name.as_str()) || !point_ok(&p.point_mm) {
                return Err(bad("probes need different names of 1 to 80 characters and finite points"));
            }
        }
        Ok(())
    }
}

/// Whether a study's case is an antenna one.
pub fn is_antenna(case: &Value) -> bool {
    case.get("solver").and_then(Value::as_str) == Some(SOLVER)
}

/// Build the antenna case of `link` from the design's bodies; points stay the design's, in metres.
pub fn build(base: &Value, link: &ModelLink, input: &ModelInput) -> Result<Built> {
    link.validate()?;
    if !is_antenna(base) {
        return Err(bad("an antenna study needs an antenna_fdtd3d case"));
    }
    let antenna = link.antenna.clone().unwrap_or_default();
    antenna.validate()?;
    let (mut notes, mut issues) = (Vec::new(), Vec::new());
    let metres = |p: &[f64; 3]| p.map(|v| v / 1000.0);
    let mut bodies = Vec::new();
    let mut names = BTreeSet::new();
    for object in &case_scene::parse_obj(&input.obj)? {
        let name = part_name(&object.name);
        if !names.insert(name.clone()) {
            return Err(bad(format!("two bodies become {name}; rename one in the CAD model")));
        }
        let vertices: Vec<[f64; 3]> = object.vertices.iter().map(metres).collect();
        bodies.push(json!({"name": name, "vertices": vertices, "triangles": object.triangles}));
    }
    let mut materials: serde_json::Map<String, Value> =
        names.iter().map(|n| (n.clone(), json!(RadioMaterial::Conductor { conductivity_s_per_m: copper() }))).collect();
    for (body, material) in &antenna.materials {
        match materials.get_mut(&part_name(body)) {
            Some(slot) => *slot = json!(material),
            None => issues.push(format!("{body} has a radio material but is not one of the study's bodies")),
        }
    }
    let metal = materials.values().filter(|m| m.get("kind").and_then(Value::as_str) == Some("conductor")).count();
    notes.push(format!("{metal} bodies are metal and {} are dielectric", materials.len() - metal));
    if antenna.ports.is_empty() {
        notes.push("add a port before running".into());
    } else if !antenna.ports.iter().any(|p| p.excited) {
        issues.push("one port at least must send a pulse".into());
    }
    let ports: Vec<Value> = antenna
        .ports
        .iter()
        .map(|p| {
            let mut port = json!({"name": p.name, "from_m": metres(&p.from_mm), "to_m": metres(&p.to_mm), "resistance_ohm": p.resistance_ohm, "excited": p.excited});
            if let (Some(across), Some(object)) = (&p.across_mm, port.as_object_mut()) {
                object.insert("across_m".into(), json!(metres(across)));
            }
            port
        })
        .collect();
    let probes: Vec<Value> = antenna.probes.iter().map(|p| json!({"name": p.name, "position_m": metres(&p.point_mm)})).collect();
    let lumped: Vec<Value> = antenna
        .lumped
        .iter()
        .map(|p| {
            let mut part = json!({"name": p.name, "from_m": metres(&p.from_mm), "to_m": metres(&p.to_mm), "parallel": p.parallel});
            if let Some(object) = part.as_object_mut() {
                if let Some(across) = &p.across_mm {
                    object.insert("across_m".into(), json!(metres(across)));
                }
                for (key, value) in [("resistance_ohm", p.resistance_ohm), ("inductance_h", p.inductance_h), ("capacitance_f", p.capacitance_f)] {
                    if let Some(value) = value {
                        object.insert(key.into(), json!(value));
                    }
                }
            }
            part
        })
        .collect();
    let mut case = base.clone();
    if let Some(object) = case.as_object_mut() {
        object.clear();
        for (key, value) in [
            ("solver", json!(SOLVER)),
            ("bodies", Value::Array(bodies)),
            ("materials", Value::Object(materials)),
            ("ports", Value::Array(ports)),
            ("probes", Value::Array(probes)),
            ("start_hz", json!(antenna.start_hz)),
            ("stop_hz", json!(antenna.stop_hz)),
            ("points", json!(antenna.points)),
            ("cells_per_wavelength", json!(antenna.cells_per_wavelength)),
            ("settle_db", json!(antenna.settle_db)),
            ("field_hz", json!(antenna.field_hz)),
            ("emission_points", json!(antenna.emission_points)),
            ("distance_m", json!(antenna.distance_m)),
            ("power_w", json!(antenna.power_w)),
        ] {
            object.insert(key.into(), value);
        }
        if !lumped.is_empty() {
            object.insert("lumped".into(), Value::Array(lumped));
        }
        if link.margin_mm > 0.0 {
            object.insert("margin_m".into(), json!(link.margin_mm / 1000.0));
        }
        if let Some(sheet) = antenna.sheet_mm {
            object.insert("sheet_m".into(), json!(sheet / 1000.0));
        }
    }
    if let Err(error) = crate::validate_case(&case) {
        issues.push(error.to_string());
    }
    Ok(Built {
        case,
        digest: input.digest(link)?,
        origin_mm: [0.0; 3],
        placed: Vec::new(),
        solid_fraction: 1.0,
        fluid_regions: 1,
        notes,
        issues,
    })
}

// ---------------------------------------------------------------- results

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct BestMatch {
    pub frequency_hz: f64,
    pub s11_db: f64,
}

/// Radiation and heat at one frequency, for the source's power.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct RadiationResult {
    pub frequency_hz: f64,
    /// Power that enters the port, and what of it leaves as a wave.
    pub accepted_w: f64,
    pub radiated_w: f64,
    /// Radiated over accepted power, 0 to 1.
    pub efficiency: f64,
    pub directivity_dbi: f64,
    pub gain_dbi: f64,
    /// Gain with the mismatch at the port taken off.
    pub realised_gain_dbi: f64,
    pub peak_theta_deg: f64,
    pub peak_phi_deg: f64,
    /// Heat in each body, W, by its name in the case (`case_scene::part_name`).
    pub heat_w: BTreeMap<String, f64>,
    pub heat_in_dielectric_w: f64,
    pub heat_in_metal_w: f64,
    /// Power that leaves over power that enters, with the dielectrics' heat: 1 when the run is right.
    pub balance: f64,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct EmissionPoint {
    pub frequency_hz: f64,
    pub radiated_w: f64,
    pub accepted_w: f64,
    pub efficiency: f64,
    /// The rms field in the strongest direction at the study's distance, free space.
    pub field_v_per_m: f64,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct Emission {
    pub distance_m: f64,
    pub points: Vec<EmissionPoint>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct ProbeResult {
    pub name: String,
    pub position_m: [f64; 3],
    /// The rms field of the strongest component at each sweep frequency.
    pub e_v_per_m: Vec<f64>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct PortResult {
    pub name: String,
    pub resistance_ohm: f64,
    pub excited: bool,
}

/// What a lumped part carries at one field frequency, for the source's power.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct LumpedPoint {
    pub frequency_hz: f64,
    /// Effective values.
    pub voltage_v: f64,
    pub current_a: f64,
    pub heat_w: f64,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct LumpedResult {
    pub name: String,
    pub at: Vec<LumpedPoint>,
}

/// A resonance found in the ringing after the pulse.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct Resonance {
    pub frequency_hz: f64,
    pub q: f64,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct GridResult {
    pub cells: [u64; 3],
    pub largest_m: f64,
    pub steps: Vec<u64>,
    /// Energy left at the end of each excited port's run, dB under its highest.
    pub energy_left_db: Vec<f64>,
}

/// What an antenna run found.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct AntennaResult {
    pub frequency_hz: Vec<f64>,
    /// `s11`, `s21` …: real and imaginary parts at each frequency.
    pub s: BTreeMap<String, [Vec<f64>; 2]>,
    pub ports: Vec<PortResult>,
    pub best_match: BestMatch,
    pub power_w: f64,
    pub fields: Vec<RadiationResult>,
    pub emission: Emission,
    #[serde(default)]
    pub probes: Vec<ProbeResult>,
    #[serde(default)]
    pub lumped: Vec<LumpedResult>,
    /// Resonances in the band, when the run found any.
    #[serde(default)]
    pub resonances: Vec<Resonance>,
    pub grid: GridResult,
    #[serde(default)]
    pub notes: Vec<String>,
}

impl AntennaResult {
    /// The heat in each body at the study's first field frequency, W.
    pub fn heat_w(&self) -> BTreeMap<String, f64> {
        self.fields.first().map(|f| f.heat_w.clone()).unwrap_or_default()
    }

    /// The size of a scattering parameter in dB at each frequency.
    pub fn db(&self, name: &str) -> Vec<f64> {
        use cad_geom::det::DetMath as _;
        self.s.get(name).map(|[re, im]| re.iter().zip(im).map(|(a, b)| 10.0 * (a * a + b * b).max(1e-18).det_log10()).collect()).unwrap_or_default()
    }
}

/// Read a run's `antenna_report.json`.
pub fn read_report(text: &str) -> Result<AntennaResult> {
    let result: AntennaResult = serde_json::from_value(crate::parse_json(text)?).map_err(|e| bad(format!("the antenna report: {e}")))?;
    let points = result.frequency_hz.len();
    if result.s.values().any(|[re, im]| re.len() != points || im.len() != points) {
        return Err(bad("the antenna report's scattering parameters do not match its frequencies"));
    }
    Ok(result)
}
