//! Heat in an X-ray tube's anode (`xray_anode_heat`): how hot the focal spot, the anode and the
//! housing get over a list of exposures, how much heat the anode holds, and a rating chart.
//!
//! The study has no bodies of the model: the anode is a disc of layers, its track and its turns.
//! Its case is therefore the settings themselves, in the companion's units (metres, kV, mA).
use crate::{Error, Result};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Map, Value, json};

pub const SOLVER: &str = "xray_anode_heat";
/// The template a new study starts from.
pub const TEMPLATE: &str = "xray-anode-heat";
pub const MAX_LAYERS: usize = 8;
pub const MAX_EXPOSURES: usize = 32;
/// Exposures and pauses of all repeats together.
pub const MAX_PHASES: usize = 2000;
pub const MAX_CELLS: usize = 160;

fn bad(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Material {
    Tungsten,
    Molybdenum,
    Graphite,
    Copper,
}

impl Material {
    pub const ALL: [Material; 4] = [Material::Tungsten, Material::Molybdenum, Material::Graphite, Material::Copper];

    /// Its name in a case.
    pub fn id(self) -> &'static str {
        match self {
            Material::Tungsten => "tungsten",
            Material::Molybdenum => "molybdenum",
            Material::Graphite => "graphite",
            Material::Copper => "copper",
        }
    }
}

/// A layer of the anode, from the side the electrons hit.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Layer {
    pub material: Material,
    pub thickness_m: f64,
    /// Absent: the material's, near 1000 °C (copper near 300 °C).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub conductivity_w_per_m_k: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub density_kg_per_m3: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub specific_heat_j_per_kg_k: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Anode {
    pub diameter_m: f64,
    /// The hole of the shaft; 0: none.
    #[serde(default)]
    pub bore_diameter_m: f64,
    /// The circle the focal spot runs on; 0 with `rotation_hz` 0: a fixed anode, the spot at its
    /// centre.
    #[serde(default)]
    pub track_diameter_m: f64,
    /// Turns a second (9000 rpm is 150).
    #[serde(default)]
    pub rotation_hz: f64,
    /// Between the anode's face and the X-ray beam's middle.
    pub angle_deg: f64,
    pub layers: Vec<Layer>,
    /// Default 0.3 each.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub emissivity_top: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub emissivity_bottom: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub emissivity_rim: Option<f64>,
    /// Absent: the room's temperature.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start_c: Option<f64>,
}

/// The tube's housing with its oil, as one temperature.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Housing {
    pub heat_capacity_j_per_k: f64,
    /// What its cooler gives the room for each kelvin above it.
    pub cooling_w_per_k: f64,
    /// What the bearing conducts from the anode for each kelvin between them.
    #[serde(default)]
    pub bearing_w_per_k: f64,
    /// Absent: the room's temperature.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start_c: Option<f64>,
}

/// Temperatures that must not be passed; absent: 2600, 1300 and 80 °C.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Limits {
    /// The focal spot's.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub track_c: Option<f64>,
    /// The anode's mean.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub anode_c: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub housing_c: Option<f64>,
}

impl Limits {
    fn is_default(&self) -> bool {
        *self == Self::default()
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Exposure {
    pub name: String,
    pub kv: f64,
    pub ma: f64,
    pub seconds: f64,
    /// The time after it without the beam.
    #[serde(default)]
    pub pause_s: f64,
}

/// The whole case but its solver's name.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Setup {
    pub anode: Anode,
    /// The focal spot as the beam shows it: its width along the track and its length.
    pub focal_spot_m: [f64; 2],
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub housing: Option<Housing>,
    /// Default 25 °C.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ambient_c: Option<f64>,
    #[serde(default, skip_serializing_if = "Limits::is_default")]
    pub limits: Limits,
    pub exposures: Vec<Exposure>,
    /// How often the list of exposures is gone through (default 1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub repeats: Option<usize>,
    /// Time followed after the last exposure.
    #[serde(default)]
    pub cooldown_s: f64,
    /// The part of the power that electrons scattered back take from the spot.
    #[serde(default)]
    pub backscatter_part: f64,
    /// Cells along the radius and through the thickness (default 48 by 28).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cells: Option<[usize; 2]>,
    /// The times of the rating chart (default 0.1 to 100 s); empty: none.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rating_s: Option<Vec<f64>>,
}

fn within(v: f64, low: f64, high: f64) -> bool {
    v.is_finite() && (low..=high).contains(&v)
}

fn fits(v: Option<f64>, low: f64, high: f64) -> bool {
    v.is_none_or(|v| within(v, low, high))
}

/// Whether a study's case is of an anode's heat.
pub fn is_anode_heat(case: &Value) -> bool {
    case.get("solver").and_then(Value::as_str) == Some(SOLVER)
}

fn check(ok: bool, message: impl Into<String>) -> Result<()> {
    if ok { Ok(()) } else { Err(bad(message)) }
}

impl Setup {
    /// The settings of a study's case.
    pub fn of(case: &Value) -> Result<Self> {
        let mut object = case.as_object().filter(|_| is_anode_heat(case)).cloned().ok_or_else(|| bad("not a study of an anode's heat"))?;
        object.remove("solver");
        serde_json::from_value(Value::Object(object)).map_err(|e| bad(format!("anode heat case: {e}")))
    }

    pub fn case(&self) -> Result<Value> {
        self.validate()?;
        let mut object = Map::from_iter([("solver".to_string(), json!(SOLVER))]);
        match serde_json::to_value(self).map_err(|e| bad(e.to_string()))? {
            Value::Object(fields) => object.extend(fields),
            _ => return Err(bad("anode heat case")),
        }
        Ok(Value::Object(object))
    }

    /// The spot's length on the anode's face.
    pub fn length_m(&self) -> f64 {
        self.focal_spot_m[1] / self.anode.angle_deg.to_radians().sin()
    }

    /// The settings are ones the companion takes.
    pub fn validate(&self) -> Result<()> {
        let a = &self.anode;
        check(within(a.diameter_m, 1e-3, 1.0), "an anode of 1 mm to 1 m across")?;
        check(within(a.angle_deg, 1.0, 89.0), "an anode angle of 1 to 89 degrees")?;
        check((1..=MAX_LAYERS).contains(&a.layers.len()), format!("1 to {MAX_LAYERS} layers"))?;
        for l in &a.layers {
            check(within(l.thickness_m, 1e-5, 0.5), "layers of 10 µm to 0.5 m")?;
            check(
                fits(l.conductivity_w_per_m_k, 0.01, 1e4) && fits(l.density_kg_per_m3, 10.0, 1e5) && fits(l.specific_heat_j_per_kg_k, 10.0, 1e5),
                "a layer's conductivity, density and specific heat are above 0",
            )?;
            let heat = l.density_kg_per_m3.zip(l.specific_heat_j_per_kg_k).map(|(d, c)| d * c);
            check(fits(heat, 1e3, 1e8), "a layer's density times its specific heat is 1e3 to 1e8 J/(m³ K)")?;
        }
        check(a.layers[0].thickness_m >= 1e-4, "the layer the electrons hit is at least 0.1 mm thick")?;
        check(fits(a.emissivity_top, 0.0, 1.0) && fits(a.emissivity_bottom, 0.0, 1.0) && fits(a.emissivity_rim, 0.0, 1.0), "emissivities of 0 to 1")?;
        check(within(self.focal_spot_m[0], 1e-5, 0.05) && within(self.focal_spot_m[1], 1e-5, 0.05), "a focal spot of 10 µm to 50 mm")?;
        check(within(a.rotation_hz, 0.0, 1000.0), "a rotation of 0 to 1000 turns a second")?;
        check(within(a.bore_diameter_m, 0.0, 0.9 * a.diameter_m), "a bore inside the anode")?;
        check((a.rotation_hz > 0.0) == (a.track_diameter_m > 0.0), "a turning anode has a track and a rotation, a fixed one neither")?;
        let (inner, outer, length) = (0.5 * a.bore_diameter_m, 0.5 * a.diameter_m, self.length_m());
        if a.rotation_hz > 0.0 {
            let (from, to) = (0.5 * a.track_diameter_m - 0.5 * length, 0.5 * a.track_diameter_m + 0.5 * length);
            check(
                from >= inner - 1e-9 && to <= outer + 1e-9 && from > 0.0,
                "the track with the spot's length lies on the anode, between its bore and its rim",
            )?;
            check(self.focal_spot_m[0] < 0.5 * std::f64::consts::PI * a.track_diameter_m, "the spot is narrower than half the track's round")?;
        } else {
            let radius = (self.focal_spot_m[0] * length / std::f64::consts::PI).sqrt();
            check(a.bore_diameter_m == 0.0 && radius <= outer, "a fixed anode has no bore and holds the spot")?;
        }
        check(fits(self.ambient_c, -100.0, 200.0), "a room of -100 to 200 °C")?;
        check(
            fits(a.start_c, -100.0, 3000.0) && fits(self.housing.as_ref().and_then(|h| h.start_c), -100.0, 3000.0),
            "starting temperatures of -100 to 3000 °C",
        )?;
        if let Some(h) = &self.housing {
            check(
                within(h.heat_capacity_j_per_k, 1.0, 1e9) && within(h.cooling_w_per_k, 0.0, 1e6) && within(h.bearing_w_per_k, 0.0, 1e5),
                "a housing's heat capacity above 0, its cooling and bearing at least 0",
            )?;
        }
        let l = &self.limits;
        check(fits(l.track_c, 100.0, 4000.0) && fits(l.anode_c, 50.0, 4000.0) && fits(l.housing_c, 30.0, 1000.0), "limits within 30 to 4000 °C")?;
        check((1..=MAX_EXPOSURES).contains(&self.exposures.len()), format!("1 to {MAX_EXPOSURES} exposures"))?;
        for (at, e) in self.exposures.iter().enumerate() {
            let n = &e.name;
            check(!n.trim().is_empty() && !self.exposures[..at].iter().any(|o| o.name == *n), "exposures need different names")?;
            check(within(e.kv, 5.0, 600.0) && within(e.ma, 1e-3, 5000.0), format!("{n}: 5 to 600 kV and 0.001 to 5000 mA"))?;
            check(within(e.seconds, 1e-4, 36_000.0) && within(e.pause_s, 0.0, 86_400.0), format!("{n}: 0.0001 s to 10 h, a pause up to a day"))?;
        }
        let repeats = self.repeats.unwrap_or(1);
        check(
            repeats >= 1 && repeats.saturating_mul(self.exposures.len() * 2) <= MAX_PHASES,
            format!("at most {MAX_PHASES} exposures and pauses in all"),
        )?;
        check(within(self.cooldown_s, 0.0, 86_400.0), "a cooldown of at most a day")?;
        check(within(self.backscatter_part, 0.0, 0.6), "scattered electrons take 0 to 0.6 of the power")?;
        check(self.cells.is_none_or(|c| c.iter().all(|c| (8..=MAX_CELLS).contains(c))), format!("8 to {MAX_CELLS} cells each way"))?;
        check(
            self.rating_s.as_ref().is_none_or(|r| r.len() <= 32 && r.iter().all(|t| within(*t, 1e-3, 3600.0))),
            "up to 32 rating times of 0.001 s to an hour",
        )
    }
}

// ---------------------------------------------------------------- what a run found

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default)]
pub struct ExposureResult {
    pub name: String,
    pub power_w: f64,
    pub heat_w: f64,
    pub x_ray_part: f64,
    /// A place's rise while the spot passes it.
    pub flash_rise_k: f64,
    pub focal_peak_c: f64,
    pub track_peak_c: f64,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default)]
pub struct Passed {
    /// `track`, `anode` or `housing`.
    pub limit: String,
    pub at_s: f64,
    pub exposure: String,
    pub repeat: usize,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default)]
pub struct Rating {
    pub seconds: f64,
    pub power_w: f64,
    /// `track` or `anode`.
    pub limited_by: String,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default)]
pub struct LimitsUsed {
    pub track_c: f64,
    pub anode_c: f64,
    pub housing_c: f64,
}

/// The anode's cross-section at the hottest moment: the cells' faces and temperatures, rows by
/// depth from the heated face.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default)]
pub struct Section {
    pub at_s: f64,
    pub r_m: Vec<f64>,
    pub z_m: Vec<f64>,
    pub temperature_c: Vec<Vec<f64>>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default)]
pub struct AnodeResult {
    pub times_s: Vec<f64>,
    pub focal_c: Vec<f64>,
    pub track_c: Vec<f64>,
    pub anode_c: Vec<f64>,
    pub housing_c: Vec<f64>,
    pub stored_j: Vec<f64>,
    pub exposures: Vec<ExposureResult>,
    pub hottest_focal_c: f64,
    pub hottest_focal_s: f64,
    pub hottest_anode_c: f64,
    pub hottest_housing_c: f64,
    pub limits: LimitsUsed,
    pub passed: Vec<Passed>,
    pub heat_capacity_j_per_k: f64,
    /// From the room's temperature to the anode's limit, in joules and in heat units.
    pub heat_to_limit_j: f64,
    pub heat_to_limit_hu: f64,
    pub stored_peak_j: f64,
    pub stored_peak_part: f64,
    pub dwell_s: f64,
    /// The cooldown's time to lose half the heat; none if it ended before.
    pub cooldown_half_s: Option<f64>,
    pub rating: Vec<Rating>,
    pub section: Section,
    pub notes: Vec<String>,
}

/// Reads a run's `anode_report.json`.
pub fn read_report(text: &str) -> Result<AnodeResult> {
    serde_json::from_str(text).map_err(|e| bad(format!("anode report: {e}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn setup() -> Setup {
        let case = crate::templates().unwrap().into_iter().find(|t| t.id == TEMPLATE).unwrap().case;
        Setup::of(&case).unwrap()
    }

    #[test]
    fn the_template_is_a_case_and_goes_round() {
        let s = setup();
        let case = s.case().unwrap();
        assert!(is_anode_heat(&case));
        assert_eq!(Setup::of(&case).unwrap(), s);
        assert_eq!(crate::airflow::requirements(&case), vec![crate::airflow::XRAY_ANODE_HEAT]);
        assert_eq!(crate::profile_for_solver(SOLVER), Some("thermal-fvm"));
        assert!(Setup::of(&json!({"solver": "poisson1d"})).is_err());
        for material in Material::ALL {
            assert_eq!(serde_json::to_value(material).unwrap(), material.id());
        }
        // Settings left out stay out, for the companion's own defaults.
        assert!(case.get("limits").is_none() && case.get("cells").is_none(), "{case}");
    }

    #[test]
    fn settings_the_companion_cannot_run_are_refused() {
        for edit in [
            (|s: &mut Setup| s.anode.diameter_m = f64::NAN) as fn(&mut Setup),
            |s| s.anode.layers.clear(),
            |s| s.anode.layers[0].thickness_m = 1e-5,
            |s| s.anode.rotation_hz = 0.0,
            |s| s.anode.track_diameter_m = 0.199,
            |s| s.anode.emissivity_top = Some(1.5),
            |s| s.focal_spot_m = [0.0, 0.001],
            |s| s.exposures.clear(),
            |s| s.exposures.push(s.exposures[0].clone()),
            |s| s.exposures[0].kv = 1000.0,
            |s| s.repeats = Some(5000),
            |s| s.limits.track_c = Some(5000.0),
            |s| s.cells = Some([4, 4]),
            |s| s.rating_s = Some(vec![0.0]),
        ] {
            let mut s = setup();
            edit(&mut s);
            assert!(s.case().is_err(), "{s:?}");
        }
        // A fixed anode: no track, no rotation, no bore.
        let mut s = setup();
        s.anode.rotation_hz = 0.0;
        s.anode.track_diameter_m = 0.0;
        assert!(s.case().is_err());
        s.anode.bore_diameter_m = 0.0;
        assert!(s.case().is_ok());
    }
}
