//! Corrosion of plated contacts (`contact_corrosion`): connectors, slip rings, coated terminals.
//! The air's humidity, temperature and gases eat the metal and grow a film on it, which raises
//! the contact's resistance.
//!
//! The study has no bodies of the model: a surface is its layers from the outside in, and the air
//! is a list of periods that repeat. Its case is therefore the settings themselves, in the
//! companion's units (metres, newtons, ppb).
use crate::{Error, Result};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Map, Value, json};
use std::collections::BTreeMap;

pub const SOLVER: &str = "contact_corrosion";
/// The template a new study starts from.
pub const TEMPLATE: &str = "contact-corrosion";
pub const MAX_SURFACES: usize = 16;
pub const MAX_PERIODS: usize = 64;
pub const MAX_LAYERS: usize = 6;
pub const MAX_YEARS: f64 = 50.0;

fn bad(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Metal {
    Silver,
    Copper,
    Steel,
    Zinc,
    Aluminium,
    Tin,
    Nickel,
    Palladium,
    Gold,
}

impl Metal {
    pub const ALL: [Metal; 9] =
        [Metal::Silver, Metal::Copper, Metal::Steel, Metal::Zinc, Metal::Aluminium, Metal::Tin, Metal::Nickel, Metal::Palladium, Metal::Gold];

    /// Its name in a case.
    pub fn id(self) -> &'static str {
        match self {
            Metal::Silver => "silver",
            Metal::Copper => "copper",
            Metal::Steel => "steel",
            Metal::Zinc => "zinc",
            Metal::Aluminium => "aluminium",
            Metal::Tin => "tin",
            Metal::Nickel => "nickel",
            Metal::Palladium => "palladium",
            Metal::Gold => "gold",
        }
    }
}

/// The gases that corrode, parts per billion, and the salt that settles.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct Air {
    pub h2s_ppb: f64,
    pub no2_ppb: f64,
    pub so2_ppb: f64,
    pub hcl_ppb: f64,
    pub o3_ppb: f64,
    /// Outdoors, mg/(m² day): a few inland, hundreds beside the sea.
    pub chloride_mg_per_m2_day: f64,
}

/// A stretch of time with one kind of air and one use of the contact.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Period {
    pub name: String,
    pub days: f64,
    pub temperature_c: f64,
    pub relative_humidity_pct: f64,
    #[serde(default)]
    pub air: Air,
    /// Rain, dew and salt reach the surfaces: outdoor rates.
    #[serde(default)]
    pub outdoor: bool,
    /// How much warmer the surfaces are than the air (below 0: colder, down to dew), K.
    #[serde(default)]
    pub surface_rise_k: f64,
    #[serde(default)]
    pub current_a: f64,
    /// How often a day each place of the contact is slid over; 0 is parked or plugged.
    #[serde(default)]
    pub passes_per_day: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Layer {
    pub metal: Metal,
    /// Absent: the part itself, always the last layer.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thickness_m: Option<f64>,
    /// Pores through this layer, as a porosity test counts them.
    #[serde(default)]
    pub pores_per_cm2: f64,
    /// Times the metal's own rate, for an alloy (default 1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rate_factor: Option<f64>,
}

/// A surface: its layers from the outside in.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Surface {
    pub name: String,
    pub layers: Vec<Layer>,
    /// Coating worn off each time the contact slides over a place, m.
    #[serde(default)]
    pub wear_m_per_pass: f64,
}

/// The electrical contact between two of the surfaces.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Contact {
    pub surfaces: [String; 2],
    pub force_n: f64,
    /// Absent: the softer metal's.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hardness_pa: Option<f64>,
    /// The film thickness of which the force still breaks through 1/e of the spot (default 50 nm).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub film_broken_m: Option<f64>,
    /// Default 10 Ω·m.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub film_resistivity_ohm_m: Option<f64>,
    /// Default 1e8 V/m.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub film_breakdown_v_per_m: Option<f64>,
    /// Film one sliding pass wipes off (default 10 nm).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub film_wiped_m_per_pass: Option<f64>,
    /// How much the contact warms per watt lost in it, K/W.
    #[serde(default)]
    pub heating_k_per_w: f64,
    /// The resistance at which the contact counts as failed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub limit_ohm: Option<f64>,
}

/// Something else in the air, with rates of the user's own.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Vapour {
    pub name: String,
    pub ppb: f64,
    /// Film growth by metal, m per 30 days for each ppb.
    pub film_m_per_month_per_ppb: BTreeMap<Metal, f64>,
}

/// The whole case but its solver's name.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Setup {
    pub years: f64,
    /// Repeated in turn until the years are over.
    pub periods: Vec<Period>,
    pub surfaces: Vec<Surface>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub contact: Option<Contact>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub other_vapours: Vec<Vapour>,
    /// How far a film creeps out of a pore, over its growth in thickness (default 300).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pore_creep_ratio: Option<f64>,
    /// Speeds the film's growth up with temperature above 20 °C beyond the measured term.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub activation_kj_per_mol: Option<f64>,
    /// Times reported (default 121).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub points: Option<usize>,
}

fn within(v: f64, low: f64, high: f64) -> bool {
    v.is_finite() && (low..=high).contains(&v)
}

fn fits(v: Option<f64>, low: f64, high: f64) -> bool {
    v.is_none_or(|v| within(v, low, high))
}

/// Whether a study's case is of corroding contacts.
pub fn is_corrosion(case: &Value) -> bool {
    case.get("solver").and_then(Value::as_str) == Some(SOLVER)
}

fn check(ok: bool, message: impl Into<String>) -> Result<()> {
    if ok { Ok(()) } else { Err(bad(message)) }
}

impl Setup {
    /// The settings of a study's case.
    pub fn of(case: &Value) -> Result<Self> {
        let mut object = case.as_object().filter(|_| is_corrosion(case)).cloned().ok_or_else(|| bad("not a study of corrosion"))?;
        object.remove("solver");
        serde_json::from_value(Value::Object(object)).map_err(|e| bad(format!("corrosion case: {e}")))
    }

    pub fn case(&self) -> Result<Value> {
        self.validate()?;
        let mut object = Map::from_iter([("solver".to_string(), json!(SOLVER))]);
        match serde_json::to_value(self).map_err(|e| bad(e.to_string()))? {
            Value::Object(fields) => object.extend(fields),
            _ => return Err(bad("corrosion case")),
        }
        Ok(Value::Object(object))
    }

    /// The settings are ones the companion takes.
    pub fn validate(&self) -> Result<()> {
        check(self.years > 0.0 && within(self.years, 0.0, MAX_YEARS), format!("above 0 and at most {MAX_YEARS} years"))?;
        check((1..=MAX_PERIODS).contains(&self.periods.len()), format!("1 to {MAX_PERIODS} periods of air"))?;
        for (at, p) in self.periods.iter().enumerate() {
            let n = &p.name;
            check(!n.trim().is_empty() && !self.periods[..at].iter().any(|o| o.name == *n), "periods need different names")?;
            check(within(p.days, 0.04, 36_525.0), format!("{n}: 0.04 to 36525 days"))?;
            check(within(p.temperature_c, -40.0, 120.0), format!("{n}: -40 to 120 °C"))?;
            check(within(p.relative_humidity_pct, 0.0, 100.0), format!("{n}: a humidity of 0 to 100 %"))?;
            let a = &p.air;
            let gases = [a.h2s_ppb, a.no2_ppb, a.so2_ppb, a.hcl_ppb, a.o3_ppb, a.chloride_mg_per_m2_day];
            check(gases.iter().all(|g| within(*g, 0.0, 1e5)), format!("{n}: gases of 0 to 1e5 ppb, salt of 0 to 1e5 mg/(m² day)"))?;
            check(within(p.surface_rise_k, -50.0, 200.0), format!("{n}: surfaces 50 K colder to 200 K warmer than the air"))?;
            check(within(p.current_a, 0.0, 1e5) && within(p.passes_per_day, 0.0, 1e8), format!("{n}: a current and passes of at least 0"))?;
        }
        check((1..=MAX_SURFACES).contains(&self.surfaces.len()), format!("1 to {MAX_SURFACES} surfaces"))?;
        for (at, s) in self.surfaces.iter().enumerate() {
            let n = &s.name;
            check(!n.trim().is_empty() && !self.surfaces[..at].iter().any(|o| o.name == *n), "surfaces need different names")?;
            check((1..=MAX_LAYERS).contains(&s.layers.len()), format!("{n}: 1 to {MAX_LAYERS} layers"))?;
            check(within(s.wear_m_per_pass, 0.0, 1e-3), format!("{n}: wear of 0 to 1 mm a pass"))?;
            for (i, l) in s.layers.iter().enumerate() {
                let last = i + 1 == s.layers.len();
                check(l.thickness_m.is_none() == last, format!("{n}: every layer but the last, the part itself, has a thickness"))?;
                check(fits(l.thickness_m, 1e-9, 1e-2), format!("{n}: coatings of 1 nm to 10 mm"))?;
                check(within(l.pores_per_cm2, 0.0, 1e6) && fits(l.rate_factor, 0.0, 1e4), format!("{n}: pores and a rate factor of at least 0"))?;
            }
        }
        if let Some(c) = &self.contact {
            check(c.surfaces[0] != c.surfaces[1], "a contact is between two different surfaces")?;
            for s in &c.surfaces {
                check(self.surfaces.iter().any(|o| o.name == *s), format!("the contact names {s}, which is not a surface of the study"))?;
            }
            check(within(c.force_n, 1e-4, 1e6) && fits(c.hardness_pa, 1e6, 1e11), "a contact force of 1e-4 to 1e6 N")?;
            check(
                fits(c.film_broken_m, 1e-10, 1e-3) && fits(c.film_resistivity_ohm_m, 1e-6, 1e15) && fits(c.film_breakdown_v_per_m, 1e5, 1e11),
                "the film's broken thickness, resistivity and breakdown field are above 0",
            )?;
            check(fits(c.film_wiped_m_per_pass, 0.0, 1e-3) && within(c.heating_k_per_w, 0.0, 1e6), "wiping and heating are at least 0")?;
            check(fits(c.limit_ohm, 1e-9, 1e9), "a resistance limit above 0")?;
        }
        for v in &self.other_vapours {
            check(within(v.ppb, 0.0, 1e9), format!("{}: 0 to 1e9 ppb", v.name))?;
            check(v.film_m_per_month_per_ppb.values().all(|r| within(*r, 0.0, 1e-3)), format!("{}: rates of at least 0", v.name))?;
        }
        check(fits(self.pore_creep_ratio, 0.0, 1e6), "a pore creep ratio of 0 to 1e6")?;
        check(fits(self.activation_kj_per_mol, 0.0, 300.0), "an activation energy of 0 to 300 kJ/mol")?;
        check(self.points.is_none_or(|p| (2..=2001).contains(&p)), "2 to 2001 reported times")
    }
}

// ---------------------------------------------------------------- what a run found

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default)]
pub struct PeriodResult {
    pub name: String,
    pub surface_humidity_pct: f64,
    pub dew: bool,
    pub silver_film_angstrom_per_30_days: f64,
    pub copper_film_angstrom_per_30_days: f64,
    /// ISA-71.04's class: G1 mild, G2 moderate, G3 harsh, GX severe.
    pub severity: String,
}

/// A surface at each of the result's days.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default)]
pub struct SurfaceResult {
    pub name: String,
    pub film_m: Vec<f64>,
    pub metal_lost_m: Vec<f64>,
    /// The part covered by what crept out of the pores, 0 to 1.
    pub pore_cover: Vec<f64>,
    pub outside_now: String,
    pub layers_gone_after_days: Vec<f64>,
}

/// The contact at each of the result's days.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default)]
pub struct ContactResult {
    pub surfaces: Vec<String>,
    /// As a small signal finds it, and while it carries its current.
    pub resistance_ohm: Vec<f64>,
    pub resistance_with_current_ohm: Vec<f64>,
    pub temperature_c: Vec<f64>,
    pub hottest_c: f64,
    /// The worst of all days, also between the result's.
    pub highest_ohm: f64,
    pub highest_after_days: f64,
    pub limit_reached_after_days: Option<f64>,
    pub film_broken_through_days: f64,
    pub galvanic_v: f64,
    pub galvanic_risk: bool,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct CorrosionResult {
    pub days: Vec<f64>,
    pub periods: Vec<PeriodResult>,
    pub surfaces: Vec<SurfaceResult>,
    #[serde(default)]
    pub contact: Option<ContactResult>,
    pub dew_days: f64,
    #[serde(default)]
    pub notes: Vec<String>,
}

/// Reads a run's `corrosion_report.json`.
pub fn read_report(text: &str) -> Result<CorrosionResult> {
    serde_json::from_str(text).map_err(|e| bad(format!("corrosion report: {e}")))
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
        assert!(is_corrosion(&case));
        assert_eq!(Setup::of(&case).unwrap(), s);
        assert_eq!(crate::airflow::requirements(&case), vec![crate::airflow::CONTACT_CORROSION]);
        assert_eq!(crate::profile_for_solver(SOLVER), Some("electrochem-corrosion"));
        assert!(Setup::of(&json!({"solver": "poisson1d"})).is_err());
        for metal in Metal::ALL {
            assert_eq!(serde_json::to_value(metal).unwrap(), metal.id());
        }
    }

    #[test]
    fn settings_the_companion_cannot_run_are_refused() {
        for edit in [
            (|s: &mut Setup| s.years = f64::NAN) as fn(&mut Setup),
            |s| s.periods.clear(),
            |s| s.periods[0].relative_humidity_pct = 101.0,
            |s| s.periods[0].air.h2s_ppb = -1.0,
            |s| s.periods.push(s.periods[0].clone()),
            |s| s.surfaces[0].layers[0].thickness_m = None,
            |s| s.surfaces[0].layers.clear(),
            |s| s.surfaces.push(s.surfaces[0].clone()),
            |s| s.contact.as_mut().unwrap().surfaces[1] = "ghost".into(),
            |s| s.contact.as_mut().unwrap().force_n = 0.0,
            |s| s.points = Some(1),
        ] {
            let mut s = setup();
            edit(&mut s);
            assert!(s.case().is_err(), "{s:?}");
        }
    }
}
