//! Electromagnets beside an X-ray tube (`xray_tube_steering`): the current in their coils bends
//! the electron beam inside the tube, which moves the focal spot on the anode and with it the
//! X-ray beam that passes a fixed opening.
//!
//! The study has no bodies of the model: the tube is its cathode, its target and its voltage, and
//! a magnet its winding and its core. Its case is therefore the settings themselves, in the
//! companion's units (metres, amperes, tesla).
use crate::{Error, Result};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Map, Value, json};

pub const SOLVER: &str = "xray_tube_steering";
/// The template a new study starts from.
pub const TEMPLATE: &str = "xray-tube-steering";
pub const MAX_COILS: usize = 8;
pub const MAX_STEPS: usize = 201;
pub const MAX_ELECTRONS: usize = 5_000;

fn bad(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

/// The tube: electrons leave the cathode's middle for the target on the anode.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Tube {
    /// The tube's voltage, kV.
    pub tube_kvp: f64,
    pub cathode_m: [f64; 3],
    /// Where the beam strikes the anode with no magnet.
    pub target_m: [f64; 3],
    /// Out of the anode's face.
    pub anode_normal: [f64; 3],
    /// The length from the cathode over which the voltage falls; the electrons coast the rest.
    /// Absent: all the way.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub accelerating_m: Option<f64>,
    /// The electron beam's width and length (default 1 mm each).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub focal_spot_m: Option<[f64; 2]>,
    /// The tube's current, mA: gives the power on the spot.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tube_ma: Option<f64>,
}

/// An iron or ferrite rod in the middle of a coil.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Core {
    pub radius_m: f64,
    pub length_m: f64,
    /// Default 2000.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub relative_permeability: Option<f64>,
    /// The flux density it cannot pass, T (ferrite 0.4, electrical steel 2; default 2).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub saturation_t: Option<f64>,
}

/// An electromagnet: a round winding, with or without a core.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Coil {
    pub name: String,
    pub center_m: [f64; 3],
    /// The field points this way inside the coil for a current above 0.
    pub axis: [f64; 3],
    pub turns: f64,
    pub inner_radius_m: f64,
    pub outer_radius_m: f64,
    pub length_m: f64,
    /// Used where the sweep does not set it.
    pub current_a: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub core: Option<Core>,
    /// The copper's diameter: gives the resistance, the heat and the voltage to hold a current.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wire_diameter_m: Option<f64>,
}

/// The currents tried, evenly from `from` to `to`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Sweep {
    /// The coil whose current, A, is swept. Absent: the values multiply all coils' currents.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coil: Option<String>,
    pub from: f64,
    pub to: f64,
    pub steps: usize,
}

/// A rectangle: the opening the X-rays pass, or the detector they land on.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Window {
    pub center_m: [f64; 3],
    /// Towards the focal spot.
    pub normal: [f64; 3],
    /// Its height direction; its width runs along `up × normal`.
    pub up: [f64; 3],
    pub width_m: f64,
    pub height_m: f64,
}

/// The whole case but its solver's name.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Setup {
    pub tube: Tube,
    pub coils: Vec<Coil>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sweep: Option<Sweep>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aperture: Option<Window>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub detector: Option<Window>,
    /// An even field everywhere, T.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub background_field_t: Option<[f64; 3]>,
    /// The time to go from one end of the sweep to the other, ms: gives the voltage it takes.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub switch_ms: Option<f64>,
    /// Electrons followed for each current (default 200).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub electrons: Option<usize>,
}

fn above(v: f64, high: f64) -> bool {
    v.is_finite() && v > 0.0 && v <= high
}

fn place(v: &[f64; 3]) -> bool {
    v.iter().all(|x| x.is_finite() && x.abs() < 1e6)
}

fn direction(v: &[f64; 3]) -> bool {
    place(v) && v.iter().any(|x| x.abs() > 1e-9)
}

/// Whether a study's case is of a steered X-ray tube.
pub fn is_tube_steering(case: &Value) -> bool {
    case.get("solver").and_then(Value::as_str) == Some(SOLVER)
}

impl Setup {
    /// The settings of a study's case.
    pub fn of(case: &Value) -> Result<Self> {
        let mut object = case.as_object().filter(|_| is_tube_steering(case)).cloned().ok_or_else(|| bad("not a study of an X-ray tube"))?;
        object.remove("solver");
        serde_json::from_value(Value::Object(object)).map_err(|e| bad(format!("X-ray tube case: {e}")))
    }

    pub fn case(&self) -> Result<Value> {
        self.validate()?;
        let mut object = Map::from_iter([("solver".to_string(), json!(SOLVER))]);
        match serde_json::to_value(self).map_err(|e| bad(e.to_string()))? {
            Value::Object(fields) => object.extend(fields),
            _ => return Err(bad("X-ray tube case")),
        }
        Ok(Value::Object(object))
    }

    /// The settings are ones the companion takes; it checks how the tube's parts lie to each other.
    pub fn validate(&self) -> Result<()> {
        let t = &self.tube;
        if !(t.tube_kvp.is_finite() && (1.0..=500.0).contains(&t.tube_kvp)) {
            return Err(bad("tube: the voltage is 1 to 500 kV"));
        }
        if !place(&t.cathode_m) || !place(&t.target_m) || t.cathode_m == t.target_m || !direction(&t.anode_normal) {
            return Err(bad("tube: give the cathode and the target apart, and the anode's normal"));
        }
        if t.accelerating_m.is_some_and(|a| !above(a, 10.0)) || t.tube_ma.is_some_and(|i| !above(i, 1e5)) {
            return Err(bad("tube: the accelerating length and the tube's current are above 0"));
        }
        if t.focal_spot_m.is_some_and(|s| !s.iter().all(|w| w.is_finite() && (0.0..=0.1).contains(w))) {
            return Err(bad("tube: the focal spot is 0 to 100 mm"));
        }
        if self.coils.len() > MAX_COILS {
            return Err(bad(format!("at most {MAX_COILS} coils")));
        }
        for (at, c) in self.coils.iter().enumerate() {
            let n = &c.name;
            if n.trim().is_empty() || self.coils[..at].iter().any(|o| o.name == *n) {
                return Err(bad("coils need different names"));
            }
            if !place(&c.center_m) || !direction(&c.axis) {
                return Err(bad(format!("{n}: a centre and an axis")));
            }
            if !above(c.turns, 1e6) || !above(c.length_m, 10.0) || !(c.current_a.is_finite() && c.current_a.abs() <= 1e5) {
                return Err(bad(format!("{n}: turns and a length above 0, and a current of at most 1e5 A")));
            }
            if !above(c.inner_radius_m, 10.0) || !above(c.outer_radius_m, 10.0) || c.inner_radius_m >= c.outer_radius_m {
                return Err(bad(format!("{n}: an inner radius above 0 and a larger outer one")));
            }
            if let Some(core) = &c.core {
                if !above(core.radius_m, c.inner_radius_m * (1.0 + 1e-9)) || !above(core.length_m, 10.0) {
                    return Err(bad(format!("{n}: a core that fits inside the winding, with a length above 0")));
                }
                if core.relative_permeability.is_some_and(|m| !(m.is_finite() && (1.0..=1e6).contains(&m)))
                    || core.saturation_t.is_some_and(|b| !above(b, 10.0))
                {
                    return Err(bad(format!("{n}: the core's permeability is 1 to 1e6 and its saturation above 0 and at most 10 T")));
                }
            }
            // Round wires fill a winding to pi / (2 sqrt 3) of its section at best.
            let room = (c.outer_radius_m - c.inner_radius_m) * c.length_m * 1.16;
            if c.wire_diameter_m.is_some_and(|d| !above(d, 0.1) || c.turns * d * d > room) {
                return Err(bad(format!("{n}: {} turns of this wire do not fit the winding", c.turns)));
            }
        }
        if let Some(s) = &self.sweep {
            if !(2..=MAX_STEPS).contains(&s.steps) {
                return Err(bad(format!("sweep: 2 to {MAX_STEPS} values")));
            }
            if ![s.from, s.to].iter().all(|v| v.is_finite() && v.abs() <= 1e5) || s.from == s.to {
                return Err(bad("sweep: two different values of at most 1e5"));
            }
            if let Some(name) = s.coil.as_ref().filter(|n| !self.coils.iter().any(|c| c.name == **n)) {
                return Err(bad(format!("sweep: no coil is called {name}")));
            }
        }
        for (window, what) in [(&self.aperture, "opening"), (&self.detector, "detector")] {
            let Some(w) = window else { continue };
            if !place(&w.center_m) || !direction(&w.normal) || !direction(&w.up) || !above(w.width_m, 100.0) || !above(w.height_m, 100.0) {
                return Err(bad(format!("{what}: a centre, a normal, an up direction and a size above 0")));
            }
        }
        if self.detector.is_some() && self.aperture.is_none() {
            return Err(bad("a detector needs the opening the X-rays pass"));
        }
        if self.background_field_t.is_some_and(|b| !b.iter().all(|b| b.is_finite() && b.abs() <= 10.0)) {
            return Err(bad("the background field is at most 10 T"));
        }
        if self.switch_ms.is_some_and(|t| !above(t, 1e6)) {
            return Err(bad("the switching time is above 0 ms"));
        }
        if self.electrons.is_some_and(|n| !(1..=MAX_ELECTRONS).contains(&n)) {
            return Err(bad(format!("1 to {MAX_ELECTRONS} electrons")));
        }
        Ok(())
    }
}

// ---------------------------------------------------------------- what a run found

/// The beam at one value of the sweep. What needs an electron on the anode is absent when none
/// gets there, and the X-ray beam's entries without an opening.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default)]
pub struct SteeringPoint {
    pub value: f64,
    pub currents_a: Vec<f64>,
    pub focal_spot_m: Option<[f64; 3]>,
    /// From the place without current: across the anode and up its slope.
    pub shift_m: Option<[f64; 2]>,
    pub spot_size_m: Option<[f64; 2]>,
    pub missed_fraction: f64,
    pub peak_field_t: f64,
    /// The most flux density in each coil's core.
    pub core_flux_t: Vec<Option<f64>>,
    pub beam_direction: Option<[f64; 3]>,
    /// The X-ray beam's turn, across the opening and up it.
    pub beam_turn_deg: Option<[f64; 2]>,
    /// How far the beam's middle moves on the detector, across and up.
    pub detector_shift_m: Option<[f64; 2]>,
    pub spot_power_w: Option<f64>,
    pub spot_w_per_mm2: Option<f64>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default)]
pub struct CoilResult {
    pub name: String,
    pub inductance_h: f64,
    pub largest_current_a: f64,
    pub ampere_turns: f64,
    pub resistance_ohm: Option<f64>,
    pub heat_w: Option<f64>,
    pub current_density_a_per_mm2: Option<f64>,
    /// To hold the largest current, and to change it within the switching time.
    pub hold_v: Option<f64>,
    pub switch_v: Option<f64>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct SteeringResult {
    pub tube_kvp: f64,
    pub electron_speed_over_c: f64,
    pub focal_spot_at_rest_m: [f64; 3],
    /// The anode's two axes the shifts are along.
    pub anode_width_axis: [f64; 3],
    pub anode_slope_axis: [f64; 3],
    /// The spot's shift for one more unit of the swept value.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub shift_per_unit_m: Option<[f64; 2]>,
    pub points: Vec<SteeringPoint>,
    pub coils: Vec<CoilResult>,
    #[serde(default)]
    pub notes: Vec<String>,
}

impl SteeringResult {
    /// The focal spot's shift, the X-ray beam's turn and its shift on the detector at a value of
    /// the sweep, on a straight line between the two points beside it.
    pub fn at(&self, value: f64) -> SteeringPoint {
        let mut sorted: Vec<&SteeringPoint> = self.points.iter().collect();
        sorted.sort_by(|a, b| a.value.total_cmp(&b.value));
        let after = sorted.partition_point(|p| p.value < value);
        let (Some(a), Some(b)) = (sorted.get(after.saturating_sub(1)), sorted.get(after).or(sorted.last())) else {
            return SteeringPoint::default();
        };
        let part = if b.value > a.value { ((value - a.value) / (b.value - a.value)).clamp(0.0, 1.0) } else { 0.0 };
        let mix = |x: f64, y: f64| x + part * (y - x);
        let pair = |x: Option<[f64; 2]>, y: Option<[f64; 2]>| x.zip(y).map(|(x, y)| [mix(x[0], y[0]), mix(x[1], y[1])]);
        SteeringPoint {
            value,
            currents_a: a.currents_a.iter().zip(&b.currents_a).map(|(x, y)| mix(*x, *y)).collect(),
            shift_m: pair(a.shift_m, b.shift_m),
            spot_size_m: pair(a.spot_size_m, b.spot_size_m),
            missed_fraction: mix(a.missed_fraction, b.missed_fraction),
            peak_field_t: mix(a.peak_field_t, b.peak_field_t),
            beam_turn_deg: pair(a.beam_turn_deg, b.beam_turn_deg),
            detector_shift_m: pair(a.detector_shift_m, b.detector_shift_m),
            ..Default::default()
        }
    }
}

/// Reads a run's `steering_report.json`.
pub fn read_report(text: &str) -> Result<SteeringResult> {
    serde_json::from_str(text).map_err(|e| bad(format!("steering report: {e}")))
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
        assert!(is_tube_steering(&case));
        assert_eq!(Setup::of(&case).unwrap(), s);
        assert_eq!(crate::airflow::requirements(&case), vec![crate::airflow::XRAY_TUBE_STEERING]);
        assert_eq!(crate::profile_for_solver(SOLVER), Some("particle-transport"));
        assert!(Setup::of(&json!({"solver": "poisson1d"})).is_err());
    }

    #[test]
    fn settings_the_companion_cannot_run_are_refused() {
        for edit in [
            (|s: &mut Setup| s.tube.tube_kvp = f64::NAN) as fn(&mut Setup),
            |s| s.tube.cathode_m = s.tube.target_m,
            |s| s.coils[0].axis = [0.0; 3],
            |s| s.coils.push(s.coils[0].clone()),
            |s| s.coils[0].inner_radius_m = s.coils[0].outer_radius_m,
            |s| s.coils[0].core.as_mut().unwrap().radius_m = 1.0,
            |s| s.coils[0].wire_diameter_m = Some(0.003),
            |s| s.sweep.as_mut().unwrap().coil = Some("ghost".into()),
            |s| s.sweep.as_mut().unwrap().steps = 1,
            |s| s.aperture = None,
            |s| s.electrons = Some(0),
        ] {
            let mut s = setup();
            edit(&mut s);
            assert!(s.case().is_err(), "{s:?}");
        }
    }

    #[test]
    fn a_current_between_two_runs_is_read_off_the_line_between_them() {
        let point = |value: f64, x: f64| SteeringPoint { value, shift_m: Some([x, 0.0]), currents_a: vec![value], ..Default::default() };
        let mut r = SteeringResult { points: vec![point(2.0, 4e-3), point(-2.0, -4e-3), point(0.0, 0.0)], ..Default::default() };
        assert_eq!(r.at(1.0).shift_m, Some([2e-3, 0.0]));
        assert_eq!(r.at(-0.5).currents_a, vec![-0.5]);
        // Beyond the ends the last point stands.
        assert_eq!((r.at(9.0).shift_m, r.at(-9.0).shift_m), (Some([4e-3, 0.0]), Some([-4e-3, 0.0])));
        // No electron lands at 2: nothing can be said towards it.
        r.points[0].shift_m = None;
        assert_eq!(r.at(1.0).shift_m, None);
        assert_eq!(SteeringResult::default().at(1.0).shift_m, None);
    }
}
