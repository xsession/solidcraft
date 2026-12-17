//! Ionic wind in an airflow study of the model: thin high-voltage wires (emitters) above
//! grounded rings or plates (collectors), as in an ionic thruster or a levitator. The companion
//! (`ionic_wind_v1`) solves the electric field with the ions' own charge, the corona current from
//! each wire (Peek's onset field and Kaptsov's condition, the wire finer than the cells) and
//! the push of the ions on the air, then runs the airflow with that push. It reports the
//! current, the power, the thrust and the thrust per watt (`ion_wind.json`), and the field, the
//! charge and the push as a field file (`ion_wind.vti`).
//!
//! Emitter bodies are wires: lumped, with no cell of their own, their surface giving the wire's
//! path through the cells. Their diameter is given, since the design's wire is usually drawn
//! thicker than the real one. Collector bodies are conductors that take the ions.
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::case_scene::part_name;
use crate::{Error, Result};

/// At most this many emitters and collectors each.
pub const MAX_ELECTRODES: usize = 16;
/// The highest voltage an electrode may be given, kV.
pub const MAX_KV: f64 = 500.0;
/// The domain's sides, as the companion names them.
pub const SIDES: [&str; 6] = ["left", "right", "bottom", "top", "front", "back"];

/// A wire at high voltage that gives off ions (a corona).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelEmitter {
    pub body: String,
    /// The wire's voltage, kV (negative for a negative corona).
    pub voltage_kv: f64,
    /// The real wire's diameter, mm: it sets where the corona starts.
    pub wire_diameter_mm: f64,
}

/// A conductor the ions land on.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelCollector {
    pub body: String,
    /// Its voltage, kV; 0 is grounded.
    #[serde(default)]
    pub voltage_kv: f64,
}

/// The electrodes of an ionic wind study and the air's state.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelIonWind {
    pub emitters: Vec<ModelEmitter>,
    pub collectors: Vec<ModelCollector>,
    /// The air's density relative to 20 °C and 1 atm (Peek's δ); none is 1.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub relative_air_density: Option<f64>,
    /// How smooth the wire is, 0.3 to 1 (Peek's m); none is 1, a clean polished wire.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub surface_factor: Option<f64>,
    /// Sides of the domain that are grounded (`left` … `back`); the others insulate.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub grounded_sides: Vec<String>,
}

impl ModelIonWind {
    pub fn validate(&self) -> Result<()> {
        if self.emitters.is_empty() || self.collectors.is_empty() {
            return Err(Error::Invalid("ionic wind needs at least one emitter and one collector".into()));
        }
        if self.emitters.len() > MAX_ELECTRODES || self.collectors.len() > MAX_ELECTRODES {
            return Err(Error::Limit(format!("ionic wind takes at most {MAX_ELECTRODES} emitters and {MAX_ELECTRODES} collectors")));
        }
        let mut seen = std::collections::BTreeSet::new();
        let name = |body: &str| -> Result<()> {
            if body.trim().is_empty() || body.len() > 200 || body.chars().any(char::is_control) {
                return Err(Error::Invalid("an electrode's body must be 1 to 200 characters without control characters".into()));
            }
            Ok(())
        };
        let kv = |v: f64, body: &str| -> Result<()> {
            if !(v.is_finite() && v.abs() <= MAX_KV) {
                return Err(Error::Invalid(format!("{body}: a voltage is a number of kV up to {MAX_KV}")));
            }
            Ok(())
        };
        for e in &self.emitters {
            name(&e.body)?;
            kv(e.voltage_kv, &e.body)?;
            if !(e.wire_diameter_mm.is_finite() && e.wire_diameter_mm > 0.0 && e.wire_diameter_mm <= 10.0) {
                return Err(Error::Invalid(format!("{}: a wire's diameter is more than 0 and at most 10 mm", e.body)));
            }
            if !seen.insert(e.body.as_str()) {
                return Err(Error::Invalid(format!("{} is an electrode twice", e.body)));
            }
        }
        for c in &self.collectors {
            name(&c.body)?;
            kv(c.voltage_kv, &c.body)?;
            if !seen.insert(c.body.as_str()) {
                return Err(Error::Invalid(format!("{} is an electrode twice", c.body)));
            }
        }
        let reference = self.collectors.iter().map(|c| c.voltage_kv).sum::<f64>() / self.collectors.len() as f64;
        let above = self.emitters.iter().filter(|e| e.voltage_kv > reference).count();
        if !(above == self.emitters.len() || above == 0) || self.emitters.iter().any(|e| e.voltage_kv == reference) {
            return Err(Error::Invalid("every emitter must be above the collectors' voltage, or every one below it".into()));
        }
        if self.relative_air_density.is_some_and(|d| !(d.is_finite() && (0.1..=3.0).contains(&d))) {
            return Err(Error::Invalid("the relative air density is 0.1 to 3".into()));
        }
        if self.surface_factor.is_some_and(|m| !(m.is_finite() && (0.3..=1.0).contains(&m))) {
            return Err(Error::Invalid("the surface factor is 0.3 to 1".into()));
        }
        for side in &self.grounded_sides {
            if !SIDES.contains(&side.as_str()) {
                return Err(Error::Invalid(format!("{side} is not a side: use {}", SIDES.join(", "))));
            }
        }
        Ok(())
    }

    /// Every body named as an electrode.
    pub fn bodies(&self) -> impl Iterator<Item = &str> {
        self.emitters.iter().map(|e| e.body.as_str()).chain(self.collectors.iter().map(|c| c.body.as_str()))
    }

    /// The case's `ion_wind` block, in the companion's units, with the bodies' case names.
    pub fn case_block(&self) -> Value {
        let mut block = json!({
            "emitters": self.emitters.iter().map(|e| json!({
                "body": part_name(&e.body),
                "voltage_v": e.voltage_kv * 1000.0,
                "wire_diameter_m": e.wire_diameter_mm / 1000.0,
            })).collect::<Vec<_>>(),
            "collectors": self.collectors.iter().map(|c| json!({
                "body": part_name(&c.body),
                "voltage_v": c.voltage_kv * 1000.0,
            })).collect::<Vec<_>>(),
            "grounded_sides": self.grounded_sides,
        });
        if let Some(d) = self.relative_air_density {
            block["relative_air_density"] = json!(d);
        }
        if let Some(m) = self.surface_factor {
            block["surface_factor"] = json!(m);
        }
        block
    }
}
