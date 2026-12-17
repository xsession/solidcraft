//! X-rays in a CT detector's scintillator crystal (`xray_scintillator`): the tube's beam through
//! its filters and the patient, the energy it leaves in an array of crystal pixels, the light that
//! makes and how much of it reaches each photodiode, put against room light that leaked in.
//!
//! The study has no bodies of the model: one pixel and its neighbours stand for the whole array.
//! Its case is therefore the settings themselves; only the room light comes from another study, an
//! optical one of the detector's box (`optics::ModelRoomLight`).
use crate::optics::OpticsResult;
use crate::{Error, Result};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Map, Value, json};
use std::collections::BTreeMap;

pub const SOLVER: &str = "xray_scintillator";
/// The template a new study starts from.
pub const TEMPLATE: &str = "ct-scintillator";
/// The materials the companion knows by name.
pub const MATERIALS: &[&str] = &[
    "gos",
    "csi",
    "cdwo4",
    "lyso",
    "tio2_epoxy",
    "aluminium",
    "copper",
    "titanium",
    "tungsten",
    "lead",
    "silicon",
    "water",
    "pmma",
    "polyethylene",
    "carbon",
    "air",
];
/// The crystals whose light the companion knows.
pub const CRYSTALS: &[&str] = &["gos", "csi", "cdwo4", "lyso"];
pub const MAX_PHOTONS: usize = 20_000_000;
pub const MAX_LAYERS: usize = 16;
/// Points of a spectrum.
pub const MAX_SPECTRUM: usize = 1_000;

fn bad(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

/// A material by name (gos, csi, cdwo4, lyso, tio2_epoxy, aluminium, copper, titanium, tungsten,
/// lead, silicon, water, pmma, polyethylene, carbon, air), or its atoms and density.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(untagged)]
pub enum Material {
    Named(String),
    Custom(CustomMaterial),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CustomMaterial {
    /// Atoms per formula unit, by symbol.
    pub atoms: BTreeMap<String, f64>,
    pub density_g_per_cm3: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Layer {
    pub material: Material,
    pub thickness_mm: f64,
}

/// The X-ray beam: a tube's voltage, or a spectrum.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Beam {
    /// The tube's peak voltage, kV.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tube_kvp: Option<f64>,
    /// Default 8.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub anode_angle_deg: Option<f64>,
    /// The tube's measured half-value layer without the object, mm of aluminium; the spectrum is
    /// fitted to it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub half_value_layer_mm_al: Option<f64>,
    /// `[keV, photons]` points instead of a tube.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub spectrum: Vec<[f64; 2]>,
    /// The tube's window and filters.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub filters: Vec<Layer>,
    /// The patient or phantom between the tube and the detector.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub object: Vec<Layer>,
    /// The dose rate in air at the detector without the object, mGy/s: gives currents and noise.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub air_kerma_mgy_per_s: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Array {
    pub crystal: Material,
    pub thickness_mm: f64,
    /// From one pixel to the next along x and y, septum included.
    pub pitch_mm: [f64; 2],
    /// The white wall between pixels.
    pub septum_mm: f64,
    /// Default titania in epoxy.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub septum: Option<Material>,
}

/// The light in the crystal. Absent values are the companion's: those of the named crystal, white
/// walls that send 95 % back, glue of index 1.5, a photodiode that turns 70 % into electrons.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Light {
    /// Photons of light per keV absorbed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub yield_per_kev: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wavelength_nm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub refractive_index: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scattering_per_mm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub absorption_per_mm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub septum_reflectance: Option<f64>,
    /// The part of the light on a septum that goes on into the next pixel.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub septum_transmittance: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cover_reflectance: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coupling_index: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub diode_quantum_efficiency: Option<f64>,
}

/// Room light on the detector's face.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StrayLight {
    pub illuminance_lux: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub luminous_efficacy_lm_per_w: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wavelength_nm: Option<f64>,
    /// The part that gets through the cover over the crystal (default 0.01).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cover_transmittance: Option<f64>,
}

/// The whole case but its solver's name.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Setup {
    pub beam: Beam,
    pub array: Array,
    #[serde(default)]
    pub light: Light,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stray_light: Option<StrayLight>,
    /// The time one reading gathers signal for, ms (default 0.3).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub view_ms: Option<f64>,
    /// X-ray photons followed (default 500 000).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub photons: Option<usize>,
    /// Light photons followed (default 400 000).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub light_photons: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seed: Option<u64>,
}

fn within(v: f64, low: f64, high: f64) -> bool {
    v.is_finite() && (low..=high).contains(&v)
}

fn above(v: f64, high: f64) -> bool {
    v.is_finite() && v > 0.0 && v <= high
}

impl Material {
    fn validate(&self, what: &str) -> Result<()> {
        match self {
            Self::Named(name) if !MATERIALS.contains(&name.as_str()) => {
                Err(bad(format!("{what}: no material is called {name}; use {}, or give its atoms and density", MATERIALS.join(", "))))
            }
            Self::Named(_) => Ok(()),
            Self::Custom(c) if c.atoms.is_empty() || c.atoms.len() > 16 || !c.atoms.values().all(|n| above(*n, 1e4)) => {
                Err(bad(format!("{what}: 1 to 16 kinds of atoms, each a count above 0")))
            }
            Self::Custom(c) if !above(c.density_g_per_cm3, 25.0) => Err(bad(format!("{what}: a density above 0 and at most 25 g/cm³"))),
            Self::Custom(_) => Ok(()),
        }
    }
}

impl Setup {
    /// The settings of a study's case.
    pub fn of(case: &Value) -> Result<Self> {
        let mut object = case.as_object().filter(|_| is_scintillator(case)).cloned().ok_or_else(|| bad("not a scintillator study"))?;
        object.remove("solver");
        serde_json::from_value(Value::Object(object)).map_err(|e| bad(format!("scintillator case: {e}")))
    }

    pub fn case(&self) -> Result<Value> {
        self.validate()?;
        let mut object = Map::from_iter([("solver".to_string(), json!(SOLVER))]);
        match serde_json::to_value(self).map_err(|e| bad(e.to_string()))? {
            Value::Object(fields) => object.extend(fields),
            _ => return Err(bad("scintillator case")),
        }
        Ok(Value::Object(object))
    }

    /// The settings are ones the companion takes; it checks the elements and the tube's fit.
    pub fn validate(&self) -> Result<()> {
        let b = &self.beam;
        if b.tube_kvp.is_some() != b.spectrum.is_empty() {
            return Err(bad("beam: give the tube's voltage or a spectrum, one of them"));
        }
        if b.tube_kvp.is_some_and(|v| !within(v, 20.0, 200.0)) {
            return Err(bad("beam: a tube's voltage is 20 to 200 kV"));
        }
        if b.anode_angle_deg.is_some_and(|a| !within(a, 1.0, 90.0)) {
            return Err(bad("beam: the anode's angle is 1 to 90 degrees"));
        }
        if b.half_value_layer_mm_al.is_some_and(|h| !above(h, 100.0)) {
            return Err(bad("beam: the half-value layer is above 0 and at most 100 mm of aluminium"));
        }
        if b.spectrum.len() > MAX_SPECTRUM || !b.spectrum.iter().all(|[e, n]| within(*e, 16.0, 200.0) && within(*n, 0.0, 1e30)) {
            return Err(bad(format!("beam: a spectrum has at most {MAX_SPECTRUM} points from 16 to 200 keV, with numbers of 0 or more")));
        }
        if b.filters.len() > MAX_LAYERS || b.object.len() > MAX_LAYERS {
            return Err(bad(format!("beam: at most {MAX_LAYERS} filters and as many object layers")));
        }
        for layer in b.filters.iter().chain(&b.object) {
            layer.material.validate("beam")?;
            if !within(layer.thickness_mm, 0.0, 10_000.0) {
                return Err(bad("beam: a layer is 0 to 10000 mm thick"));
            }
        }
        if b.air_kerma_mgy_per_s.is_some_and(|k| !above(k, 1e6)) {
            return Err(bad("beam: the dose rate is above 0 and at most 1e6 mGy/s"));
        }
        let a = &self.array;
        a.crystal.validate("crystal")?;
        if let Some(septum) = &a.septum {
            septum.validate("septum")?;
        }
        if !above(a.thickness_mm, 100.0) || !a.pitch_mm.iter().all(|p| above(*p, 100.0)) {
            return Err(bad("array: the thickness and the pitch are above 0 and at most 100 mm"));
        }
        if !a.pitch_mm.iter().all(|p| within(a.septum_mm, 0.0, 0.9 * p) && a.septum_mm < 0.9 * p) {
            return Err(bad("array: the septum is thinner than the pitch"));
        }
        let l = &self.light;
        for (value, low, high, what) in [
            (l.yield_per_kev, 0.0, 1000.0, "the yield is 0 to 1000 photons per keV"),
            (l.wavelength_nm, 200.0, 2000.0, "the wavelength is 200 to 2000 nm"),
            (l.refractive_index, 1.0, 4.0, "the refractive index is 1 to 4"),
            (l.scattering_per_mm, 0.0, 1000.0, "scattering is 0 to 1000 per mm"),
            (l.absorption_per_mm, 0.0, 1000.0, "absorption is 0 to 1000 per mm"),
            (l.septum_reflectance, 0.0, 1.0, "the septum sends back 0 to 1 of the light"),
            (l.septum_transmittance, 0.0, 1.0, "the septum passes 0 to 1 of the light"),
            (l.cover_reflectance, 0.0, 1.0, "the cover sends back 0 to 1 of the light"),
            (l.coupling_index, 1.0, 4.0, "the glue's index is 1 to 4"),
            (l.diode_quantum_efficiency, 0.0, 1.0, "the photodiode turns 0 to 1 of the light into electrons"),
        ] {
            if value.is_some_and(|v| !within(v, low, high)) {
                return Err(bad(format!("light: {what}")));
            }
        }
        if l.septum_reflectance.unwrap_or(0.95) + l.septum_transmittance.unwrap_or(0.0) > 1.0 + 1e-12 {
            return Err(bad("light: a septum cannot send back and pass more than all of the light"));
        }
        if let Material::Custom(_) = a.crystal
            && [l.yield_per_kev, l.wavelength_nm, l.refractive_index, l.scattering_per_mm, l.absorption_per_mm].contains(&None)
        {
            return Err(bad("light: a crystal of your own needs its yield, wavelength, refractive index, scattering and absorption"));
        }
        if let Some(s) = &self.stray_light {
            if !within(s.illuminance_lux, 0.0, 1e6) {
                return Err(bad("stray light: the illuminance is 0 to 1e6 lux"));
            }
            if s.luminous_efficacy_lm_per_w.is_some_and(|e| !above(e, 683.0))
                || s.wavelength_nm.is_some_and(|w| !within(w, 200.0, 2000.0))
                || s.cover_transmittance.is_some_and(|c| !within(c, 0.0, 1.0))
            {
                return Err(bad("stray light: up to 683 lm/W, 200 to 2000 nm, and a cover that passes 0 to 1"));
            }
        }
        if self.view_ms.is_some_and(|v| !above(v, 1e6)) {
            return Err(bad("the reading time is above 0 and at most 1e6 ms"));
        }
        if [self.photons, self.light_photons].iter().flatten().any(|n| !(1..=MAX_PHOTONS).contains(n)) {
            return Err(bad(format!("1 to {MAX_PHOTONS} photons")));
        }
        Ok(())
    }
}

/// Whether a study's case is of a scintillator.
pub fn is_scintillator(case: &Value) -> bool {
    case.get("solver").and_then(Value::as_str) == Some(SOLVER)
}

/// The room light an optical run found on a detector plane, as stray light of a scintillator
/// study: its mean, or its brightest cell.
pub fn stray_light_from(result: &OpticsResult, detector: &str, peak: bool, cover_transmittance: Option<f64>) -> Result<StrayLight> {
    let room = result.room_light.as_ref().ok_or_else(|| bad("the optical run followed no room light"))?;
    let found = room.detectors.iter().find(|d| d.name == detector).ok_or_else(|| {
        let names: Vec<&str> = room.detectors.iter().map(|d| d.name.as_str()).collect();
        bad(format!("the run has no detector plane called {detector}; it has {}", names.join(", ")))
    })?;
    // No ray got out: the most that can have leaked stands for the leak.
    let limit = found.fraction_below.map_or(0.0, |f| f * room.illuminance_lux);
    Ok(StrayLight {
        illuminance_lux: if peak { found.peak_lux } else { found.mean_lux }.max(limit),
        luminous_efficacy_lm_per_w: Some(room.luminous_efficacy_lm_per_w),
        wavelength_nm: Some(room.wavelength_nm),
        cover_transmittance,
    })
}

// ---------------------------------------------------------------- what a run found

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct BeamResult {
    pub mean_kev_without_object: f64,
    pub mean_kev_at_detector: f64,
    pub half_value_layer_mm_al: f64,
    /// The part of the photons that gets through the object.
    pub object_transmission: f64,
    /// `[keV, share of the photons]`.
    pub spectrum_without_object: Vec<[f64; 2]>,
    pub spectrum_at_detector: Vec<[f64; 2]>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct XrayResult {
    pub interacting_fraction: f64,
    pub energy_absorbed_in_crystal: f64,
    pub energy_absorbed_in_septa: f64,
    pub energy_through: f64,
    pub energy_back_out: f64,
    pub kev_absorbed_per_photon: f64,
    /// Fluorescence photons absorbed in another pixel, per photon of the beam.
    pub fluorescence_to_other_pixels: f64,
    /// The part of the energy left outside the struck pixel.
    pub crosstalk: f64,
    /// 5 × 5 pixels, rows along y, the struck one in the middle.
    pub energy_by_pixel: Vec<Vec<f64>>,
    /// `[mm from the face, keV per mm per photon]`.
    pub energy_by_depth: Vec<[f64; 2]>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct LightResult {
    pub yield_per_kev: f64,
    pub wavelength_nm: f64,
    pub refractive_index: f64,
    pub scattering_per_mm: f64,
    pub absorption_per_mm: f64,
    /// The part of the light that reaches a photodiode.
    pub collected_mean: f64,
    /// `[mm from the face, part that reaches a photodiode]`.
    pub collected_by_depth: Vec<[f64; 2]>,
    pub electrons_per_absorbed_kev: f64,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct DetectorResult {
    pub electrons_per_photon: f64,
    /// The part of the signal outside the struck pixel, X-rays and light together.
    pub crosstalk: f64,
    pub signal_by_pixel: Vec<Vec<f64>>,
    pub detective_quantum_efficiency: f64,
}

/// One pixel's signal at the given dose rate.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct SignalResult {
    pub air_kerma_without_object_mgy_per_s: f64,
    pub photons_per_mm2_s_without_object: f64,
    pub photons_per_pixel_s: f64,
    pub electrons_per_pixel_s: f64,
    pub current_na: f64,
    pub electrons_per_view: f64,
    pub noise_electrons_per_view: f64,
    pub signal_to_noise: f64,
}

/// What the room light adds to one pixel.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct StrayLightResult {
    pub illuminance_lux: f64,
    pub photons_per_mm2_s: f64,
    pub electrons_per_pixel_s: f64,
    pub current_na: f64,
    pub electrons_per_view: f64,
    /// Its signal over that of the X-rays (with a dose rate).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub over_xray_signal: Option<f64>,
    /// Its noise over that of the X-rays. A steady leak can be taken off; its noise cannot.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub shot_noise_over_xray_noise: Option<f64>,
    /// The illuminance on the face that adds a thousandth of the X-rays' signal.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lux_for_a_thousandth_of_the_signal: Option<f64>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct ScintillatorResult {
    pub beam: BeamResult,
    pub xray: XrayResult,
    pub light: LightResult,
    pub detector: DetectorResult,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub signal: Option<SignalResult>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stray_light: Option<StrayLightResult>,
    #[serde(default)]
    pub notes: Vec<String>,
}

/// Reads a run's `scintillator_report.json`.
pub fn read_report(text: &str) -> Result<ScintillatorResult> {
    serde_json::from_str(text).map_err(|e| bad(format!("scintillator report: {e}")))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::optics::{RoomLightDetector, RoomLightResult};

    fn setup() -> Setup {
        let case = crate::templates().unwrap().into_iter().find(|t| t.id == TEMPLATE).unwrap().case;
        Setup::of(&case).unwrap()
    }

    #[test]
    fn the_template_is_a_case_and_goes_round() {
        let s = setup();
        let case = s.case().unwrap();
        assert!(is_scintillator(&case));
        assert_eq!(Setup::of(&case).unwrap(), s);
        assert_eq!(crate::airflow::requirements(&case), vec![crate::airflow::XRAY_SCINTILLATOR]);
        assert_eq!(crate::profile_for_solver(SOLVER), Some("particle-transport"));
        assert!(Setup::of(&json!({"solver": "poisson1d"})).is_err());
    }

    #[test]
    fn settings_the_companion_cannot_run_are_refused() {
        for edit in [
            (|s: &mut Setup| s.beam.tube_kvp = None) as fn(&mut Setup),
            |s| s.beam.spectrum = vec![[60.0, 1.0]],
            |s| s.beam.tube_kvp = Some(f64::NAN),
            |s| s.beam.filters.push(Layer { material: Material::Named("cheese".into()), thickness_mm: 1.0 }),
            |s| s.array.septum_mm = s.array.pitch_mm[0],
            |s| s.array.crystal = Material::Custom(CustomMaterial { atoms: BTreeMap::from([("I".into(), 1.0)]), density_g_per_cm3: 4.9 }),
            |s| s.light.septum_transmittance = Some(0.2),
            |s| s.photons = Some(0),
            |s| {
                s.stray_light =
                    Some(StrayLight { illuminance_lux: -1.0, luminous_efficacy_lm_per_w: None, wavelength_nm: None, cover_transmittance: None })
            },
        ] {
            let mut s = setup();
            edit(&mut s);
            assert!(s.case().is_err(), "{s:?}");
        }
    }

    /// The optical run's mean or peak is taken over; where no ray got out, the bound it gives.
    #[test]
    fn room_light_of_an_optical_run_becomes_stray_light() {
        let plane = |name: &str, below: Option<f64>| RoomLightDetector {
            name: name.into(),
            mean_lux: if below.is_some() { 0.0 } else { 0.002 },
            peak_lux: if below.is_some() { 0.0 } else { 0.01 },
            fraction_below: below,
            ..Default::default()
        };
        let room = RoomLightResult {
            illuminance_lux: 500.0,
            wavelength_nm: 560.0,
            luminous_efficacy_lm_per_w: 310.0,
            detectors: vec![plane("face", None), plane("dark", Some(3e-6))],
        };
        let result = OpticsResult { room_light: Some(room), ..Default::default() };
        assert_eq!(stray_light_from(&result, "face", false, None).unwrap().illuminance_lux, 0.002);
        let peak = stray_light_from(&result, "face", true, Some(0.05)).unwrap();
        assert_eq!((peak.illuminance_lux, peak.wavelength_nm, peak.cover_transmittance), (0.01, Some(560.0), Some(0.05)));
        assert!((stray_light_from(&result, "dark", false, None).unwrap().illuminance_lux - 1.5e-3).abs() < 1e-12);
        assert!(stray_light_from(&result, "ghost", false, None).is_err());
        assert!(stray_light_from(&OpticsResult::default(), "face", false, None).is_err());
    }
}
