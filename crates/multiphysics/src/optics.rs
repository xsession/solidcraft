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
/// Rays sent back from all detector planes for the room's light.
pub const MAX_ROOM_RAYS: usize = 50_000_000;
pub const MAX_OPENINGS: usize = 64;
/// Wavelengths of a source's spectrum.
pub const MAX_SPECTRUM: usize = 1_000;
pub const MAX_SPINNING: usize = 16;
pub const MAX_SPECTROMETERS: usize = 32;
/// Steps of a spectrum meter's range.
pub const MAX_SPECTRUM_BINS: usize = 2_000;
pub const MAX_CAMERAS: usize = 4;
/// Pixels of all pictures together: a run keeps them, so a design's file stays small.
pub const MAX_PIXELS: usize = 1_500_000;
pub const MAX_CAMERA_SAMPLES: usize = 1_024;
pub const MAX_LIGHT_RAYS: usize = 4_000_000;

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
fn groove_half() -> f64 {
    0.5
}
fn upright() -> [f64; 3] {
    [0.0, 0.0, 1.0]
}
fn visible() -> [f64; 2] {
    [380.0, 780.0]
}
fn spectrum_bins() -> usize {
    80
}
fn view_angle() -> f64 {
    40.0
}
fn picture() -> [usize; 2] {
    [640, 480]
}
fn pixel_samples() -> usize {
    16
}
fn light_rays() -> usize {
    400_000
}
fn fill_light() -> f64 {
    0.08
}
fn is_zero(v: &f64) -> bool {
    *v == 0.0
}
fn is_false(v: &bool) -> bool {
    !*v
}

/// Which way a grating's grooves run.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(tag = "shape", rename_all = "snake_case", deny_unknown_fields)]
pub enum Grooves {
    /// All one way.
    Straight { along: [f64; 3] },
    /// Around an axis, like a disc's tracks.
    Circular { center_mm: [f64; 3], axis: [f64; 3] },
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
        /// How little `index`, then that at 587.6 nm, changes with colour: glass 25 to 85, PMMA
        /// 57, polycarbonate 30. Absent: one index for all light.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        abbe_number: Option<f64>,
    },
    /// Foam, felt or a sponge that light gets through, taken as an even cloud: inside, light
    /// goes `1 / scattering_per_m` on average before it turns and fades by `absorption_per_m`.
    Foam {
        scattering_per_m: f64,
        absorption_per_m: f64,
        /// The mean cosine of a turn (0: any way alike; towards 1: mostly onward).
        #[serde(default, skip_serializing_if = "is_zero")]
        anisotropy: f64,
    },
    /// Fine grooves that send each colour its own way: a DVD, a CD, a ruled grating.
    Grating {
        /// From one groove to the next: DVD 740 nm, CD 1600 nm, Blu-ray 320 nm.
        period_nm: f64,
        grooves: Grooves,
        /// The part of the light that leaves again, 0 to 1.
        reflectance: f64,
        /// The grooves' depth times the index of what fills them (a DVD: 190 nm). It shares the
        /// light over the orders; their directions do not depend on it.
        depth_nm: f64,
        /// The groove's width over the period.
        #[serde(default = "groove_half")]
        groove_part: f64,
        /// Light passes it instead of being reflected (a grating film); `depth_nm` is then the
        /// depth times (index - 1).
        #[serde(default, skip_serializing_if = "is_false")]
        transmits: bool,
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
            Self::Refract { abbe_number: Some(v), .. } if !(v.is_finite() && (5.0..=200.0).contains(v)) => {
                Err(bad(format!("{body}: the Abbe number is 5 to 200")))
            }
            Self::Foam { scattering_per_m, absorption_per_m, .. }
                if ![scattering_per_m, absorption_per_m].iter().all(|v| v.is_finite() && (0.0..=1e6).contains(*v)) =>
            {
                Err(bad(format!("{body}: a foam's scattering and absorption are 0 to 1e6 per metre")))
            }
            Self::Foam { anisotropy, .. } if !(anisotropy.is_finite() && anisotropy.abs() <= 0.99) => {
                Err(bad(format!("{body}: the mean cosine of a foam's scattering is -0.99 to 0.99")))
            }
            Self::Grating { period_nm, grooves, reflectance, depth_nm, groove_part, .. } => {
                if !(period_nm.is_finite() && (50.0..=1e6).contains(period_nm)) {
                    return Err(bad(format!("{body}: the grooves are 50 nm to 1 mm apart")));
                }
                if !fraction(*reflectance) || !(depth_nm.is_finite() && (0.0..=1e6).contains(depth_nm)) {
                    return Err(bad(format!("{body}: reflectance is 0 to 1 and the grooves are 0 to 1e6 nm deep")));
                }
                if !(groove_part.is_finite() && *groove_part > 0.0 && *groove_part < 1.0) {
                    return Err(bad(format!("{body}: a groove's width over the period is between 0 and 1")));
                }
                let placed = match grooves {
                    Grooves::Straight { along } => direction_ok(along),
                    Grooves::Circular { center_mm, axis } => point_ok(center_mm) && direction_ok(axis),
                };
                if placed { Ok(()) } else { Err(bad(format!("{body}: the grooves need a direction, or a centre and an axis"))) }
            }
            _ => Ok(()),
        }
    }

    /// As the companion takes it, in metres.
    fn case(&self) -> Value {
        let mut v = json!(self);
        if let Self::Grating { grooves: Grooves::Circular { center_mm, axis }, .. } = self
            && let Some(object) = v.as_object_mut()
        {
            object.insert("grooves".into(), json!({"shape": "circular", "center_m": m(center_mm), "axis": axis}));
        }
        v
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
    /// Infrared curtains: 850 or 940 nm. It sets how clear bodies with an Abbe number bend it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wavelength_nm: Option<f64>,
    /// Light of several colours, instead of `wavelength_nm`: `[nm, relative power]` pairs.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub spectrum: Vec<[f64; 2]>,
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

/// Where room light can get in: a rectangle over an air intake, a gap or a fan. Rays are aimed at
/// it and the light through it is told apart; it blocks nothing.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelOpening {
    pub name: String,
    pub center_mm: [f64; 3],
    pub normal: [f64; 3],
    /// The rectangle's height direction; its width runs along `up × normal`.
    pub up: [f64; 3],
    pub width_mm: f64,
    pub height_mm: f64,
}

/// A body that turns fast, such as a fan's rotor: light meets it at every angle in turn.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelSpinning {
    pub body: String,
    /// A point on its axis, mm.
    pub center_mm: [f64; 3],
    pub axis: [f64; 3],
}

/// A spectrum meter: which wavelengths arrive at a point or over an area, and the colour they
/// make. It blocks nothing.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelSpectrometer {
    pub name: String,
    pub center_mm: [f64; 3],
    /// The way it faces (light arrives against it).
    pub normal: [f64; 3],
    /// A point's small round opening. Not with `size_mm`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radius_mm: Option<f64>,
    /// An area's width and height.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub size_mm: Option<[f64; 2]>,
    /// An area's height direction; its width runs along `up × normal`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub up: Option<[f64; 3]>,
    /// It counts light within this angle of its normal, degrees.
    #[serde(default = "ninety")]
    pub half_fov_deg: f64,
    #[serde(default = "visible")]
    pub range_nm: [f64; 2],
    /// Steps of the range.
    #[serde(default = "spectrum_bins")]
    pub bins: usize,
}

impl ModelSpectrometer {
    /// A point meter 2 mm wide over the visible light.
    pub fn new(name: String, center_mm: [f64; 3], normal: [f64; 3]) -> Self {
        Self {
            name,
            center_mm,
            normal,
            radius_mm: Some(1.0),
            size_mm: None,
            up: None,
            half_fov_deg: ninety(),
            range_nm: visible(),
            bins: spectrum_bins(),
        }
    }

    /// An area's height direction.
    pub fn upward(&self) -> [f64; 3] {
        self.up.unwrap_or_else(|| default_up(self.normal))
    }

    fn validate(&self) -> Result<()> {
        let n = &self.name;
        match (self.radius_mm, self.size_mm) {
            (Some(r), None) if point_ok(&self.center_mm) && direction_ok(&self.normal) && positive(r, 1e6) => {}
            (None, Some([w, h])) => plane_ok(n, &self.center_mm, &self.normal, &self.upward(), w.min(1e7), h.min(1e7))?,
            (Some(_), None) => return Err(bad(format!("{n}: a finite point, a facing direction and a radius above 0 mm"))),
            _ => return Err(bad(format!("{n}: a point's radius or an area's size, one of them"))),
        }
        if !positive(self.half_fov_deg, 90.0) {
            return Err(bad(format!("{n}: the field of view is 0 to 90 degrees")));
        }
        let [low, high] = self.range_nm;
        let within = |v: f64| v.is_finite() && (200.0..=20_000.0).contains(&v);
        if !(within(low) && within(high) && low < high) || !(1..=MAX_SPECTRUM_BINS).contains(&self.bins) {
            return Err(bad(format!("{n}: a range within 200 to 20000 nm in 1 to {MAX_SPECTRUM_BINS} steps")));
        }
        Ok(())
    }

    fn case(&self) -> Value {
        let mut v = json!({
            "name": self.name, "center_m": m(&self.center_mm), "normal": self.normal, "up": self.upward(),
            "half_fov_deg": self.half_fov_deg, "range_nm": self.range_nm, "bins": self.bins,
        });
        if let Some(object) = v.as_object_mut() {
            if let Some(r) = self.radius_mm {
                object.insert("radius_m".into(), json!(r / 1000.0));
            }
            if let Some(size) = self.size_mm {
                object.insert("area_m".into(), json!(size.map(|s| s / 1000.0)));
            }
        }
        v
    }
}

/// A camera: a picture of the lit design, with the light that lenses, prisms and gratings send.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelCamera {
    pub name: String,
    pub eye_mm: [f64; 3],
    /// What it looks at.
    pub target_mm: [f64; 3],
    #[serde(default = "upright")]
    pub up: [f64; 3],
    /// The picture's full angle from bottom to top, degrees.
    #[serde(default = "view_angle")]
    pub angle_deg: f64,
    /// Width and height.
    #[serde(default = "picture")]
    pub pixels: [usize; 2],
    /// Rays for each pixel: more is less grainy and slower.
    #[serde(default = "pixel_samples")]
    pub samples: usize,
    /// Rays sent from the light sources to light the scene.
    #[serde(default = "light_rays")]
    pub light_rays: usize,
    /// How far around a place its light is gathered: larger is smoother and blurs shadows.
    /// Absent: a hundredth of the design.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gather_mm: Option<f64>,
    /// The luminance shown white, cd/m². Absent: the picture's own bright parts.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub white_level: Option<f64>,
    /// Light added to show the shapes of dark bodies, over white (0: none).
    #[serde(default = "fill_light")]
    pub fill_light: f64,
}

impl ModelCamera {
    pub fn new(name: String, eye_mm: [f64; 3], target_mm: [f64; 3]) -> Self {
        Self {
            name,
            eye_mm,
            target_mm,
            up: upright(),
            angle_deg: view_angle(),
            pixels: picture(),
            samples: pixel_samples(),
            light_rays: light_rays(),
            gather_mm: None,
            white_level: None,
            fill_light: fill_light(),
        }
    }

    fn validate(&self) -> Result<()> {
        let n = &self.name;
        let look = [0, 1, 2].map(|k| self.target_mm[k] - self.eye_mm[k]);
        if !point_ok(&self.eye_mm) || !point_ok(&self.target_mm) || !direction_ok(&look) {
            return Err(bad(format!("{n}: a camera needs its place and a point to look at")));
        }
        plane_ok(n, &self.eye_mm, &look, &self.up, 1.0, 1.0).map_err(|_| bad(format!("{n}: up must not be along the view")))?;
        if !(self.angle_deg.is_finite() && (0.1..=170.0).contains(&self.angle_deg)) {
            return Err(bad(format!("{n}: the picture's angle is 0.1 to 170 degrees")));
        }
        if self.pixels.contains(&0) || !(1..=MAX_CAMERA_SAMPLES).contains(&self.samples) || !(1..=MAX_LIGHT_RAYS).contains(&self.light_rays) {
            return Err(bad(format!("{n}: at least one pixel, 1 to {MAX_CAMERA_SAMPLES} rays for each and 1 to {MAX_LIGHT_RAYS} light rays")));
        }
        if self.gather_mm.is_some_and(|v| !positive(v, 1e9)) || self.white_level.is_some_and(|v| !positive(v, 1e30)) {
            return Err(bad(format!("{n}: the gathering distance and the white level are above 0")));
        }
        if !(self.fill_light.is_finite() && (0.0..=1.0).contains(&self.fill_light)) {
            return Err(bad(format!("{n}: the fill light is 0 to 1")));
        }
        Ok(())
    }

    fn case(&self) -> Value {
        let mut v = json!({
            "name": self.name, "eye_m": m(&self.eye_mm), "target_m": m(&self.target_mm), "up": self.up, "angle_deg": self.angle_deg,
            "pixels": self.pixels, "samples": self.samples, "light_rays": self.light_rays, "fill_light": self.fill_light,
        });
        if let Some(object) = v.as_object_mut() {
            if let Some(g) = self.gather_mm {
                object.insert("gather_m".into(), json!(g / 1000.0));
            }
            if let Some(w) = self.white_level {
                object.insert("white_level".into(), json!(w));
            }
        }
        v
    }
}

fn room_rays() -> usize {
    1_000_000
}

/// The light that fills the room around the design, evenly bright from every side, and how much
/// of it leaks to the detector planes.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelRoomLight {
    /// On any surface in the open, lux (an office 500, a brightly lit room 1000).
    pub illuminance_lux: f64,
    /// lm per W of its light (about 300 for white light).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub luminous_efficacy_lm_per_w: Option<f64>,
    /// Its mean wavelength, for counting photons (550 nm).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wavelength_nm: Option<f64>,
    /// Rays sent back from each detector plane.
    #[serde(default = "room_rays")]
    pub rays: usize,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub openings: Vec<ModelOpening>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub spinning: Vec<ModelSpinning>,
}

impl ModelRoomLight {
    pub fn new(illuminance_lux: f64) -> Self {
        Self { illuminance_lux, luminous_efficacy_lm_per_w: None, wavelength_nm: None, rays: room_rays(), openings: Vec::new(), spinning: Vec::new() }
    }

    fn validate(&self, detectors: usize) -> Result<()> {
        if !positive(self.illuminance_lux, 1e6) {
            return Err(bad("the room's illuminance is above 0 and at most 1e6 lux"));
        }
        if self.luminous_efficacy_lm_per_w.is_some_and(|e| !positive(e, 683.0)) {
            return Err(bad("the room light's luminous efficacy is above 0 and at most 683 lm/W"));
        }
        if self.wavelength_nm.is_some_and(|w| !(w.is_finite() && (200.0..=2000.0).contains(&w))) {
            return Err(bad("the room light's wavelength is 200 to 2000 nm"));
        }
        if self.rays == 0 || self.rays.saturating_mul(detectors.max(1)) > MAX_ROOM_RAYS {
            return Err(bad(format!("room light takes 1 to {MAX_ROOM_RAYS} rays over all detector planes")));
        }
        if self.openings.len() > MAX_OPENINGS || self.spinning.len() > MAX_SPINNING {
            return Err(bad(format!("at most {MAX_OPENINGS} openings and {MAX_SPINNING} spinning bodies")));
        }
        let mut names = BTreeSet::new();
        for o in &self.openings {
            if !name_ok(&o.name) || !names.insert(o.name.as_str()) {
                return Err(bad("openings need different names of 1 to 80 characters"));
            }
            plane_ok(&o.name, &o.center_mm, &o.normal, &o.up, o.width_mm, o.height_mm)?;
        }
        let mut names = BTreeSet::new();
        for s in &self.spinning {
            if !name_ok(&s.body) || !names.insert(s.body.as_str()) {
                return Err(bad("spinning bodies are named once each, with 1 to 80 characters"));
            }
            if !point_ok(&s.center_mm) || !direction_ok(&s.axis) {
                return Err(bad(format!("{}: a finite point on its axis and the axis's direction", s.body)));
            }
        }
        Ok(())
    }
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
    /// Points or areas that tell the arriving light's wavelengths.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub spectrometers: Vec<ModelSpectrometer>,
    /// Pictures of the lit design.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cameras: Vec<ModelCamera>,
    /// The room's light, followed to the detector planes.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub room_light: Option<ModelRoomLight>,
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
            spectrometers: Vec::new(),
            cameras: Vec::new(),
            room_light: None,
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

/// A rectangle's centre, the way it faces, its height direction and its size.
fn plane_ok(name: &str, center: &[f64; 3], n: &[f64; 3], u: &[f64; 3], width: f64, height: f64) -> Result<()> {
    if !point_ok(center) || !direction_ok(n) || !direction_ok(u) {
        return Err(bad(format!("{name}: a finite centre, a normal and an up direction")));
    }
    let cross = [n[1] * u[2] - n[2] * u[1], n[2] * u[0] - n[0] * u[2], n[0] * u[1] - n[1] * u[0]];
    let along = cross.iter().map(|v| v * v).sum::<f64>() / (n.iter().map(|v| v * v).sum::<f64>() * u.iter().map(|v| v * v).sum::<f64>());
    if along.is_nan() || along < 1e-6 {
        return Err(bad(format!("{name}: up must not be along the normal")));
    }
    if !positive(width, 1e9) || !positive(height, 1e9) {
        return Err(bad(format!("{name}: a size above 0 mm")));
    }
    Ok(())
}

/// The height direction of a plane facing `normal` when none is given: the design's z, or y for
/// a plane that faces along z.
pub fn default_up(normal: [f64; 3]) -> [f64; 3] {
    if normal[2].abs() > 0.9 * normal.iter().map(|v| v * v).sum::<f64>().sqrt() { [0.0, 1.0, 0.0] } else { [0.0, 0.0, 1.0] }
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
            if !s.wavelength_nm.iter().chain(s.spectrum.iter().map(|[w, _]| w)).all(|w| w.is_finite() && (200.0..=20_000.0).contains(w)) {
                return Err(bad(format!("{}: wavelengths are 200 to 20000 nm", s.name)));
            }
            if s.spectrum.len() > MAX_SPECTRUM || !s.spectrum.iter().all(|[_, p]| p.is_finite() && (0.0..=1e30).contains(p)) {
                return Err(bad(format!("{}: a spectrum has at most {MAX_SPECTRUM} wavelengths with powers of 0 or more", s.name)));
            }
            if !s.spectrum.is_empty() && (s.wavelength_nm.is_some() || s.spectrum.iter().all(|[_, p]| *p == 0.0)) {
                return Err(bad(format!("{}: give a wavelength or a spectrum with some power, not both", s.name)));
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
            plane_ok(&d.name, &d.center_mm, &d.normal, &d.up, d.width_mm, d.height_mm)?;
            if d.cells[0] == 0 || d.cells[1] == 0 {
                return Err(bad(format!("{}: at least one cell each way", d.name)));
            }
            cells = cells.saturating_add(d.cells[0].saturating_mul(d.cells[1]));
        }
        if cells > MAX_DETECTOR_CELLS {
            return Err(bad(format!("{cells} detector cells; at most {MAX_DETECTOR_CELLS}")));
        }
        if self.spectrometers.len() > MAX_SPECTROMETERS || self.cameras.len() > MAX_CAMERAS {
            return Err(bad(format!("at most {MAX_SPECTROMETERS} spectrum meters and {MAX_CAMERAS} cameras")));
        }
        let mut names = BTreeSet::new();
        for s in &self.spectrometers {
            if !name_ok(&s.name) || !names.insert(s.name.as_str()) {
                return Err(bad("spectrum meters need different names of 1 to 80 characters"));
            }
            s.validate()?;
        }
        let mut names = BTreeSet::new();
        let mut pixels = 0usize;
        for c in &self.cameras {
            if !name_ok(&c.name) || !names.insert(c.name.as_str()) {
                return Err(bad("cameras need different names of 1 to 80 characters"));
            }
            c.validate()?;
            pixels = pixels.saturating_add(c.pixels[0].saturating_mul(c.pixels[1]));
        }
        if pixels > MAX_PIXELS {
            return Err(bad(format!("{pixels} pixels in all pictures; at most {MAX_PIXELS}")));
        }
        if let Some(room) = &self.room_light {
            room.validate(self.detectors.len())?;
        }
        Ok(())
    }

    /// Rays all sources emit together.
    pub fn rays(&self) -> usize {
        self.sources.iter().map(|s| s.rays).fold(0, usize::saturating_add)
    }
}

/// Whether an optical case needs the companion's room light and foam (`optics_room_light_v1`).
pub fn needs_room_light(case: &Value) -> bool {
    let foam = |s: &Value| s.get("kind").and_then(Value::as_str) == Some("foam");
    case.get("room_light").is_some_and(|r| !r.is_null())
        || case.get("default_surface").is_some_and(foam)
        || case.get("surfaces").and_then(Value::as_object).is_some_and(|s| s.values().any(foam))
}

/// Whether an optical case needs the companion's dispersion (`optics_dispersion_v1`).
pub fn needs_dispersion(case: &Value) -> bool {
    let coloured = |s: &Value| s.get("abbe_number").is_some_and(|v| !v.is_null());
    let sources = case.get("sources").and_then(Value::as_array);
    sources.is_some_and(|s| s.iter().any(|s| s.get("spectrum").and_then(Value::as_array).is_some_and(|l| !l.is_empty())))
        || case.get("default_surface").is_some_and(coloured)
        || case.get("surfaces").and_then(Value::as_object).is_some_and(|s| s.values().any(coloured))
}

/// Whether an optical case needs the companion's gratings, spectrum meters or cameras
/// (`optics_colour_v1`).
pub fn needs_colour(case: &Value) -> bool {
    let grating = |s: &Value| s.get("kind").and_then(Value::as_str) == Some("grating");
    ["spectrometers", "cameras"].iter().any(|k| case.get(*k).and_then(Value::as_array).is_some_and(|l| !l.is_empty()))
        || case.get("default_surface").is_some_and(grating)
        || case.get("surfaces").and_then(Value::as_object).is_some_and(|s| s.values().any(grating))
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
        surfaces.insert(name, surface.case());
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
                if !s.spectrum.is_empty() {
                    object.insert("spectrum".into(), json!(s.spectrum));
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
    // The companion follows the room's light from detector planes; without one there is nothing
    // to send yet.
    let room_light = optics.room_light.as_ref().filter(|_| !optics.detectors.is_empty()).map(|room| {
        let mut spinning = Vec::new();
        for s in &room.spinning {
            let name = part_name(&s.body);
            if names.contains(&name) {
                spinning.push(json!({"body": name, "center_m": m(&s.center_mm), "axis": s.axis}));
            } else {
                issues.push(format!("the spinning body {} is not one of the study's bodies", s.body));
            }
        }
        let openings: Vec<Value> = room
            .openings
            .iter()
            .map(|o| {
                json!({"name": o.name, "center_m": m(&o.center_mm), "normal": o.normal, "up": o.up,
                       "width_m": o.width_mm / 1000.0, "height_m": o.height_mm / 1000.0})
            })
            .collect();
        let mut v = json!({"illuminance_lux": room.illuminance_lux, "rays": room.rays, "openings": openings, "spinning": spinning});
        if let Some(object) = v.as_object_mut() {
            if let Some(e) = room.luminous_efficacy_lm_per_w {
                object.insert("luminous_efficacy_lm_per_w".into(), json!(e));
            }
            if let Some(w) = room.wavelength_nm {
                object.insert("wavelength_nm".into(), json!(w));
            }
        }
        v
    });
    if optics.room_light.is_some() && optics.detectors.is_empty() {
        notes.push("add a detector plane: the surface the room's light must not reach".into());
    } else if optics.room_light.as_ref().is_some_and(|r| r.openings.is_empty()) {
        notes.push("name the openings light can get in by: rays are then aimed at them and a small leak is found sooner".into());
    }
    if optics.sources.is_empty() && optics.room_light.is_none() {
        notes.push("add a light source before running".into());
    }
    if !test_objects.is_empty() && optics.receivers.iter().all(|r| r.paired_source.is_none()) {
        notes.push("test objects only tell which beams they break when receivers are paired with sources".into());
    }
    let splits = optics.surfaces.values().chain([&optics.default_surface]).any(|s| matches!(s, OpticalSurface::Grating { .. }));
    if (splits || !optics.spectrometers.is_empty()) && optics.sources.iter().any(|s| s.wavelength_nm.is_none() && s.spectrum.is_empty()) {
        notes.push("give every light source a wavelength or a spectrum: gratings and spectrum meters go by colour".into());
    }
    let rays = optics.rays();
    if rays > 0 {
        notes.push(format!(
            "{rays} rays from {} sources{}; a count of N rays varies by about 1/√N",
            optics.sources.len(),
            if test_objects.is_empty() || optics.receivers.is_empty() { "" } else { ", traced with and without the test objects" }
        ));
    }
    let mut case = base.clone();
    if let Some(object) = case.as_object_mut() {
        object.retain(|k, _| k == "solver");
        object.insert("solver".into(), json!(SOLVER));
        object.insert("bodies".into(), Value::Array(bodies));
        object.insert("default_surface".into(), optics.default_surface.case());
        object.insert("surfaces".into(), Value::Object(surfaces));
        object.insert("test_objects".into(), json!(test_objects));
        object.insert("sources".into(), Value::Array(sources));
        object.insert("receivers".into(), Value::Array(receivers));
        object.insert("detectors".into(), Value::Array(detectors));
        if let Some(room) = room_light {
            object.insert("room_light".into(), room);
        }
        // Left out when empty: an older companion does not know them.
        if !optics.spectrometers.is_empty() {
            object.insert("spectrometers".into(), optics.spectrometers.iter().map(ModelSpectrometer::case).collect());
        }
        if !optics.cameras.is_empty() {
            object.insert("cameras".into(), optics.cameras.iter().map(ModelCamera::case).collect());
        }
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

/// What a spectrum meter counted: at each wavelength the light per mm of it, and its colour.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct SpectrumResult {
    pub name: String,
    pub area_m2: f64,
    /// The middle of each step.
    pub wavelength_nm: Vec<f64>,
    pub irradiance_w_per_m2_nm: Vec<f64>,
    /// One standard deviation of each value, from the number of rays.
    #[serde(default)]
    pub noise_w_per_m2_nm: Vec<f64>,
    /// All the light, also outside the range.
    pub irradiance_w_per_m2: f64,
    #[serde(default)]
    pub outside_range_w_per_m2: f64,
    /// From sources with no wavelength.
    #[serde(default)]
    pub without_wavelength_w_per_m2: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub peak_nm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mean_nm: Option<f64>,
    /// As the eye weighs the light in the range.
    pub eye_lux: f64,
    /// By the sources' own lm per W.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source_lux: Option<f64>,
    /// The CIE 1931 colour.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cie_xy: Option<[f64; 2]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub colour_temperature_k: Option<f64>,
    /// That colour on a screen, 0 to 255.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub srgb: Option<[u8; 3]>,
}

/// A picture a camera took.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct Picture {
    pub name: String,
    pub width: usize,
    pub height: usize,
    /// The luminance shown white, in `white_unit`.
    pub white_level: f64,
    pub white_unit: String,
    /// Rows from the top, 8-bit red, green and blue, as base64.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub rgb_base64: String,
}

impl Picture {
    /// Its pixels' red, green and blue from the top row on.
    pub fn rgb(&self) -> Option<Vec<u8>> {
        let digit = |c: u8| match c {
            b'A'..=b'Z' => Some(c - b'A'),
            b'a'..=b'z' => Some(c - b'a' + 26),
            b'0'..=b'9' => Some(c - b'0' + 52),
            b'+' => Some(62),
            b'/' => Some(63),
            _ => None,
        };
        let mut out = Vec::with_capacity(self.rgb_base64.len() / 4 * 3);
        for group in self.rgb_base64.trim_end_matches('=').as_bytes().chunks(4) {
            let bits = group.iter().try_fold(0u32, |n, c| Some(n << 6 | u32::from(digit(*c)?)))? << (6 * (4 - group.len()));
            let [_, bytes @ ..] = bits.to_be_bytes();
            out.extend(bytes.iter().take(group.len().saturating_sub(1)));
        }
        (Some(out.len()) == self.width.checked_mul(self.height).and_then(|n| n.checked_mul(3))).then_some(out)
    }
}

/// Read a run's `optics_render.json`.
pub fn read_pictures(text: &str) -> Result<Vec<Picture>> {
    let pictures: Vec<Picture> = serde_json::from_str(text).map_err(|e| bad(format!("the run's pictures: {e}")))?;
    if pictures.iter().any(|p| p.width.saturating_mul(p.height) > MAX_PIXELS || p.rgb().is_none()) {
        return Err(bad("a picture's pixels do not fill it"));
    }
    Ok(pictures)
}

/// The room's light at one detector plane.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct RoomLightDetector {
    pub name: String,
    pub mean_lux: f64,
    pub peak_lux: f64,
    pub mean_w_per_m2: f64,
    pub photons_per_mm2_s: f64,
    /// The plane's illuminance over that of a surface in the open room.
    pub fraction_of_room: f64,
    /// When no ray got out: the leak is below this fraction, with 95 % confidence.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fraction_below: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub relative_standard_error: Option<f64>,
    /// The share that came in by each opening, and `elsewhere`.
    pub by_opening: BTreeMap<String, f64>,
    /// The share that passed through each foam or clear body.
    pub through: BTreeMap<String, f64>,
    /// The share that meets nothing on its way: a clear view of the room.
    pub line_of_sight_share: f64,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct RoomLightResult {
    pub illuminance_lux: f64,
    pub wavelength_nm: f64,
    pub luminous_efficacy_lm_per_w: f64,
    pub detectors: Vec<RoomLightDetector>,
}

/// The name of a detector plane's grid of room light among a run's maps.
pub fn room_light_map(detector: &str) -> String {
    format!("{detector} (room light)")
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
    /// What each spectrum meter counted.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub spectrometers: Vec<SpectrumResult>,
    pub far_field: FarFieldResult,
    /// The room's light that leaked to the detector planes.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub room_light: Option<RoomLightResult>,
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
    /// The mean wavelength of each cell's light, where every source has one; none in a dark cell.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mean_wavelength_nm: Option<Vec<Option<f64>>>,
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
    let spectrometers: Vec<SpectrumResult> = rows(&report, "spectrometers")?;
    if spectrometers.iter().any(|s| s.wavelength_nm.len() != s.irradiance_w_per_m2_nm.len()) {
        return Err(bad("the optical report's spectra have wavelengths and values of different lengths"));
    }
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
        spectrometers,
        far_field,
        room_light: serde_json::from_value(report.get("room_light").cloned().unwrap_or(Value::Null))
            .map_err(|e| bad(format!("the optical report's room light: {e}")))?,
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
            mean_wavelength_nm: row
                .get("mean_wavelength_nm")
                .and_then(Value::as_array)
                .filter(|v| v.len() == count)
                .map(|v| v.iter().map(Value::as_f64).collect()),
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
            surfaces: BTreeMap::from([("Lens Body".into(), OpticalSurface::Refract { index: 1.49, absorption_per_m: 0.0, abbe_number: None })]),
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
                spectrum: Vec::new(),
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

    /// Room light with an intake and a fan's rotor, through foam: in metres, with its capability;
    /// held back until there is a detector plane; its settings checked.
    #[test]
    fn room_light_goes_into_the_case_with_its_openings_and_rotors() {
        let mut o = light();
        o.sources.clear();
        o.receivers.clear();
        o.surfaces.insert("Lens Body".into(), OpticalSurface::Foam { scattering_per_m: 800.0, absorption_per_m: 120.0, anisotropy: 0.0 });
        let intake = ModelOpening {
            name: "intake".into(),
            center_mm: [0.0, 50.0, 50.0],
            normal: [-1.0, 0.0, 0.0],
            up: [0.0, 0.0, 1.0],
            width_mm: 40.0,
            height_mm: 30.0,
        };
        let rotor = ModelSpinning { body: "Lens Body".into(), center_mm: [50.0; 3], axis: [1.0, 0.0, 0.0] };
        o.room_light = Some(ModelRoomLight { openings: vec![intake], spinning: vec![rotor], ..ModelRoomLight::new(500.0) });
        let built = build(&base(), &link(o.clone()), &cube()).unwrap();
        assert!(built.issues.is_empty(), "{:?}", built.issues);
        let room = &built.case["room_light"];
        assert_eq!(room["openings"][0]["center_m"], json!([0.0, 0.05, 0.05]));
        assert_eq!(room["openings"][0]["width_m"], json!(0.04));
        assert_eq!(room["spinning"][0]["body"], "Lens_Body");
        assert_eq!(built.case["surfaces"]["Lens_Body"]["kind"], "foam");
        assert_eq!(crate::airflow::requirements(&built.case), vec![crate::airflow::OPTICS_RAYTRACE3D, crate::airflow::OPTICS_ROOM_LIGHT]);
        let saved = serde_json::to_string(&o).unwrap();
        assert_eq!(serde_json::from_str::<ModelOptics>(&saved).unwrap(), o);
        let mut bare = o.clone();
        bare.detectors.clear();
        let built = build(&base(), &link(bare), &cube()).unwrap();
        assert!(built.case.get("room_light").is_none() && built.notes.iter().any(|n| n.contains("detector plane")), "{:?}", built.notes);
        for edit in [
            (|r: &mut ModelRoomLight| r.illuminance_lux = 0.0) as fn(&mut ModelRoomLight),
            |r| r.rays = MAX_ROOM_RAYS + 1,
            |r| r.wavelength_nm = Some(f64::NAN),
            |r| r.openings[0].up = [2.0, 0.0, 0.0],
            |r| r.openings.push(r.openings[0].clone()),
            |r| r.spinning[0].axis = [0.0; 3],
        ] {
            let mut bad = o.clone();
            bad.room_light.iter_mut().for_each(edit);
            assert!(bad.validate().is_err());
        }
        o.surfaces.insert("Lens Body".into(), OpticalSurface::Foam { scattering_per_m: -1.0, absorption_per_m: 0.0, anisotropy: 0.0 });
        assert!(o.validate().is_err());
    }

    #[test]
    fn a_lens_with_an_abbe_number_and_a_spectrum_need_dispersion() {
        let mut o = light();
        assert!(!needs_dispersion(&build(&base(), &link(o.clone()), &cube()).unwrap().case));
        o.sources[0].spectrum = vec![[450.0, 1.0], [600.0, 2.0]];
        let built = build(&base(), &link(o.clone()), &cube()).unwrap();
        assert_eq!(built.case["sources"][0]["spectrum"], json!([[450.0, 1.0], [600.0, 2.0]]));
        assert!(crate::airflow::requirements(&built.case).contains(&crate::airflow::OPTICS_DISPERSION));
        o.sources[0].spectrum.clear();
        o.surfaces.insert("Lens Body".into(), OpticalSurface::Refract { index: 1.49, absorption_per_m: 0.0, abbe_number: Some(57.0) });
        assert!(needs_dispersion(&build(&base(), &link(o.clone()), &cube()).unwrap().case));
        o.sources[0].spectrum = vec![[450.0, 0.0]];
        assert!(o.validate().is_err());
        o.sources[0].spectrum = vec![[450.0, 1.0]];
        o.sources[0].wavelength_nm = Some(450.0);
        assert!(o.validate().is_err());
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
            "room_light": {"illuminance_lux": 500.0, "wavelength_nm": 550.0, "luminous_efficacy_lm_per_w": 300.0, "rays_per_detector": 1000,
                           "detectors": [{"name": "d", "mean_lux": 0.002, "peak_lux": 0.01, "mean_w_per_m2": 7e-6, "photons_per_mm2_s": 2e7,
                                          "fraction_of_room": 4e-6, "fraction_below": null, "relative_standard_error": 0.03,
                                          "by_opening": {"intake": 0.9, "elsewhere": 0.1}, "through": {"sponge": 0.9},
                                          "line_of_sight_share": 0.0, "unfinished_fraction": 0.0}]},
            "notes": ["a note"],
        })
        .to_string();
        let r = read_report(&text).unwrap();
        assert_eq!(r.receivers[0].fraction_of_clear, Some(0.5));
        assert_eq!(r.detectors[0].centroid_mm, Some([100.0, 200.0, 300.0]));
        assert_eq!(r.far_field.beam_angle_deg, Some(120.0));
        assert_eq!(r.absorbed_w["rod"], 0.4);
        let room = r.room_light.unwrap();
        assert_eq!((room.detectors[0].by_opening["intake"], room.detectors[0].fraction_below), (0.9, None));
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

    #[test]
    fn a_disc_its_meters_and_a_camera_reach_the_companion_in_metres() {
        let mut o = light();
        assert!(!needs_colour(&build(&base(), &link(o.clone()), &cube()).unwrap().case));
        o.default_surface = OpticalSurface::Grating {
            period_nm: 740.0,
            grooves: Grooves::Circular { center_mm: [50.0, 50.0, 100.0], axis: [0.0, 0.0, 1.0] },
            reflectance: 0.8,
            depth_nm: 190.0,
            groove_part: 0.4,
            transmits: false,
        };
        o.spectrometers.push(ModelSpectrometer::new("point".into(), [0.0, 0.0, 300.0], [0.0, 0.0, -1.0]));
        let area =
            ModelSpectrometer { radius_mm: None, size_mm: Some([20.0, 10.0]), ..ModelSpectrometer::new("area".into(), [0.0; 3], [1.0, 0.0, 0.0]) };
        o.spectrometers.push(area);
        o.cameras.push(ModelCamera::new("eye".into(), [300.0, 0.0, 200.0], [50.0, 50.0, 50.0]));
        let case = build(&base(), &link(o.clone()), &cube()).unwrap().case;
        assert_eq!(case["default_surface"]["grooves"], json!({"shape": "circular", "center_m": [0.05, 0.05, 0.1], "axis": [0.0, 0.0, 1.0]}));
        assert_eq!((&case["spectrometers"][0]["radius_m"], &case["spectrometers"][1]["area_m"]), (&json!(0.001), &json!([0.02, 0.01])));
        assert_eq!(case["cameras"][0]["eye_m"], json!([0.3, 0.0, 0.2]));
        assert!(needs_colour(&case) && crate::airflow::requirements(&case).contains(&crate::airflow::OPTICS_COLOUR));
        for edit in [
            (|o: &mut ModelOptics| o.spectrometers[0].size_mm = Some([1.0, 1.0])) as fn(&mut ModelOptics),
            |o| o.spectrometers[0].radius_mm = None,
            |o| o.spectrometers[1].name = "point".into(),
            |o| o.spectrometers[0].range_nm = [700.0, 400.0],
            |o| o.cameras[0].target_mm = o.cameras[0].eye_mm,
            |o| o.cameras[0].up = [-250.0, 50.0, -150.0],
            |o| o.cameras[0].pixels = [usize::MAX, 2],
            |o| {
                o.default_surface = OpticalSurface::Grating {
                    period_nm: 1.0,
                    grooves: Grooves::Straight { along: [1.0, 0.0, 0.0] },
                    reflectance: 1.0,
                    depth_nm: 0.0,
                    groove_part: 0.5,
                    transmits: false,
                }
            },
        ] {
            let mut o = o.clone();
            edit(&mut o);
            assert!(o.validate().is_err());
        }
    }

    #[test]
    fn a_picture_reads_back_as_its_pixels() {
        let picture = |rgb: &str| {
            json!([{"name": "eye", "file": "render_1.png", "width": 2, "height": 1, "white_level": 5.0, "white_unit": "cd/m2", "photons": 9, "rgb_base64": rgb}]).to_string()
        };
        // 1, 2, 3, 253, 254, 255.
        assert_eq!(read_pictures(&picture("AQID/f7/")).unwrap()[0].rgb().unwrap(), [1, 2, 3, 253, 254, 255]);
        for wrong in ["AQID", "AQID/f7/AQ==", "AQID/f7!", ""] {
            assert!(read_pictures(&picture(wrong)).is_err(), "{wrong}");
        }
        assert_eq!(Picture { width: 1, height: 1, rgb_base64: "AQID".into(), ..Default::default() }.rgb().unwrap(), [1, 2, 3]);
    }
}
