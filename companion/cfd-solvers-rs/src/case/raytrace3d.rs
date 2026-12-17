//! Light among solid bodies in three dimensions, by Monte Carlo ray tracing
//! (`optics_raytrace3d_v1`): LED lighting, reflectors and lenses, and infrared light curtains.
//!
//! Bodies are closed triangle surfaces (see `bodies`), each with a surface: a black absorber, a
//! specular mirror, a diffuse (Lambertian) reflector, or a clear refracting material whose
//! surfaces reflect and transmit by Fresnel's equations for unpolarised light and whose bulk may
//! absorb. Sources emit a `cos^m` pattern about their axis, chosen by the half-intensity angle
//! (60 degrees is Lambertian), from a point or a disc. Rays are traced until they leave the scene,
//! are absorbed, fall below a millionth of their power or reach the bounce limit.
//!
//! Receivers (such as a light curtain's photodiodes) are discs that count the power reaching
//! them from in front, within their field of view, from each source; detector planes count the
//! irradiance (and illuminance, for sources with a luminous efficacy) on a grid. Neither blocks
//! light. Light leaving the scene is binned by direction about an axis, giving the far-field
//! intensity, the beam angle and the field angle.
//!
//! With test objects (bodies standing for what the curtain must detect), a second trace without
//! them gives each receiver's clear-path power; a receiver whose paired source delivers less than
//! `switch_fraction` of its clear power is blocked.
//!
//! Foam (a sponge over an air intake) scatters and absorbs light in its volume. Light that fills
//! the room and leaks through openings to a detector is followed backward: see `room_light`.
//!
//! Random numbers come from a fixed seed in fixed chunks of rays, so a case gives the same
//! numbers every time and on any number of threads.
use super::{bodies::SurfaceBody, RunManifest};
use crate::{require, Result};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::{collections::BTreeMap, f64::consts::PI, path::Path};

mod grating;
mod render;
mod room_light;
mod spectrum;
pub use grating::{Grating, Grooves};
pub use render::{Camera, MAX_CAMERAS};
pub use spectrum::{Spectrometer, MAX_SPECTROMETERS};
pub use room_light::{Opening, RoomLight, Spinning, MAX_OPENINGS, MAX_ROOM_RAYS, MAX_SPINNING};

/// The most rays all sources emit together, per trace.
pub const MAX_RAYS: usize = 4_000_000;
pub const MAX_SOURCES: usize = 64;
pub const MAX_RECEIVERS: usize = 256;
pub const MAX_DETECTORS: usize = 8;
/// The most cells over all detector planes.
pub const MAX_DETECTOR_CELLS: usize = 65_536;
pub const MAX_BOUNCES: usize = 200;
/// Wavelengths of a source's spectrum.
pub const MAX_SPECTRUM: usize = 1_000;
/// Fraunhofer's F, d and C lines, nm: an Abbe number is defined by the indices at them.
const BLUE_NM: f64 = 486.1327;
const YELLOW_NM: f64 = 587.5618;
const RED_NM: f64 = 656.2725;
/// The most ray paths recorded for display.
pub const MAX_PATHS: usize = 2_000;
/// Far-field bins: polar angle from the axis in 2-degree steps, azimuth in 15-degree steps.
pub const POLAR_BINS: usize = 90;
pub const AZIMUTH_BINS: usize = 24;
const CHUNK: usize = 4096;
/// A ray below this fraction of its starting power is dropped (counted as lost).
const CUTOFF: f64 = 1e-6;
/// A ray scattered this often in foam is dropped (counted as lost).
const MAX_SCATTERINGS: usize = 100_000;

type V = [f64; 3];
fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn mul(a: V, s: f64) -> V {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn length(a: V) -> f64 {
    dot(a, a).sqrt()
}
fn unit(a: V) -> Option<V> {
    let l = length(a);
    (l.is_finite() && l > 1e-300).then(|| mul(a, 1.0 / l))
}
fn finite(a: &V) -> bool {
    a.iter().all(|v| v.is_finite())
}
/// Two unit vectors perpendicular to unit `n` and to each other, right-handed with it.
fn basis(n: V) -> (V, V) {
    let helper = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let a = unit(cross(helper, n)).unwrap_or([0.0, 0.0, 1.0]);
    (a, cross(n, a))
}

/// What a body's surface does with light.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, Default)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum OpticalSurface {
    /// Absorbs all light (a black or unknown surface).
    #[default]
    Absorb,
    /// Reflects `reflectance` of the light like a mirror and absorbs the rest.
    Mirror { reflectance: f64 },
    /// Reflects `reflectance` of the light evenly in all directions (Lambertian), absorbs the
    /// rest: white plastic, paint, paper.
    Diffuse { reflectance: f64 },
    /// A clear material of refractive index `index` (PMMA 1.49, polycarbonate 1.585, glass
    /// 1.52); its bulk absorbs `absorption_per_m` (the light left after a path L is
    /// `exp(-absorption_per_m L)`).
    Refract {
        index: f64,
        #[serde(default)]
        absorption_per_m: f64,
        /// How little its index changes with colour (glass 25 to 85, PMMA 57, polycarbonate 30):
        /// `index` is then that at 587.6 nm and light of another wavelength bends by Cauchy's
        /// two-term formula through it. Absent: one index for all light.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        abbe_number: Option<f64>,
    },
    /// Foam, felt or another porous medium light gets through, taken as an even cloud: light
    /// passes its boundary freely, and inside travels `1 / scattering_per_m` on average before it
    /// turns, and fades by `absorption_per_m`. `anisotropy` is the mean cosine of the turn (0:
    /// any way alike; towards 1: mostly onward).
    Foam {
        scattering_per_m: f64,
        absorption_per_m: f64,
        #[serde(default)]
        anisotropy: f64,
    },
    /// Fine grooves that send each colour its own way: a DVD, a CD, a ruled grating.
    Grating(Grating),
}

impl OpticalSurface {
    fn check(&self, body: &str) -> Result<()> {
        let fraction = |r: f64| r.is_finite() && (0.0..=1.0).contains(&r);
        match self {
            Self::Absorb => Ok(()),
            Self::Grating(g) => g.check(body),
            Self::Mirror { reflectance } | Self::Diffuse { reflectance } => {
                require(fraction(*reflectance), format!("{body}: reflectance is from 0 to 1"))
            }
            Self::Refract { index, absorption_per_m, abbe_number } => {
                if let Some(v) = abbe_number {
                    require(v.is_finite() && (5.0..=200.0).contains(v), format!("{body}: the Abbe number is from 5 to 200"))?;
                }
                require(index.is_finite() && (1.0..=4.0).contains(index), format!("{body}: the refractive index is from 1 to 4"))?;
                require(
                    absorption_per_m.is_finite() && (0.0..=1e6).contains(absorption_per_m),
                    format!("{body}: bulk absorption is from 0 to 1e6 per metre"),
                )
            }
            Self::Foam { scattering_per_m, absorption_per_m, anisotropy } => {
                for (value, what) in [(scattering_per_m, "scattering"), (absorption_per_m, "absorption")] {
                    require(value.is_finite() && (0.0..=1e6).contains(value), format!("{body}: foam {what} is from 0 to 1e6 per metre"))?;
                }
                require(anisotropy.is_finite() && anisotropy.abs() <= 0.99, format!("{body}: the mean cosine of scattering is from -0.99 to 0.99"))
            }
        }
    }

    /// What the bulk absorbs, per metre of path.
    fn absorption(&self) -> f64 {
        match self {
            Self::Refract { absorption_per_m, .. } | Self::Foam { absorption_per_m, .. } => *absorption_per_m,
            _ => 0.0,
        }
    }
}

fn lambertian() -> f64 {
    60.0
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LightSource {
    pub name: String,
    pub position_m: V,
    /// The direction of the beam's axis (need not be a unit vector).
    pub direction: V,
    /// The angle from the axis at which the intensity is half the axis's, degrees; 60 is a
    /// Lambertian emitter (a flat LED die), smaller is a narrower beam.
    #[serde(default = "lambertian")]
    pub half_angle_deg: f64,
    /// Radiant power, W.
    pub power_w: f64,
    /// How many rays it emits.
    pub rays: usize,
    /// The radius of the emitting disc, m (0: a point).
    #[serde(default)]
    pub radius_m: f64,
    /// lm per W of this source's light, for illuminance and luminous intensity (683 at 555 nm;
    /// a white LED's spectrum gives about 300). Absent: radiometric results only.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub luminous_efficacy_lm_per_w: Option<f64>,
    /// Infrared curtains use 850 or 940 nm. It sets how clear bodies with an Abbe number and
    /// gratings bend the light, what a spectrum meter counts and the colour in a picture.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wavelength_nm: Option<f64>,
    /// Light of several colours: `[nm, power]` pairs, each ray one of them drawn by its power
    /// (the powers count relative to each other). Instead of `wavelength_nm`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub spectrum: Vec<[f64; 2]>,
}

impl LightSource {
    fn has_colour(&self) -> bool {
        self.wavelength_nm.is_some() || !self.spectrum.is_empty()
    }

    /// One ray's wavelength, nm.
    fn wavelength(&self, random: &mut Random) -> f64 {
        let total: f64 = self.spectrum.iter().map(|p| p[1]).sum();
        let Some(last) = self.spectrum.last() else { return self.wavelength_nm.unwrap_or(YELLOW_NM) };
        let mut left = total * random.next();
        for [nm, power] in &self.spectrum {
            left -= power;
            if left < 0.0 {
                return *nm;
            }
        }
        last[0]
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Receiver {
    pub name: String,
    pub position_m: V,
    /// The way the receiver faces (light arrives against it).
    pub normal: V,
    /// The radius of its sensitive area, m.
    pub radius_m: f64,
    /// It counts light arriving within this angle of its normal, degrees.
    #[serde(default = "ninety")]
    pub half_fov_deg: f64,
    /// The source whose beam it watches, for a light curtain.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub paired_source: Option<String>,
}
fn ninety() -> f64 {
    90.0
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Detector {
    pub name: String,
    pub center_m: V,
    /// The side light is counted on faces this way.
    pub normal: V,
    /// The plane's height direction (made perpendicular to the normal); its width runs along
    /// `up × normal`.
    pub up: V,
    pub width_m: f64,
    pub height_m: f64,
    /// Cells across the width and the height.
    pub cells: [usize; 2],
    /// Count light arriving from behind as well.
    #[serde(default)]
    pub two_sided: bool,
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

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OpticsRaytrace3dCase {
    #[serde(default)]
    pub bodies: Vec<SurfaceBody>,
    /// The surface of bodies not in `surfaces`.
    #[serde(default)]
    pub default_surface: OpticalSurface,
    #[serde(default)]
    pub surfaces: BTreeMap<String, OpticalSurface>,
    /// Bodies standing for objects the light curtain should detect: a second trace without them
    /// gives the clear-path power.
    #[serde(default)]
    pub test_objects: Vec<String>,
    #[serde(default)]
    pub sources: Vec<LightSource>,
    /// Even light filling the room around the bodies, followed to the detector planes.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub room_light: Option<RoomLight>,
    #[serde(default)]
    pub receivers: Vec<Receiver>,
    #[serde(default)]
    pub detectors: Vec<Detector>,
    /// Points or areas that tell the arriving light's wavelengths.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub spectrometers: Vec<Spectrometer>,
    /// Pictures of the scene.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cameras: Vec<Camera>,
    /// The far field is binned about this direction (default: the first source's).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub far_field_axis: Option<V>,
    #[serde(default = "bounces")]
    pub max_bounces: usize,
    #[serde(default)]
    pub seed: u64,
    /// Ray paths recorded for display.
    #[serde(default = "paths")]
    pub path_rays: usize,
    /// A receiver is blocked below this fraction of its clear-path power from its paired source.
    #[serde(default = "half")]
    pub switch_fraction: f64,
}

// ---------------------------------------------------------------- scene

struct Triangle {
    v0: V,
    e1: V,
    e2: V,
    normal: V,
    body: usize,
}

struct Node {
    low: V,
    high: V,
    /// A leaf's triangles (`count` > 0); an inner node has `count` 0 and two children.
    start: usize,
    count: usize,
    left: usize,
    right: usize,
}

struct Scene {
    triangles: Vec<Triangle>,
    nodes: Vec<Node>,
    /// The scene's size, m, for offsets.
    scale: f64,
}

struct Hit {
    t: f64,
    triangle: usize,
}

impl Scene {
    fn new(bodies: &[(usize, &SurfaceBody)]) -> Result<Self> {
        let mut triangles = Vec::new();
        let (mut low, mut high) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for (index, body) in bodies {
            for t in &body.triangles {
                let [a, b, c] = t.map(|i| body.vertices.get(i).copied());
                let (Some(a), Some(b), Some(c)) = (a, b, c) else {
                    return Err(crate::SolverError::InvalidInput(format!("{}: a triangle names a missing vertex", body.name)));
                };
                let (e1, e2) = (sub(b, a), sub(c, a));
                let Some(normal) = unit(cross(e1, e2)) else { continue };
                for p in [a, b, c] {
                    for k in 0..3 {
                        low[k] = low[k].min(p[k]);
                        high[k] = high[k].max(p[k]);
                    }
                }
                triangles.push(Triangle { v0: a, e1, e2, normal, body: *index });
            }
        }
        let scale = if triangles.is_empty() { 1.0 } else { (0..3).map(|k| high[k] - low[k]).fold(0.0, f64::max).max(1e-6) };
        let mut scene = Scene { triangles, nodes: Vec::new(), scale };
        if !scene.triangles.is_empty() {
            let count = scene.triangles.len();
            scene.build(0, count);
        }
        Ok(scene)
    }

    fn bounds(&self, start: usize, count: usize) -> (V, V) {
        let (mut low, mut high) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for t in &self.triangles[start..start + count] {
            for p in [t.v0, add(t.v0, t.e1), add(t.v0, t.e2)] {
                for k in 0..3 {
                    low[k] = low[k].min(p[k]);
                    high[k] = high[k].max(p[k]);
                }
            }
        }
        (low, high)
    }

    /// A median-split hierarchy of boxes, built without recursion; returns the root's index.
    fn build(&mut self, start: usize, count: usize) -> usize {
        let root = self.nodes.len();
        let (low, high) = self.bounds(start, count);
        self.nodes.push(Node { low, high, start, count, left: 0, right: 0 });
        let mut todo = vec![root];
        while let Some(node) = todo.pop() {
            let (start, count, low, high) = {
                let n = &self.nodes[node];
                (n.start, n.count, n.low, n.high)
            };
            if count <= 4 {
                continue;
            }
            let axis = (0..3).fold(0, |best, k| if high[k] - low[k] > high[best] - low[best] { k } else { best });
            let mid = count / 2;
            let centre = |t: &Triangle| t.v0[axis] + (t.e1[axis] + t.e2[axis]) / 3.0;
            self.triangles[start..start + count].select_nth_unstable_by(mid, |a, b| centre(a).total_cmp(&centre(b)));
            let mut children = [0; 2];
            for (slot, (s, c)) in [(start, mid), (start + mid, count - mid)].into_iter().enumerate() {
                let (l, h) = self.bounds(s, c);
                children[slot] = self.nodes.len();
                self.nodes.push(Node { low: l, high: h, start: s, count: c, left: 0, right: 0 });
                todo.push(children[slot]);
            }
            let n = &mut self.nodes[node];
            n.left = children[0];
            n.right = children[1];
            n.count = 0;
        }
        root
    }

    /// The nearest triangle the ray meets beyond `t_min`.
    fn hit(&self, origin: V, dir: V, t_min: f64) -> Option<Hit> {
        if self.nodes.is_empty() {
            return None;
        }
        let inv = dir.map(|d| if d.abs() > 1e-300 { 1.0 / d } else { f64::INFINITY.copysign(d) });
        let mut best: Option<Hit> = None;
        let mut stack = [0usize; 96];
        let mut top = 1;
        while top > 0 {
            top -= 1;
            let node = &self.nodes[stack[top]];
            let limit = best.as_ref().map_or(f64::INFINITY, |h| h.t);
            if !slab(node.low, node.high, origin, inv, limit) {
                continue;
            }
            if node.count > 0 {
                for i in node.start..node.start + node.count {
                    let Some(t) = intersect(&self.triangles[i], origin, dir) else { continue };
                    if t > t_min && t < best.as_ref().map_or(f64::INFINITY, |h| h.t) {
                        best = Some(Hit { t, triangle: i });
                    }
                }
            } else if top + 2 <= stack.len() {
                stack[top] = node.left;
                stack[top + 1] = node.right;
                top += 2;
            }
        }
        best
    }
}

fn slab(low: V, high: V, origin: V, inv: V, limit: f64) -> bool {
    let (mut near, mut far) = (0.0f64, limit);
    for k in 0..3 {
        let (mut a, mut b) = ((low[k] - origin[k]) * inv[k], (high[k] - origin[k]) * inv[k]);
        if a.is_nan() || b.is_nan() {
            // Parallel to the slab with the origin on its plane: inside it.
            (a, b) = (f64::NEG_INFINITY, f64::INFINITY);
        }
        if a > b {
            std::mem::swap(&mut a, &mut b);
        }
        near = near.max(a);
        far = far.min(b);
        if near > far {
            return false;
        }
    }
    true
}

/// Möller and Trumbore's test: the distance along the ray, either side of the triangle.
fn intersect(t: &Triangle, origin: V, dir: V) -> Option<f64> {
    let p = cross(dir, t.e2);
    let det = dot(t.e1, p);
    if det.abs() < 1e-300 {
        return None;
    }
    let inv = 1.0 / det;
    let s = sub(origin, t.v0);
    let u = dot(s, p) * inv;
    if !(0.0..=1.0).contains(&u) {
        return None;
    }
    let q = cross(s, t.e1);
    let v = dot(dir, q) * inv;
    if v < 0.0 || u + v > 1.0 {
        return None;
    }
    let d = dot(t.e2, q) * inv;
    d.is_finite().then_some(d)
}

// ---------------------------------------------------------------- random numbers

struct Random(u64);
impl Random {
    fn new(seed: u64, a: u64, b: u64) -> Self {
        let mut r = Random(seed ^ a.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ b.wrapping_mul(0xBF58_476D_1CE4_E5B9));
        r.next();
        r
    }
    /// splitmix64, in [0, 1).
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        (z >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// A direction about unit `axis` with probability density proportional to `cos^m`.
fn cos_power(axis: V, m: f64, r: &mut Random) -> V {
    let cos_t = r.next().powf(1.0 / (m + 1.0));
    let sin_t = (1.0 - cos_t * cos_t).max(0.0).sqrt();
    let phi = 2.0 * PI * r.next();
    let (a, b) = basis(axis);
    add(mul(axis, cos_t), add(mul(a, sin_t * phi.cos()), mul(b, sin_t * phi.sin())))
}

/// How far light goes in foam before it is scattered, m.
fn free_path(scattering_per_m: f64, r: &mut Random) -> f64 {
    if scattering_per_m > 0.0 {
        -(1.0 - r.next()).ln() / scattering_per_m
    } else {
        f64::INFINITY
    }
}

/// The Henyey-Greenstein density per steradian of turning by an angle of cosine `cos`.
fn henyey_greenstein_density(cos: f64, g: f64) -> f64 {
    (1.0 - g * g) / (4.0 * PI * (1.0 + g * g - 2.0 * g * cos).max(1e-12).powf(1.5))
}

/// A direction scattered from `dir` with mean cosine `g`.
fn henyey_greenstein(dir: V, g: f64, r: &mut Random) -> V {
    let u = r.next();
    let cos = if g.abs() < 1e-6 {
        1.0 - 2.0 * u
    } else {
        let s = (1.0 - g * g) / (1.0 - g + 2.0 * g * u);
        ((1.0 + g * g - s * s) / (2.0 * g)).clamp(-1.0, 1.0)
    };
    let sin = (1.0 - cos * cos).max(0.0).sqrt();
    let phi = 2.0 * PI * r.next();
    let (a, b) = basis(dir);
    unit(add(mul(dir, cos), add(mul(a, sin * phi.cos()), mul(b, sin * phi.sin())))).unwrap_or(dir)
}

/// The exponent of `cos^m` whose intensity halves at `half_angle_deg`.
pub fn cos_exponent(half_angle_deg: f64) -> f64 {
    let c = half_angle_deg.to_radians().cos();
    0.5f64.ln() / c.ln()
}

/// Fresnel reflectance for unpolarised light from index `n1` into `n2`, and the cosine of the
/// transmitted angle (None: total internal reflection).
fn fresnel(cos_i: f64, n1: f64, n2: f64) -> (f64, Option<f64>) {
    let eta = n1 / n2;
    let sin_t2 = eta * eta * (1.0 - cos_i * cos_i);
    if sin_t2 >= 1.0 {
        return (1.0, None);
    }
    let cos_t = (1.0 - sin_t2).sqrt();
    let rs = (n1 * cos_i - n2 * cos_t) / (n1 * cos_i + n2 * cos_t);
    let rp = (n2 * cos_i - n1 * cos_t) / (n2 * cos_i + n1 * cos_t);
    (0.5 * (rs * rs + rp * rp), Some(cos_t))
}

// ---------------------------------------------------------------- tallies

#[derive(Clone)]
struct Tally {
    /// receivers × sources, W.
    received: Vec<f64>,
    /// Per detector cell, W and lm.
    watts: Vec<f64>,
    lumens: Vec<f64>,
    /// W × nm, for the mean wavelength.
    colour: Vec<f64>,
    spectra: Vec<spectrum::Counted>,
    /// Far-field bins, W and lm.
    far: Vec<f64>,
    far_lm: Vec<f64>,
    /// Per body, W.
    absorbed: Vec<f64>,
    escaped: f64,
    lost: f64,
    paths: Vec<Path3>,
}

#[derive(Clone, Debug, Serialize)]
pub struct Path3 {
    pub source: String,
    pub points: Vec<V>,
    /// `escaped`, `absorbed` (by `body`), or `lost`.
    pub end: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub body: Option<String>,
}

impl Tally {
    fn new(receivers: usize, sources: usize, cells: usize, bodies: usize, meters: &[Spectrometer]) -> Self {
        Tally {
            received: vec![0.0; receivers * sources],
            watts: vec![0.0; cells],
            lumens: vec![0.0; cells],
            colour: vec![0.0; cells],
            spectra: meters.iter().map(|s| spectrum::Counted::new(s.bins)).collect(),
            far: vec![0.0; POLAR_BINS * AZIMUTH_BINS],
            far_lm: vec![0.0; POLAR_BINS * AZIMUTH_BINS],
            absorbed: vec![0.0; bodies],
            escaped: 0.0,
            lost: 0.0,
            paths: Vec::new(),
        }
    }
    fn merge(&mut self, o: Tally) {
        let sum = |a: &mut Vec<f64>, b: &[f64]| a.iter_mut().zip(b).for_each(|(x, y)| *x += y);
        sum(&mut self.received, &o.received);
        sum(&mut self.watts, &o.watts);
        sum(&mut self.lumens, &o.lumens);
        sum(&mut self.colour, &o.colour);
        self.spectra.iter_mut().zip(&o.spectra).for_each(|(a, b)| a.merge(b));
        sum(&mut self.far, &o.far);
        sum(&mut self.far_lm, &o.far_lm);
        sum(&mut self.absorbed, &o.absorbed);
        self.escaped += o.escaped;
        self.lost += o.lost;
        self.paths.extend(o.paths);
    }
}

/// A detector plane, ready for counting.
struct Plane {
    center: V,
    normal: V,
    across: V,
    up: V,
    width: f64,
    height: f64,
    cells: [usize; 2],
    offset: usize,
    two_sided: bool,
}

struct Disc {
    position: V,
    normal: V,
    radius: f64,
    cos_fov: f64,
}

struct Setup<'a> {
    case: &'a OpticsRaytrace3dCase,
    scene: &'a Scene,
    /// Per scene body: its surface.
    surfaces: &'a [OpticalSurface],
    planes: &'a [Plane],
    discs: &'a [Disc],
    meters: &'a [spectrum::Meter],
    axis: V,
    far_basis: (V, V),
    cells: usize,
    /// Per source: the medium it starts in (a refracting body's index, or None for air).
    start_medium: &'a [Option<usize>],
    count_planes: bool,
}

/// Where a ray leaving `origin` along `dir` crosses a plane through `point` with unit normal
/// `normal`, if ahead within `limit`.
fn plane_cross(point: V, normal: V, origin: V, dir: V, limit: f64) -> Option<f64> {
    let d = dot(dir, normal);
    if d.abs() < 1e-300 {
        return None;
    }
    let t = dot(sub(point, origin), normal) / d;
    (t > 0.0 && t < limit).then_some(t)
}

impl Setup<'_> {
    /// Count what the segment from `origin` along unit `dir` for `limit` metres crosses.
    fn count(&self, tally: &mut Tally, source: usize, (origin, dir, limit): (V, V, f64), [w, lm, nm]: [f64; 3]) {
        let sources = self.case.sources.len();
        for (r, disc) in self.discs.iter().enumerate() {
            let cos = -dot(dir, disc.normal);
            if cos < disc.cos_fov || cos <= 0.0 {
                continue;
            }
            let Some(t) = plane_cross(disc.position, disc.normal, origin, dir, limit) else { continue };
            if length(sub(add(origin, mul(dir, t)), disc.position)) <= disc.radius {
                tally.received[r * sources + source] += w;
            }
        }
        if !self.count_planes {
            return;
        }
        let coloured = self.case.sources[source].has_colour();
        for (meter, counted) in self.meters.iter().zip(&mut tally.spectra) {
            meter.count(counted, (origin, dir, limit), [w, lm, if coloured { nm } else { 0.0 }]);
        }
        for plane in self.planes {
            if !plane.two_sided && dot(dir, plane.normal) >= 0.0 {
                continue;
            }
            let Some(t) = plane_cross(plane.center, plane.normal, origin, dir, limit) else { continue };
            let local = sub(add(origin, mul(dir, t)), plane.center);
            let (x, y) = (dot(local, plane.across) / plane.width + 0.5, dot(local, plane.up) / plane.height + 0.5);
            if !(0.0..1.0).contains(&x) || !(0.0..1.0).contains(&y) {
                continue;
            }
            let i = ((x * plane.cells[0] as f64) as usize).min(plane.cells[0] - 1);
            let j = ((y * plane.cells[1] as f64) as usize).min(plane.cells[1] - 1);
            let cell = plane.offset + j * plane.cells[0] + i;
            tally.watts[cell] += w;
            tally.lumens[cell] += lm;
            tally.colour[cell] += w * nm;
        }
    }

    fn far_bin(&self, dir: V) -> usize {
        let cos = dot(dir, self.axis).clamp(-1.0, 1.0);
        let theta = cos.acos().to_degrees();
        let phi = dot(dir, self.far_basis.1).atan2(dot(dir, self.far_basis.0)).to_degrees().rem_euclid(360.0);
        let p = ((theta / (180.0 / POLAR_BINS as f64)) as usize).min(POLAR_BINS - 1);
        let a = ((phi / (360.0 / AZIMUTH_BINS as f64)) as usize).min(AZIMUTH_BINS - 1);
        p * AZIMUTH_BINS + a
    }

    /// Trace `count` rays of `source` from ray number `first`.
    fn chunk(&self, source: usize, first: usize, count: usize, record: usize) -> Tally {
        let case = self.case;
        let s = &case.sources[source];
        let mut tally = Tally::new(self.discs.len(), case.sources.len(), self.cells, self.surfaces.len(), &case.spectrometers);
        let mut random = Random::new(case.seed, source as u64, (first / CHUNK) as u64);
        let axis = unit(s.direction).unwrap_or([0.0, 0.0, 1.0]);
        let (da, db) = basis(axis);
        let m = cos_exponent(s.half_angle_deg);
        let w0 = s.power_w / s.rays as f64;
        let efficacy = s.luminous_efficacy_lm_per_w.unwrap_or(0.0);
        let offset = 1e-7 * self.scene.scale;
        for n in 0..count {
            let mut points = (first + n < record).then(Vec::new);
            // The start: a point on the disc, a direction in the pattern.
            let (r, a) = (s.radius_m * random.next().sqrt(), 2.0 * PI * random.next());
            let mut origin = add(s.position_m, add(mul(da, r * a.cos()), mul(db, r * a.sin())));
            let mut dir = cos_power(axis, m, &mut random);
            let nm = s.wavelength(&mut random);
            let mut w = w0;
            let mut medium = self.start_medium[source];
            let mut end = ("lost", None);
            if let Some(p) = points.as_mut() {
                p.push(origin);
            }
            let mut bounce = 0;
            let mut scatterings = 0;
            loop {
                if w < CUTOFF * w0 || bounce > case.max_bounces || scatterings > MAX_SCATTERINGS {
                    tally.lost += w;
                    break;
                }
                let hit = self.scene.hit(origin, dir, offset);
                let mut limit = hit.as_ref().map_or(f64::INFINITY, |h| h.t);
                // In foam the light may be scattered before it meets a surface.
                let mut scattered = None;
                if let Some((b, OpticalSurface::Foam { scattering_per_m, anisotropy, .. })) = medium.map(|b| (b, &self.surfaces[b])) {
                    let free = free_path(*scattering_per_m, &mut random);
                    if free < limit {
                        limit = free;
                        scattered = Some((b, *anisotropy));
                    }
                }
                self.count(&mut tally, source, (origin, dir, limit), [w, w * efficacy, nm]);
                if let Some((b, g)) = scattered {
                    let kept = w * (-self.surfaces[b].absorption() * limit).exp();
                    tally.absorbed[b] += w - kept;
                    w = kept;
                    origin = add(origin, mul(dir, limit));
                    dir = henyey_greenstein(dir, g, &mut random);
                    scatterings += 1;
                    if let Some(p) = points.as_mut() {
                        p.push(origin);
                    }
                    continue;
                }
                let Some(hit) = hit else {
                    let bin = self.far_bin(dir);
                    tally.far[bin] += w;
                    tally.far_lm[bin] += w * efficacy;
                    tally.escaped += w;
                    if let Some(p) = points.as_mut() {
                        p.push(add(origin, mul(dir, self.scene.scale.max(0.01) * 0.5)));
                    }
                    end = ("escaped", None);
                    break;
                };
                let triangle = &self.scene.triangles[hit.triangle];
                let body = triangle.body;
                // Bulk absorption on the way through a clear body or foam.
                if let Some(b) = medium {
                    let kept = w * (-self.surfaces[b].absorption() * hit.t).exp();
                    tally.absorbed[b] += w - kept;
                    w = kept;
                }
                let at = add(origin, mul(dir, hit.t));
                if let Some(p) = points.as_mut() {
                    p.push(at);
                }
                let entering = dot(dir, triangle.normal) < 0.0;
                // The normal on the side the light comes from.
                let facing = if entering { triangle.normal } else { mul(triangle.normal, -1.0) };
                bounce += 1;
                match &self.surfaces[body] {
                    OpticalSurface::Absorb => {
                        tally.absorbed[body] += w;
                        end = ("absorbed", Some(body));
                        w = 0.0;
                    }
                    OpticalSurface::Mirror { reflectance } => {
                        tally.absorbed[body] += w * (1.0 - reflectance);
                        w *= reflectance;
                        dir = sub(dir, mul(triangle.normal, 2.0 * dot(dir, triangle.normal)));
                        origin = add(at, mul(facing, offset));
                    }
                    OpticalSurface::Diffuse { reflectance } => {
                        tally.absorbed[body] += w * (1.0 - reflectance);
                        w *= reflectance;
                        dir = cos_power(facing, 1.0, &mut random);
                        origin = add(at, mul(facing, offset));
                    }
                    OpticalSurface::Foam { .. } => {
                        origin = add(at, mul(facing, -offset));
                        medium = if entering { Some(body) } else { None };
                    }
                    // Light passes a grating film's back face as it came.
                    OpticalSurface::Grating(g) if g.transmits && !entering => origin = add(at, mul(facing, -offset)),
                    OpticalSurface::Grating(g) => {
                        tally.absorbed[body] += w * (1.0 - g.reflectance);
                        w *= g.reflectance;
                        match g.turn(dir, facing, at, nm, &mut random) {
                            Some(out) => dir = out,
                            None => {
                                tally.absorbed[body] += w;
                                end = ("absorbed", Some(body));
                                w = 0.0;
                            }
                        }
                        origin = add(at, mul(facing, if g.transmits { -offset } else { offset }));
                    }
                    surface @ OpticalSurface::Refract { .. } => {
                        let index = refractive(surface, nm);
                        let (n1, n2) = match (entering, medium) {
                            (true, Some(m)) => (refractive(&self.surfaces[m], nm), index),
                            (true, None) => (1.0, index),
                            (false, _) => (index, 1.0),
                        };
                        let cos_i = -dot(dir, facing);
                        let (reflect, cos_t) = fresnel(cos_i.clamp(0.0, 1.0), n1, n2);
                        match cos_t {
                            Some(cos_t) if random.next() >= reflect => {
                                let eta = n1 / n2;
                                dir = unit(add(mul(dir, eta), mul(facing, eta * cos_i - cos_t))).unwrap_or(dir);
                                origin = add(at, mul(facing, -offset));
                                medium = if entering { Some(body) } else { None };
                            }
                            _ => {
                                dir = sub(dir, mul(facing, 2.0 * dot(dir, facing)));
                                origin = add(at, mul(facing, offset));
                            }
                        }
                    }
                }
                if w <= 0.0 {
                    break;
                }
            }
            if let Some(points) = points {
                let (end, body) = end;
                tally.paths.push(Path3 { source: s.name.clone(), points, end: end.into(), body: body.map(|b: usize| self.case_body_name(b)) });
            }
        }
        tally
    }

    fn case_body_name(&self, scene_body: usize) -> String {
        self.case.bodies.get(scene_body).map(|b| b.name.clone()).unwrap_or_default()
    }
}

/// A body's index for light of wavelength `nm`. With an Abbe number V it is Cauchy's
/// `A + B / λ²`, through `index` at the d line with `V = (n_d - 1) / (n_F - n_C)`.
fn refractive(surface: &OpticalSurface, nm: f64) -> f64 {
    match surface {
        OpticalSurface::Refract { index, abbe_number: Some(v), .. } => {
            let inverse = |nm: f64| 1.0 / (nm * nm);
            let b = (index - 1.0) / (v * (inverse(BLUE_NM) - inverse(RED_NM)));
            (index + b * (inverse(nm) - inverse(YELLOW_NM))).max(1.0)
        }
        OpticalSurface::Refract { index, .. } => *index,
        _ => 1.0,
    }
}

/// Whether `p` is inside the closed surface `body` (an odd number of crossings along a fixed,
/// skewed direction).
fn inside(body: &SurfaceBody, p: V) -> bool {
    let dir = [0.577_215_664_9, 0.577_350_269_2, 0.577_485_172_8];
    let mut crossings = 0usize;
    for t in &body.triangles {
        let [a, b, c] = t.map(|i| body.vertices.get(i).copied());
        let (Some(a), Some(b), Some(c)) = (a, b, c) else { continue };
        let triangle = Triangle { v0: a, e1: sub(b, a), e2: sub(c, a), normal: [0.0; 3], body: 0 };
        if intersect(&triangle, p, dir).is_some_and(|t| t > 0.0) {
            crossings += 1;
        }
    }
    crossings % 2 == 1
}

// ---------------------------------------------------------------- the run

#[derive(Clone, Debug, Serialize)]
pub struct ReceiverReport {
    pub name: String,
    pub position_m: V,
    pub power_w: f64,
    pub irradiance_w_per_m2: f64,
    /// Power from each source, W.
    pub from_sources: BTreeMap<String, f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub paired_source: Option<String>,
    /// Power from the paired source, W.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub paired_power_w: Option<f64>,
    /// Power from the other sources over that from the paired source.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub crosstalk: Option<f64>,
    /// Without the test objects, W.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub clear_power_w: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub clear_paired_power_w: Option<f64>,
    /// The paired power over the clear paired power.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fraction_of_clear: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub blocked: Option<bool>,
}

#[derive(Clone, Debug, Serialize)]
pub struct DetectorReport {
    pub name: String,
    pub cells: [usize; 2],
    pub power_w: f64,
    pub peak_w_per_m2: f64,
    pub mean_w_per_m2: f64,
    pub min_w_per_m2: f64,
    /// The smallest cell's irradiance over the mean.
    pub uniformity: f64,
    /// Where the light falls on average, m.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub centroid_m: Option<V>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub peak_lux: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mean_lux: Option<f64>,
}

#[derive(Clone, Debug, Serialize)]
pub struct FarField {
    pub axis: V,
    /// The polar angle at each bin's centre, degrees.
    pub angle_deg: Vec<f64>,
    /// Mean over azimuth, W/sr.
    pub intensity_w_per_sr: Vec<f64>,
    /// Mean over azimuth, cd, when the sources have efficacies.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub intensity_cd: Vec<f64>,
    pub peak_w_per_sr: f64,
    pub peak_angle_deg: f64,
    /// The full angle within which the intensity is at least half its peak, degrees.
    pub beam_angle_deg: Option<f64>,
    /// The same at a tenth of the peak.
    pub field_angle_deg: Option<f64>,
    pub power_w: f64,
}

impl OpticsRaytrace3dCase {
    fn check(&self) -> Result<()> {
        require(
            (!self.sources.is_empty() || self.room_light.is_some()) && self.sources.len() <= MAX_SOURCES,
            format!("1 to {MAX_SOURCES} light sources, or room light"),
        )?;
        require(self.receivers.len() <= MAX_RECEIVERS, format!("at most {MAX_RECEIVERS} receivers"))?;
        require(self.detectors.len() <= MAX_DETECTORS, format!("at most {MAX_DETECTORS} detector planes"))?;
        require(self.max_bounces >= 1 && self.max_bounces <= MAX_BOUNCES, format!("max_bounces is 1 to {MAX_BOUNCES}"))?;
        require(self.path_rays <= MAX_PATHS, format!("at most {MAX_PATHS} recorded rays"))?;
        require(self.switch_fraction.is_finite() && self.switch_fraction > 0.0 && self.switch_fraction < 1.0, "switch_fraction is between 0 and 1")?;
        let mut names = std::collections::BTreeSet::new();
        let mut triangles = 0usize;
        for b in &self.bodies {
            require(names.insert(b.name.as_str()), format!("two bodies are named {}", b.name))?;
            b.validate()?;
            triangles += b.triangles.len();
        }
        require(triangles <= 2 * super::bodies::MAX_TRIANGLES, "too many triangles over all bodies")?;
        self.default_surface.check("default_surface")?;
        for (name, s) in &self.surfaces {
            require(names.contains(name.as_str()), format!("a surface is given for {name}, which is not a body"))?;
            s.check(name)?;
        }
        for name in &self.test_objects {
            require(names.contains(name.as_str()), format!("the test object {name} is not a body"))?;
        }
        let mut rays = 0usize;
        let mut source_names = std::collections::BTreeSet::new();
        for s in &self.sources {
            require(source_names.insert(s.name.as_str()), format!("two sources are named {}", s.name))?;
            require(finite(&s.position_m) && unit(s.direction).is_some(), format!("{}: a finite position and a direction", s.name))?;
            require(
                s.half_angle_deg.is_finite() && (0.5..=89.5).contains(&s.half_angle_deg),
                format!("{}: the half-intensity angle is 0.5 to 89.5 degrees", s.name),
            )?;
            require(s.power_w.is_finite() && s.power_w > 0.0 && s.power_w <= 1e6, format!("{}: power is above 0 W", s.name))?;
            require(s.rays >= 1 && s.rays <= MAX_RAYS, format!("{}: 1 to {MAX_RAYS} rays", s.name))?;
            require(s.radius_m.is_finite() && s.radius_m >= 0.0, format!("{}: the radius is 0 m or more", s.name))?;
            if let Some(e) = s.luminous_efficacy_lm_per_w {
                require(e.is_finite() && (0.0..=683.0).contains(&e), format!("{}: the efficacy is 0 to 683 lm/W", s.name))?;
            }
            for nm in s.wavelength_nm.iter().chain(s.spectrum.iter().map(|[nm, _]| nm)) {
                require(nm.is_finite() && (200.0..=20_000.0).contains(nm), format!("{}: wavelengths are from 200 to 20000 nm", s.name))?;
            }
            require(
                s.spectrum.len() <= MAX_SPECTRUM && s.spectrum.iter().all(|[_, p]| p.is_finite() && (0.0..=1e30).contains(p)),
                format!("{}: a spectrum has at most {MAX_SPECTRUM} wavelengths with powers of 0 or more", s.name),
            )?;
            require(
                s.spectrum.is_empty() || (s.wavelength_nm.is_none() && s.spectrum.iter().any(|[_, p]| *p > 0.0)),
                format!("{}: give a wavelength or a spectrum with some power, not both", s.name),
            )?;
            rays += s.rays;
        }
        require(rays <= MAX_RAYS, format!("{rays} rays in all; at most {MAX_RAYS}"))?;
        for r in &self.receivers {
            require(finite(&r.position_m) && unit(r.normal).is_some(), format!("{}: a finite position and a normal", r.name))?;
            require(r.radius_m.is_finite() && r.radius_m > 0.0, format!("{}: the radius is above 0 m", r.name))?;
            require(
                r.half_fov_deg.is_finite() && r.half_fov_deg > 0.0 && r.half_fov_deg <= 90.0,
                format!("{}: the field of view is 0 to 90 degrees", r.name),
            )?;
            if let Some(p) = &r.paired_source {
                require(source_names.contains(p.as_str()), format!("{}: its paired source {p} is not a source", r.name))?;
            }
        }
        let mut cells = 0usize;
        for d in &self.detectors {
            require(finite(&d.center_m) && unit(d.normal).is_some(), format!("{}: a finite centre and a normal", d.name))?;
            require(unit(cross(d.up, d.normal)).is_some(), format!("{}: up must not be along the normal", d.name))?;
            require(d.width_m.is_finite() && d.width_m > 0.0 && d.height_m.is_finite() && d.height_m > 0.0, format!("{}: a size above 0 m", d.name))?;
            require(d.cells[0] >= 1 && d.cells[1] >= 1, format!("{}: at least one cell each way", d.name))?;
            cells = cells.saturating_add(d.cells[0].saturating_mul(d.cells[1]));
        }
        require(
            self.spectrometers.len() <= MAX_SPECTROMETERS && self.cameras.len() <= MAX_CAMERAS,
            format!("at most {MAX_SPECTROMETERS} spectrum meters and {MAX_CAMERAS} cameras"),
        )?;
        let mut names = std::collections::BTreeSet::new();
        for s in &self.spectrometers {
            require(names.insert(s.name.as_str()), format!("two spectrum meters are named {}", s.name))?;
            s.check()?;
        }
        for c in &self.cameras {
            c.check()?;
        }
        require(cells <= MAX_DETECTOR_CELLS, format!("{cells} detector cells; at most {MAX_DETECTOR_CELLS}"))?;
        if let Some(room) = &self.room_light {
            room.check(&self.bodies, self.detectors.len())?;
        }
        if let Some(a) = self.far_field_axis {
            require(unit(a).is_some(), "the far-field axis needs a direction")?;
        }
        Ok(())
    }

    fn trace(
        &self,
        scene: &Scene,
        surfaces: &[OpticalSurface],
        setup_planes: &[Plane],
        discs: &[Disc],
        axis: V,
        starts: &[Option<usize>],
        full: bool,
    ) -> Tally {
        let cells = setup_planes.iter().map(|p| p.cells[0] * p.cells[1]).sum();
        let meters: Vec<spectrum::Meter> = self.spectrometers.iter().map(Spectrometer::meter).collect();
        let setup = Setup {
            case: self,
            scene,
            surfaces,
            planes: setup_planes,
            discs,
            meters: &meters,
            axis,
            far_basis: basis(axis),
            cells: if full { cells } else { 0 },
            start_medium: starts,
            count_planes: full,
        };
        let per_source = if full { self.path_rays.div_ceil(self.sources.len().max(1)) } else { 0 };
        let jobs: Vec<(usize, usize, usize)> = self
            .sources
            .iter()
            .enumerate()
            .flat_map(|(s, source)| (0..source.rays.div_ceil(CHUNK)).map(move |c| (s, c * CHUNK, CHUNK.min(source.rays - c * CHUNK))))
            .collect();
        let mut total = Tally::new(discs.len(), self.sources.len(), setup.cells, surfaces.len(), &self.spectrometers);
        // Batches keep at most a few dozen tallies alive; they are added up in a fixed order.
        for batch in jobs.chunks(32) {
            #[cfg(feature = "parallel")]
            let tallies: Vec<Tally> = {
                use rayon::prelude::*;
                batch.par_iter().map(|&(s, first, count)| setup.chunk(s, first, count, per_source)).collect()
            };
            #[cfg(not(feature = "parallel"))]
            let tallies: Vec<Tally> = batch.iter().map(|&(s, first, count)| setup.chunk(s, first, count, per_source)).collect();
            for t in tallies {
                total.merge(t);
            }
        }
        total
    }

    pub(crate) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        self.check()?;
        let mut notes: Vec<String> = Vec::new();
        let surfaces: Vec<OpticalSurface> =
            self.bodies.iter().map(|b| self.surfaces.get(&b.name).cloned().unwrap_or_else(|| self.default_surface.clone())).collect();
        let all: Vec<(usize, &SurfaceBody)> = self.bodies.iter().enumerate().collect();
        let scene = Scene::new(&all)?;
        let starts: Vec<Option<usize>> = self
            .sources
            .iter()
            .map(|s| {
                let mut start = None;
                for (b, body) in self.bodies.iter().enumerate() {
                    if inside(body, s.position_m) {
                        match surfaces[b] {
                            OpticalSurface::Refract { .. } | OpticalSurface::Foam { .. } => start = Some(b),
                            _ => notes.push(format!("{} is inside {}, which is opaque: its light is absorbed at once", s.name, body.name)),
                        }
                    }
                }
                start
            })
            .collect();
        let planes: Vec<Plane> = {
            let mut offset = 0;
            self.detectors
                .iter()
                .map(|d| {
                    let normal = unit(d.normal).unwrap_or([0.0, 0.0, 1.0]);
                    let up = unit(sub(d.up, mul(normal, dot(d.up, normal)))).unwrap_or(basis(normal).1);
                    let plane = Plane {
                        center: d.center_m,
                        normal,
                        across: cross(up, normal),
                        up,
                        width: d.width_m,
                        height: d.height_m,
                        cells: d.cells,
                        offset,
                        two_sided: d.two_sided,
                    };
                    offset += d.cells[0] * d.cells[1];
                    plane
                })
                .collect()
        };
        let discs: Vec<Disc> = self
            .receivers
            .iter()
            .map(|r| Disc {
                position: r.position_m,
                normal: unit(r.normal).unwrap_or([0.0, 0.0, 1.0]),
                radius: r.radius_m,
                cos_fov: r.half_fov_deg.to_radians().cos(),
            })
            .collect();
        let axis = self.far_field_axis.and_then(unit).or_else(|| self.sources.first().and_then(|s| unit(s.direction))).unwrap_or([0.0, 0.0, 1.0]);
        let mut tally = self.trace(&scene, &surfaces, &planes, &discs, axis, &starts, true);

        // The clear path: the same trace without the test objects, receivers only.
        let clear = if !self.test_objects.is_empty() && !self.receivers.is_empty() {
            let kept: Vec<(usize, &SurfaceBody)> = all.iter().copied().filter(|(_, b)| !self.test_objects.contains(&b.name)).collect();
            let scene = Scene::new(&kept)?;
            let clear_starts: Vec<Option<usize>> = starts.iter().map(|s| s.filter(|b| !self.test_objects.contains(&self.bodies[*b].name))).collect();
            Some(self.trace(&scene, &surfaces, &planes, &discs, axis, &clear_starts, false))
        } else {
            None
        };

        let sources = self.sources.len();
        let emitted: f64 = self.sources.iter().map(|s| s.power_w).sum();
        let receivers: Vec<ReceiverReport> = self
            .receivers
            .iter()
            .enumerate()
            .map(|(r, rec)| {
                let row = &tally.received[r * sources..(r + 1) * sources];
                let power: f64 = row.iter().sum();
                let paired = rec.paired_source.as_ref().and_then(|p| self.sources.iter().position(|s| &s.name == p));
                let paired_power = paired.map(|p| row[p]);
                let clear_row = clear.as_ref().map(|c| &c.received[r * sources..(r + 1) * sources]);
                let clear_paired = paired.zip(clear_row).map(|(p, row)| row[p]);
                let fraction = paired_power.zip(clear_paired).and_then(|(p, c)| (c > 0.0).then_some(p / c));
                ReceiverReport {
                    name: rec.name.clone(),
                    position_m: rec.position_m,
                    power_w: power,
                    irradiance_w_per_m2: power / (PI * rec.radius_m * rec.radius_m),
                    from_sources: self.sources.iter().zip(row).map(|(s, w)| (s.name.clone(), *w)).collect(),
                    paired_source: rec.paired_source.clone(),
                    paired_power_w: paired_power,
                    crosstalk: paired_power.and_then(|p| (p > 0.0).then_some((power - p) / p)),
                    clear_power_w: clear_row.map(|row| row.iter().sum()),
                    clear_paired_power_w: clear_paired,
                    fraction_of_clear: fraction,
                    blocked: fraction.map(|f| f < self.switch_fraction),
                }
            })
            .collect();
        for r in &receivers {
            if r.paired_source.is_some() && clear.is_some() && r.fraction_of_clear.is_none() {
                notes.push(format!("{} gets no light from its paired source even with the test objects removed: aim it", r.name));
            }
        }
        // Colours are told where every source has one.
        let coloured = !self.sources.is_empty() && self.sources.iter().all(LightSource::has_colour);
        let splits = surfaces.iter().any(|s| matches!(s, OpticalSurface::Grating(_)));
        if !coloured && !self.sources.is_empty() && (splits || !self.spectrometers.is_empty()) {
            notes.push("a source without a wavelength counts as yellow light of 588 nm at a grating and has no place in a spectrum".into());
        }
        let photometric = self.sources.iter().any(|s| s.luminous_efficacy_lm_per_w.is_some());
        let mut detectors = Vec::new();
        let mut maps = Vec::new();
        for (d, plane) in self.detectors.iter().zip(&planes) {
            let n = plane.cells[0] * plane.cells[1];
            let area = plane.width * plane.height / n as f64;
            let watts = &tally.watts[plane.offset..plane.offset + n];
            let lumens = &tally.lumens[plane.offset..plane.offset + n];
            let e: Vec<f64> = watts.iter().map(|w| w / area).collect();
            let lux: Vec<f64> = lumens.iter().map(|l| l / area).collect();
            let power: f64 = watts.iter().sum();
            let mean = power / (plane.width * plane.height);
            let min = e.iter().cloned().fold(f64::INFINITY, f64::min);
            let mut centre = [0.0; 3];
            for (cell, w) in watts.iter().enumerate() {
                let (i, j) = (cell % plane.cells[0], cell / plane.cells[0]);
                let x = ((i as f64 + 0.5) / plane.cells[0] as f64 - 0.5) * plane.width;
                let y = ((j as f64 + 0.5) / plane.cells[1] as f64 - 0.5) * plane.height;
                centre = add(centre, mul(add(plane.center, add(mul(plane.across, x), mul(plane.up, y))), *w));
            }
            detectors.push(DetectorReport {
                name: d.name.clone(),
                cells: d.cells,
                power_w: power,
                peak_w_per_m2: e.iter().cloned().fold(0.0, f64::max),
                mean_w_per_m2: mean,
                min_w_per_m2: min,
                uniformity: if mean > 0.0 { min / mean } else { 0.0 },
                centroid_m: (power > 0.0).then(|| mul(centre, 1.0 / power)),
                peak_lux: photometric.then(|| lux.iter().cloned().fold(0.0, f64::max)),
                mean_lux: photometric.then(|| lumens.iter().sum::<f64>() / (plane.width * plane.height)),
            });
            maps.push(json!({
                "name": d.name,
                "center_m": plane.center,
                "across": plane.across,
                "up": plane.up,
                "width_m": plane.width,
                "height_m": plane.height,
                "cells": d.cells,
                "irradiance_w_per_m2": e,
                "illuminance_lux": if photometric { json!(lux) } else { json!(null) },
                // Null where no light arrived.
                "mean_wavelength_nm": coloured.then(|| {
                    let sums = &tally.colour[plane.offset..plane.offset + n];
                    sums.iter().zip(watts).map(|(c, w)| (*w > 0.0).then(|| c / w)).collect::<Vec<_>>()
                }),
            }));
        }
        let far = far_field(&tally.far, &tally.far_lm, axis, photometric);
        let absorbed: BTreeMap<String, f64> = self.bodies.iter().zip(&tally.absorbed).map(|(b, w)| (b.name.clone(), *w)).collect();
        let accounted = tally.escaped + tally.lost + tally.absorbed.iter().sum::<f64>();
        if tally.lost > 0.01 * emitted {
            notes.push(format!("{:.1}% of the light was still bouncing when it was dropped: raise max_bounces", 100.0 * tally.lost / emitted));
        }
        let ray_count: usize = self.sources.iter().map(|s| s.rays).sum();
        if ray_count > 0 {
            notes.push(format!(
                "{ray_count} rays{}; the relative noise of a count of N rays is about 1/sqrt(N)",
                if clear.is_some() { ", traced twice (with and without the test objects)" } else { "" }
            ));
        }
        let room = match &self.room_light {
            Some(room) => {
                let mut result = room_light::run(self, room, &surfaces, &planes)?;
                maps.append(&mut result.maps);
                tally.paths.append(&mut result.paths);
                notes.append(&mut result.notes);
                Some(result.report)
            }
            None => None,
        };
        let spectra: Vec<serde_json::Value> = self.spectrometers.iter().zip(&tally.spectra).map(|(s, c)| s.report(c, photometric)).collect();
        if self.room_light.is_some() && !spectra.is_empty() {
            notes.push("spectrum meters count the sources' light, not the room's".into());
        }
        let pictures = if self.cameras.is_empty() {
            Vec::new()
        } else {
            let start = |p: V| {
                self.bodies
                    .iter()
                    .enumerate()
                    .filter(|(b, _)| matches!(surfaces[*b], OpticalSurface::Refract { .. } | OpticalSurface::Foam { .. }))
                    .find(|(_, body)| inside(body, p))
                    .map(|(b, _)| b)
            };
            let (pictures, more) = render::run(self, &scene, &surfaces, &starts, start, out)?;
            notes.extend(more);
            pictures
        };
        let blocked: Vec<&str> = receivers.iter().filter(|r| r.blocked == Some(true)).map(|r| r.name.as_str()).collect();
        let mut report = json!({
            "emitted_w": emitted,
            "escaped_w": tally.escaped,
            "lost_w": tally.lost,
            "balance_error": if emitted > 0.0 { (accounted - emitted).abs() / emitted } else { 0.0 },
            "absorbed_w": absorbed,
            "receivers": receivers,
            "blocked": blocked,
            "switch_fraction": self.switch_fraction,
            "detectors": detectors,
            "spectrometers": spectra,
            "far_field": far,
            "notes": notes,
        });
        if let Some(room) = room {
            for d in room["detectors"].as_array().into_iter().flatten() {
                if let (Some(name), Some(lux)) = (d["name"].as_str(), d["mean_lux"].as_f64()) {
                    super::domains::metric(m, &format!("room_light_lux_{name}"), lux);
                }
            }
            report["room_light"] = room;
        }
        super::domains::json(out, m, "optics_report.json", &report)?;
        if !maps.is_empty() {
            super::domains::json(out, m, "detectors.json", &maps)?;
        }
        if !pictures.is_empty() {
            super::domains::json(out, m, "optics_render.json", &pictures)?;
        }
        if !tally.paths.is_empty() {
            super::domains::json(out, m, "ray_paths.json", &tally.paths)?;
        }
        super::domains::metric(m, "emitted_w", emitted);
        super::domains::metric(m, "escaped_w", tally.escaped);
        super::domains::metric(m, "rays", ray_count as f64);
        super::domains::metric(m, "blocked_receivers", blocked.len() as f64);
        if let Some(angle) = far.beam_angle_deg {
            super::domains::metric(m, "beam_angle_deg", angle);
        }
        Ok(())
    }
}

/// The far-field intensity averaged over azimuth, and its beam and field angles.
fn far_field(bins: &[f64], bins_lm: &[f64], axis: V, photometric: bool) -> FarField {
    let step = PI / POLAR_BINS as f64;
    let ring = |p: usize| 2.0 * PI * ((p as f64 * step).cos() - ((p + 1) as f64 * step).cos());
    let mean =
        |b: &[f64]| -> Vec<f64> { (0..POLAR_BINS).map(|p| b[p * AZIMUTH_BINS..(p + 1) * AZIMUTH_BINS].iter().sum::<f64>() / ring(p)).collect() };
    let intensity = mean(bins);
    let angle_deg: Vec<f64> = (0..POLAR_BINS).map(|p| (p as f64 + 0.5) * 180.0 / POLAR_BINS as f64).collect();
    let (peak_bin, peak) = intensity.iter().enumerate().fold((0, 0.0), |best, (i, v)| if *v > best.1 { (i, *v) } else { best });
    // The angle on each side of the peak where the curve falls to `level` of it, interpolated;
    // the full angle is twice that from the axis when the peak is on the axis.
    let width = |level: f64| -> Option<f64> {
        if peak <= 0.0 {
            return None;
        }
        let target = level * peak;
        let mut upper = None;
        for p in peak_bin..POLAR_BINS - 1 {
            if intensity[p + 1] < target {
                let f = (intensity[p] - target) / (intensity[p] - intensity[p + 1]);
                upper = Some(angle_deg[p] + f * (angle_deg[p + 1] - angle_deg[p]));
                break;
            }
        }
        let upper = upper?;
        if peak_bin <= 2 {
            return Some(2.0 * upper);
        }
        let mut lower = 0.0;
        for p in (1..=peak_bin).rev() {
            if intensity[p - 1] < target {
                let f = (intensity[p] - target) / (intensity[p] - intensity[p - 1]);
                lower = angle_deg[p] - f * (angle_deg[p] - angle_deg[p - 1]);
                break;
            }
        }
        Some(upper - lower)
    };
    FarField {
        axis,
        intensity_cd: if photometric { mean(bins_lm) } else { Vec::new() },
        peak_w_per_sr: peak,
        peak_angle_deg: angle_deg[peak_bin],
        beam_angle_deg: width(0.5),
        field_angle_deg: width(0.1),
        power_w: bins.iter().sum(),
        angle_deg,
        intensity_w_per_sr: intensity,
    }
}
