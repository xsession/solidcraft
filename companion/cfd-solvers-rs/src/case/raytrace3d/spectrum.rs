//! Spectrum meters: what wavelengths arrive at a point or over an area, and the colour they make
//! (`optics_colour_v1`).
use super::{add, cross, dot, finite, mul, plane_cross, sub, unit, V};
use crate::{require, Result};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::f64::consts::PI;

pub const MAX_SPECTROMETERS: usize = 32;
pub const MAX_SPECTRUM_BINS: usize = 2_000;

/// Counts the light that meets it from in front, by wavelength; it does not block light.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Spectrometer {
    pub name: String,
    pub center_m: V,
    /// The way it faces (light arrives against it).
    pub normal: V,
    /// A point's small round opening, m. Not with `area_m`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radius_m: Option<f64>,
    /// An area's width (along `up × normal`) and height, m.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub area_m: Option<[f64; 2]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub up: Option<V>,
    /// It counts light arriving within this angle of its normal, degrees.
    #[serde(default = "super::ninety")]
    pub half_fov_deg: f64,
    #[serde(default = "range")]
    pub range_nm: [f64; 2],
    #[serde(default = "bins")]
    pub bins: usize,
}

fn range() -> [f64; 2] {
    [380.0, 780.0]
}
fn bins() -> usize {
    80
}

/// What one meter counted, W.
#[derive(Clone, Default)]
pub(super) struct Counted {
    bins: Vec<f64>,
    square: Vec<f64>,
    outside: f64,
    /// From sources with no wavelength.
    uncoloured: f64,
    lumens: f64,
}

impl Counted {
    pub fn new(bins: usize) -> Self {
        Self { bins: vec![0.0; bins], square: vec![0.0; bins], ..Self::default() }
    }
    pub fn merge(&mut self, o: &Counted) {
        let sum = |a: &mut Vec<f64>, b: &[f64]| a.iter_mut().zip(b).for_each(|(x, y)| *x += y);
        sum(&mut self.bins, &o.bins);
        sum(&mut self.square, &o.square);
        self.outside += o.outside;
        self.uncoloured += o.uncoloured;
        self.lumens += o.lumens;
    }
}

/// A meter ready for counting.
pub(super) struct Meter {
    center: V,
    normal: V,
    across: V,
    up: V,
    half: Option<[f64; 2]>,
    radius: f64,
    cos_fov: f64,
    low: f64,
    per_nm: f64,
}

impl Spectrometer {
    pub(super) fn check(&self) -> Result<()> {
        let n = &self.name;
        require(finite(&self.center_m) && unit(self.normal).is_some(), format!("{n}: a finite place and a normal"))?;
        require(self.radius_m.is_some() != self.area_m.is_some(), format!("{n}: a point's radius or an area, one of them"))?;
        let size = |v: f64| v.is_finite() && v > 0.0 && v <= 1e3;
        require(self.radius_m.map_or(true, size) && self.area_m.map_or(true, |a| a.iter().all(|v| size(*v))), format!("{n}: a size above 0 m"))?;
        if let Some(up) = self.up {
            require(unit(cross(up, self.normal)).is_some(), format!("{n}: up must not be along the normal"))?;
        }
        require(
            self.half_fov_deg.is_finite() && self.half_fov_deg > 0.0 && self.half_fov_deg <= 90.0,
            format!("{n}: the field of view is 0 to 90 degrees"),
        )?;
        let [low, high] = self.range_nm;
        require(
            (200.0..=20_000.0).contains(&low) && (200.0..=20_000.0).contains(&high) && low < high,
            format!("{n}: a range within 200 to 20000 nm"),
        )?;
        require((1..=MAX_SPECTRUM_BINS).contains(&self.bins), format!("{n}: 1 to {MAX_SPECTRUM_BINS} steps"))
    }

    pub(super) fn meter(&self) -> Meter {
        let normal = unit(self.normal).unwrap_or([0.0, 0.0, 1.0]);
        let up = self.up.and_then(|u| unit(sub(u, mul(normal, dot(u, normal))))).unwrap_or(super::basis(normal).1);
        let [low, high] = self.range_nm;
        Meter {
            center: self.center_m,
            normal,
            across: cross(up, normal),
            up,
            half: self.area_m.map(|a| [0.5 * a[0], 0.5 * a[1]]),
            radius: self.radius_m.unwrap_or(0.0),
            cos_fov: self.half_fov_deg.to_radians().cos(),
            low,
            per_nm: self.bins as f64 / (high - low),
        }
    }

    fn size(&self) -> f64 {
        self.area_m.map_or(PI * self.radius_m.unwrap_or(0.0).powi(2), |a| a[0] * a[1])
    }

    pub(super) fn report(&self, c: &Counted, photometric: bool) -> Value {
        let [low, high] = self.range_nm;
        let step = (high - low) / self.bins as f64;
        let area = self.size();
        let centre = |i: usize| low + (i as f64 + 0.5) * step;
        let total: f64 = c.bins.iter().sum();
        let density: Vec<f64> = c.bins.iter().map(|w| w / area / step).collect();
        let mean = (total > 0.0).then(|| c.bins.iter().enumerate().map(|(i, w)| w * centre(i)).sum::<f64>() / total);
        let peak = density.iter().enumerate().fold((0, 0.0), |best, (i, v)| if *v > best.1 { (i, *v) } else { best });
        let seen = c.bins.iter().enumerate().fold([0.0; 3], |sum, (i, w)| add(sum, mul(cie(centre(i)), *w)));
        let sum: f64 = seen.iter().sum();
        json!({
            "name": self.name,
            "center_m": self.center_m,
            "area_m2": area,
            "wavelength_nm": (0..self.bins).map(centre).collect::<Vec<_>>(),
            "irradiance_w_per_m2_nm": density,
            // One standard deviation of each value, from the number of rays.
            "noise_w_per_m2_nm": c.square.iter().map(|s| s.sqrt() / area / step).collect::<Vec<_>>(),
            "irradiance_w_per_m2": (total + c.outside + c.uncoloured) / area,
            "outside_range_w_per_m2": c.outside / area,
            "without_wavelength_w_per_m2": c.uncoloured / area,
            "peak_nm": (peak.1 > 0.0).then(|| centre(peak.0)),
            "mean_nm": mean,
            // What the eye makes of the light in the range: lux, the CIE 1931 colour, sRGB.
            "eye_lux": 683.0 * seen[1] / area,
            "source_lux": photometric.then(|| c.lumens / area),
            "cie_xy": (sum > 0.0).then(|| [seen[0] / sum, seen[1] / sum]),
            "colour_temperature_k": (sum > 0.0).then(|| colour_temperature(seen[0] / sum, seen[1] / sum)).flatten(),
            "srgb": (sum > 0.0).then(|| srgb(mul(seen, 1.0 / seen.iter().cloned().fold(1e-300, f64::max)))),
        })
    }
}

impl Meter {
    /// Counts a ray's stretch from `origin` along `dir` for `limit` metres; `nm` is 0 without a colour.
    pub fn count(&self, c: &mut Counted, (origin, dir, limit): (V, V, f64), [w, lm, nm]: [f64; 3]) {
        let cos = -dot(dir, self.normal);
        if cos <= 0.0 || cos < self.cos_fov {
            return;
        }
        let Some(t) = plane_cross(self.center, self.normal, origin, dir, limit) else { return };
        let local = sub(add(origin, mul(dir, t)), self.center);
        let within = match self.half {
            Some([x, y]) => dot(local, self.across).abs() <= x && dot(local, self.up).abs() <= y,
            None => dot(local, local) <= self.radius * self.radius,
        };
        if !within {
            return;
        }
        c.lumens += lm;
        if nm <= 0.0 {
            c.uncoloured += w;
            return;
        }
        // The range's upper end belongs to the last step.
        let at = (nm - self.low) * self.per_nm;
        let last = c.bins.len().saturating_sub(1);
        if at < 0.0 || at > c.bins.len() as f64 {
            c.outside += w;
        } else if let (Some(bin), Some(square)) = (c.bins.get_mut((at as usize).min(last)), c.square.get_mut((at as usize).min(last))) {
            *bin += w;
            *square += w * w;
        }
    }
}

/// The CIE 1931 colour matching functions, by the fit of Wyman, Sloan and Shirley, "Simple
/// Analytic Approximations to the CIE XYZ Color Matching Functions" (JCGT 2, 2013).
pub(super) fn cie(nm: f64) -> V {
    let lobe = |height: f64, centre: f64, below: f64, above: f64| {
        let t = (nm - centre) / if nm < centre { below } else { above };
        height * (-0.5 * t * t).exp()
    };
    [
        lobe(1.056, 599.8, 37.9, 31.0) + lobe(0.362, 442.0, 16.0, 26.7) + lobe(-0.065, 501.1, 20.4, 26.2),
        lobe(0.821, 568.8, 46.9, 40.5) + lobe(0.286, 530.9, 16.3, 31.1),
        lobe(1.217, 437.0, 11.8, 36.0) + lobe(0.681, 459.0, 26.0, 13.8),
    ]
}

/// Correlated colour temperature (McCamy), where a colour is near enough to white to have one.
fn colour_temperature(x: f64, y: f64) -> Option<f64> {
    let n = (x - 0.3320) / (0.1858 - y);
    let t = 449.0 * n.powi(3) + 3525.0 * n * n + 6823.3 * n + 5520.33;
    // Off the line of glowing bodies it means nothing: compare with the daylight curve.
    let white = -3.0 * x * x + 2.87 * x - 0.275;
    ((2000.0..=20_000.0).contains(&t) && (y - white).abs() < 0.05).then_some(t)
}

/// CIE XYZ to sRGB's 0 to 255; a colour no screen shows is washed out until one does.
pub(super) fn srgb(xyz: V) -> [u8; 3] {
    let [x, y, z] = xyz;
    let mut rgb = [3.2406 * x - 1.5372 * y - 0.4986 * z, -0.9689 * x + 1.8758 * y + 0.0415 * z, 0.0557 * x - 0.2040 * y + 1.0570 * z];
    let low = rgb.iter().cloned().fold(0.0, f64::min);
    rgb.iter_mut().for_each(|c| *c -= low);
    let high = rgb.iter().cloned().fold(1.0, f64::max);
    rgb.map(|c| {
        let c = c / high;
        let c = if c <= 0.003_130_8 { 12.92 * c } else { 1.055 * c.powf(1.0 / 2.4) - 0.055 };
        (255.0 * c.clamp(0.0, 1.0)).round() as u8
    })
}
