//! X-rays in a pixelated scintillator over photodiodes, as in a CT detector
//! (`xray_scintillator_v1`).
//!
//! A tungsten tube's spectrum (or a given one) passes filters and an object and falls straight
//! down on an array of crystal pixels parted by reflecting septa. Photons are followed one by one
//! through absorption with K fluorescence, Compton and coherent scattering; the fluorescence of
//! gadolinium, caesium or lutetium often stops in the next pixel, which is most of the X-ray
//! crosstalk. Each absorbed keV makes visible light, and a second trace inside a pixel gives how
//! much of the light made at each depth reaches the photodiode under that pixel and under its
//! neighbours. From both come the signal, the crosstalk, the energy by depth, the detective
//! quantum efficiency and, with a dose rate, the photocurrent; room light that leaks to the
//! detector (see `raytrace3d::room_light`) is put against that signal.
//!
//! The array is taken as endless, every pixel alike, so light and energy that leave the struck
//! pixel are counted by how many pixels away they land. Photons come down along z from the face
//! at z = 0; nothing under the crystal scatters back. Electrons stop where they are freed (they
//! travel some 0.02 mm). The tube model is Kramers' law with the anode's own absorption and
//! tungsten's K lines. With little anode absorption (45 degrees) its half-value layers are within
//! 4 % of measured ones from 59 to 120 kV; at a CT tube's small anode angle the simple law for how
//! deep the photons are made comes out too hard, so give the tube's measured
//! `half_value_layer_mm_al` (the anode's absorption is then fitted to it) or its `spectrum`.
use super::RunManifest;
use crate::{require, Result};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::{collections::BTreeMap, f64::consts::PI, path::Path};

mod attenuation;
use attenuation::{Material, HIGHEST_KEV, LOWEST_KEV};

pub const MAX_PHOTONS: usize = 20_000_000;
pub const MAX_LIGHT_PHOTONS: usize = 20_000_000;
pub const MAX_LAYERS: usize = 16;
const CHUNK: usize = 4096;
/// Depth bins of the light's collection and of the energy profile.
const DEPTHS: usize = 20;
/// Pixels each way from the struck one that are told apart.
const REACH: i64 = 2;
const SPAN: usize = (2 * REACH + 1) as usize;
const CELLS: usize = SPAN * SPAN;
const ELECTRON_KEV: f64 = 510.998_95;
const ELECTRON_C: f64 = 1.602_176_634e-19;
const KEV_J: f64 = 1.602_176_634e-16;
const HC: f64 = 1.986_445_857e-25;

/// A material by name, or its atoms and density.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum MaterialSpec {
    Named(String),
    Custom(CustomMaterial),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CustomMaterial {
    /// Atoms of each element in the formula, such as `{"Gd": 2, "O": 2, "S": 1}`.
    pub atoms: BTreeMap<String, f64>,
    pub density_g_per_cm3: f64,
}

/// The materials known by name: formula and density in g/cm³.
pub const MATERIALS: [(&str, &[(&str, f64)], f64); 16] = [
    ("gos", &[("Gd", 2.0), ("O", 2.0), ("S", 1.0)], 7.34),
    ("csi", &[("Cs", 1.0), ("I", 1.0)], 4.51),
    ("cdwo4", &[("Cd", 1.0), ("W", 1.0), ("O", 4.0)], 7.9),
    ("lyso", &[("Lu", 1.8), ("Y", 0.2), ("Si", 1.0), ("O", 5.0)], 7.1),
    // Titania in epoxy, half and half by weight: the white reflector between pixels.
    ("tio2_epoxy", &[("Ti", 1.0), ("O", 3.07), ("C", 4.93), ("H", 5.87)], 1.8),
    ("aluminium", &[("Al", 1.0)], 2.699),
    ("copper", &[("Cu", 1.0)], 8.96),
    ("titanium", &[("Ti", 1.0)], 4.51),
    ("tungsten", &[("W", 1.0)], 19.3),
    ("lead", &[("Pb", 1.0)], 11.35),
    ("silicon", &[("Si", 1.0)], 2.33),
    ("water", &[("H", 2.0), ("O", 1.0)], 1.0),
    ("pmma", &[("C", 5.0), ("H", 8.0), ("O", 2.0)], 1.18),
    ("polyethylene", &[("C", 1.0), ("H", 2.0)], 0.94),
    ("carbon", &[("C", 1.0)], 1.7),
    ("air", &[("N", 1.562), ("O", 0.42), ("Ar", 0.0093)], 0.001_205),
];

impl MaterialSpec {
    fn material(&self) -> Result<Material> {
        let found = match self {
            Self::Named(name) => {
                let Some((_, atoms, density)) = MATERIALS.iter().find(|m| m.0 == name) else {
                    let known: Vec<&str> = MATERIALS.iter().map(|m| m.0).collect();
                    return Err(crate::SolverError::InvalidInput(format!(
                        "no material is called {name}; use {}, or give its atoms",
                        known.join(", ")
                    )));
                };
                Material::new(atoms, *density)
            }
            Self::Custom(c) => {
                require(
                    !c.atoms.is_empty() && c.atoms.values().all(|n| n.is_finite() && *n > 0.0 && *n <= 1e4),
                    "a material needs atoms, each a count above 0",
                )?;
                require(
                    c.density_g_per_cm3.is_finite() && c.density_g_per_cm3 > 0.0 && c.density_g_per_cm3 <= 25.0,
                    "a material's density is above 0 and at most 25 g/cm³",
                )?;
                let atoms: Vec<(&str, f64)> = c.atoms.iter().map(|(s, n)| (s.as_str(), *n)).collect();
                Material::new(&atoms, c.density_g_per_cm3)
            }
        };
        found.ok_or_else(|| {
            let known: Vec<&str> = attenuation::ELEMENTS.iter().map(|e| e.symbol).collect();
            crate::SolverError::InvalidInput(format!("X-ray data covers these elements: {}", known.join(", ")))
        })
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Layer {
    pub material: MaterialSpec,
    pub thickness_mm: f64,
}

fn anode() -> f64 {
    8.0
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Beam {
    /// The tube's peak voltage, kV.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tube_kvp: Option<f64>,
    #[serde(default = "anode")]
    pub anode_angle_deg: f64,
    /// The measured half-value layer after the filters and without the object, mm of aluminium:
    /// the anode's own absorption is fitted to it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub half_value_layer_mm_al: Option<f64>,
    /// Photons per energy, `[keV, number]`, instead of a tube (before `filters`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub spectrum: Vec<[f64; 2]>,
    /// The tube's window and filters.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub filters: Vec<Layer>,
    /// What stands between the filtered tube and the detector: the patient or a phantom.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub object: Vec<Layer>,
    /// The dose rate in air at the detector with no object in the beam, mGy/s.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub air_kerma_mgy_per_s: Option<f64>,
}

fn tio2() -> MaterialSpec {
    MaterialSpec::Named("tio2_epoxy".into())
}

/// The crystal array.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Array {
    pub crystal: MaterialSpec,
    pub thickness_mm: f64,
    /// From one pixel to the next along x and y, septum included.
    pub pitch_mm: [f64; 2],
    pub septum_mm: f64,
    #[serde(default = "tio2")]
    pub septum: MaterialSpec,
}

fn wall() -> f64 {
    0.95
}
fn diode() -> f64 {
    0.7
}
fn coupling() -> f64 {
    1.5
}

/// Visible light in the crystal. Absent values are those of the named crystal.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields, default)]
pub struct Light {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub yield_per_kev: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub wavelength_nm: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub refractive_index: Option<f64>,
    /// How often the crystal's own grains turn the light, per mm (a ceramic; 0 for a clear one).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub scattering_per_mm: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub absorption_per_mm: Option<f64>,
    /// Of the light that meets a septum, the part sent back (matt white).
    #[serde(default = "wall")]
    pub septum_reflectance: f64,
    /// The part that goes through into the next pixel; the rest is absorbed.
    pub septum_transmittance: f64,
    /// Of the light that meets the cover over the face, the part sent back.
    #[serde(default = "wall")]
    pub cover_reflectance: f64,
    /// The index of the glue between crystal and photodiode.
    #[serde(default = "coupling")]
    pub coupling_index: f64,
    #[serde(default = "diode")]
    pub diode_quantum_efficiency: f64,
}

impl Default for Light {
    fn default() -> Self {
        Light {
            yield_per_kev: None,
            wavelength_nm: None,
            refractive_index: None,
            scattering_per_mm: None,
            absorption_per_mm: None,
            septum_reflectance: wall(),
            septum_transmittance: 0.0,
            cover_reflectance: wall(),
            coupling_index: coupling(),
            diode_quantum_efficiency: diode(),
        }
    }
}

/// Photons per keV, wavelength in nm, refractive index, scattering and absorption per mm.
fn crystal_light(name: &str) -> Option<[f64; 5]> {
    Some(match name {
        "gos" => [35.0, 512.0, 2.3, 10.0, 0.02],
        "csi" => [54.0, 550.0, 1.79, 0.0, 0.002],
        "cdwo4" => [20.0, 495.0, 2.25, 0.0, 0.005],
        "lyso" => [30.0, 420.0, 1.82, 0.0, 0.002],
        _ => return None,
    })
}

fn white() -> f64 {
    300.0
}
fn green() -> f64 {
    550.0
}
fn cover_pass() -> f64 {
    0.01
}

/// Room light that reaches the detector's face, to put against the X-ray signal.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StrayLight {
    /// At the detector's face: a room-light study's `mean_lux` or `peak_lux`.
    pub illuminance_lux: f64,
    #[serde(default = "white")]
    pub luminous_efficacy_lm_per_w: f64,
    #[serde(default = "green")]
    pub wavelength_nm: f64,
    /// The part of it that gets through the cover over the crystal.
    #[serde(default = "cover_pass")]
    pub cover_transmittance: f64,
}

fn photons() -> usize {
    500_000
}
fn light_photons() -> usize {
    400_000
}
fn view() -> f64 {
    0.3
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ScintillatorCase {
    pub beam: Beam,
    pub array: Array,
    #[serde(default)]
    pub light: Light,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stray_light: Option<StrayLight>,
    /// The time one reading gathers signal for, ms.
    #[serde(default = "view")]
    pub view_ms: f64,
    #[serde(default = "photons")]
    pub photons: usize,
    #[serde(default = "light_photons")]
    pub light_photons: usize,
    #[serde(default)]
    pub seed: u64,
}

// ---------------------------------------------------------------- random numbers and directions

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
    /// How far until the next event at `rate` per mm.
    fn free(&mut self, rate: f64) -> f64 {
        if rate > 0.0 {
            -(1.0 - self.next()).ln() / rate
        } else {
            f64::INFINITY
        }
    }
    fn isotropic(&mut self) -> [f64; 3] {
        let c = 1.0 - 2.0 * self.next();
        let (s, phi) = ((1.0 - c * c).max(0.0).sqrt(), 2.0 * PI * self.next());
        [s * phi.cos(), s * phi.sin(), c]
    }
}

/// `dir` turned by an angle of cosine `cos`, any way around.
fn turned(dir: [f64; 3], cos: f64, r: &mut Random) -> [f64; 3] {
    let sin = (1.0 - cos * cos).max(0.0).sqrt();
    let phi = 2.0 * PI * r.next();
    let (cp, sp) = (phi.cos(), phi.sin());
    let [x, y, z] = dir;
    let side = (1.0 - z * z).max(0.0).sqrt();
    let d = if side < 1e-9 {
        [sin * cp, sin * sp, cos * z.signum()]
    } else {
        [x * cos + sin * (x * z * cp - y * sp) / side, y * cos + sin * (y * z * cp + x * sp) / side, z * cos - sin * cp * side]
    };
    let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    d.map(|v| v / l)
}

// ---------------------------------------------------------------- the beam

/// Photons per 1 keV bin; the bin's energy is its middle.
struct Spectrum {
    kev: Vec<f64>,
    number: Vec<f64>,
}

impl Spectrum {
    fn through(&self, layers: &[(Material, f64)]) -> Spectrum {
        let number = self.kev.iter().zip(&self.number).map(|(e, n)| n * (-layers.iter().map(|(m, t)| m.at(*e).total() * t).sum::<f64>()).exp());
        Spectrum { kev: self.kev.clone(), number: number.collect() }
    }
    fn total(&self) -> f64 {
        self.number.iter().sum()
    }
    fn mean(&self) -> f64 {
        let t = self.total();
        if t > 0.0 {
            self.kev.iter().zip(&self.number).map(|(e, n)| e * n).sum::<f64>() / t
        } else {
            0.0
        }
    }
    /// Dose in air per photon per mm², mGy mm².
    fn kerma(&self, air: &Material) -> f64 {
        let per_mm: f64 = self
            .kev
            .iter()
            .zip(&self.number)
            .map(|(e, n)| {
                let c = air.at(*e);
                n * e * (c.absorption + c.incoherent * compton_share(*e))
            })
            .sum();
        // keV/mm³ over 1.205e-9 kg/mm³ of air, in mGy.
        per_mm * KEV_J / 1.205e-9 * 1e3
    }
    /// The aluminium that halves the dose in air, mm.
    fn half_value(&self, air: &Material, aluminium: &Material) -> f64 {
        let whole = self.kerma(air);
        let (mut low, mut high) = (0.0, 200.0);
        for _ in 0..60 {
            let mid = 0.5 * (low + high);
            if self.through(&[(aluminium.clone(), mid)]).kerma(air) > 0.5 * whole {
                low = mid;
            } else {
                high = mid;
            }
        }
        0.5 * (low + high)
    }
}

/// The mean part of a photon's energy a Compton electron takes (Klein and Nishina).
fn compton_share(kev: f64) -> f64 {
    let a = kev / ELECTRON_KEV;
    let (mut sum, mut lost) = (0.0, 0.0);
    for i in 0..200 {
        let c = -1.0 + (i as f64 + 0.5) / 100.0;
        let p = 1.0 / (1.0 + a * (1.0 - c));
        let s = p * p * (p + 1.0 / p - 1.0 + c * c);
        sum += s;
        lost += s * (1.0 - p);
    }
    lost / sum
}

/// Photons per electron in each keV from a tungsten anode at `kvp` kV: Kramers' law over the
/// electron's slowing down (Thomson and Whiddington's law), what the anode itself absorbs on the
/// way out, with the depths taken `depth` times that law's, and the K lines.
fn tube(kvp: f64, angle_deg: f64, depth: f64, tungsten: &Material) -> Spectrum {
    let kev: Vec<f64> = (0..).map(|i| LOWEST_KEV + 0.5 + i as f64).take_while(|e| *e < kvp).collect();
    let cot = depth / angle_deg.to_radians().tan();
    // dT²/ds in keV² per mm of tungsten (about 0.8e6 keV² cm²/g).
    let slowing = 0.8e6 * 19.3 / 10.0;
    const SLICES: usize = 40;
    let leaving = |t: f64, mu: f64| (-mu * (kvp * kvp - t * t) / slowing * cot).exp();
    let mut number: Vec<f64> = kev
        .iter()
        .map(|&e| {
            let mu = tungsten.at(e).total();
            let mean = (0..SLICES).map(|i| leaving(e + (kvp - e) * (i as f64 + 0.5) / SLICES as f64, mu)).sum::<f64>() / SLICES as f64;
            2.2e-6 * 74.0 * (kvp - e) / e * mean
        })
        .collect();
    if let Some(k) = tungsten.parts.first().and_then(|(e, _)| e.k.as_ref()) {
        if kvp > k.edge_kev {
            let made = 2.7e-3 * (kvp / k.edge_kev - 1.0).powf(1.67);
            let all: f64 = k.lines.iter().map(|l| l.1).sum();
            for (line, share) in k.lines {
                let mu = tungsten.at(line).total();
                let mean =
                    (0..SLICES).map(|i| leaving(k.edge_kev + (kvp - k.edge_kev) * (i as f64 + 0.5) / SLICES as f64, mu)).sum::<f64>() / SLICES as f64;
                if let Some(bin) = number.get_mut((line - LOWEST_KEV) as usize) {
                    *bin += made * share / all * mean;
                }
            }
        }
    }
    Spectrum { kev, number }
}

// ---------------------------------------------------------------- X-rays in the array

struct Grid {
    pitch: [f64; 2],
    /// Half the crystal's width in a cell.
    half: [f64; 2],
    thickness: f64,
}

impl Grid {
    /// The pixel `at` is over and whether it is in crystal (not septum).
    fn pixel(&self, at: [f64; 3]) -> ([i64; 2], bool) {
        let mut pixel = [0; 2];
        let mut crystal = true;
        for k in 0..2 {
            let n = (at[k] / self.pitch[k]).round();
            pixel[k] = n as i64;
            crystal &= (at[k] - n * self.pitch[k]).abs() <= self.half[k];
        }
        (pixel, crystal)
    }
    fn depth_bin(&self, z: f64) -> usize {
        ((z / self.thickness * DEPTHS as f64).max(0.0) as usize).min(DEPTHS - 1)
    }
}

/// The index in a `CELLS` map of a pixel offset, or None beyond `REACH`.
fn offset_cell(d: [i64; 2]) -> Option<usize> {
    (d[0].abs() <= REACH && d[1].abs() <= REACH).then(|| ((d[1] + REACH) * (2 * REACH + 1) + d[0] + REACH) as usize)
}

/// Coefficients per whole keV, looked up with interpolation.
struct Table {
    absorption: Vec<f64>,
    total: Vec<f64>,
    incoherent: Vec<f64>,
}

struct Deposit {
    pixel: [i64; 2],
    depth: usize,
    kev: f64,
}

#[derive(Clone)]
struct XTally {
    /// Energy in crystal by pixel offset, and beyond the map.
    energy: Vec<f64>,
    beyond: f64,
    septa: f64,
    back: f64,
    through: f64,
    depth: Vec<f64>,
    /// Photons that interacted at all; with fluorescence that left the pixel it was made in.
    stopped: u64,
    fluorescent: u64,
    /// Electrons by pixel offset of the diode, last those beyond the map; the sum a photon makes, and its square.
    electrons: Vec<f64>,
    first: f64,
    second: f64,
    /// Square of a photon's electrons pixel by pixel, for the noise of one pixel.
    pixel_second: f64,
    incident_kev: f64,
}

impl XTally {
    fn new() -> Self {
        XTally {
            energy: vec![0.0; CELLS],
            beyond: 0.0,
            septa: 0.0,
            back: 0.0,
            through: 0.0,
            depth: vec![0.0; DEPTHS],
            stopped: 0,
            fluorescent: 0,
            electrons: vec![0.0; CELLS + 1],
            first: 0.0,
            second: 0.0,
            pixel_second: 0.0,
            incident_kev: 0.0,
        }
    }
    fn merge(&mut self, o: &XTally) {
        let sum = |a: &mut [f64], b: &[f64]| a.iter_mut().zip(b).for_each(|(x, y)| *x += y);
        sum(&mut self.energy, &o.energy);
        sum(&mut self.depth, &o.depth);
        sum(&mut self.electrons, &o.electrons);
        self.beyond += o.beyond;
        self.septa += o.septa;
        self.back += o.back;
        self.through += o.through;
        self.stopped += o.stopped;
        self.fluorescent += o.fluorescent;
        self.first += o.first;
        self.second += o.second;
        self.pixel_second += o.pixel_second;
        self.incident_kev += o.incident_kev;
    }
}

struct Transport<'a> {
    grid: &'a Grid,
    crystal: &'a Material,
    septum: &'a Material,
    tables: [Table; 2],
    /// The spectrum's running sum, for drawing energies.
    running: Vec<f64>,
    kev: &'a [f64],
    /// The light's way from each depth to the diodes, by pixel offset and last those beyond the
    /// map, per photon made.
    collect: &'a [Vec<f64>],
    /// Electrons per keV before collection.
    electrons_per_kev: f64,
}

fn table(m: &Material) -> Table {
    let mut t = Table { absorption: Vec::new(), total: Vec::new(), incoherent: Vec::new() };
    for i in 0..=HIGHEST_KEV as usize * 4 {
        let c = m.at(i as f64 / 4.0);
        t.absorption.push(c.absorption);
        t.total.push(c.total());
        t.incoherent.push(c.incoherent);
    }
    t
}

impl Transport<'_> {
    fn photon(&self, r: &mut Random, t: &mut XTally, deposits: &mut Vec<Deposit>) {
        deposits.clear();
        let pick = r.next() * self.running.last().copied().unwrap_or(0.0);
        let bin = self.running.partition_point(|s| *s < pick).min(self.kev.len() - 1);
        let e0 = self.kev[bin];
        t.incident_kev += e0;
        let mut at = [(r.next() - 0.5) * self.grid.pitch[0], (r.next() - 0.5) * self.grid.pitch[1], 0.0];
        let (home, _) = self.grid.pixel(at);
        let mut dir = [0.0, 0.0, 1.0];
        let mut kev = e0;
        let mut met = false;
        // A line photon's own pixel, to tell when it gets away.
        let mut born: Option<[i64; 2]> = None;
        loop {
            // Crystal and septum both count at the larger rate; events a place does not have are
            // passed over.
            let i = ((kev * 4.0).round() as usize).min(self.tables[0].total.len() - 1);
            let most = self.tables[0].total[i].max(self.tables[1].total[i]);
            let step = r.free(most);
            at = [at[0] + dir[0] * step, at[1] + dir[1] * step, at[2] + dir[2] * step];
            if !(at[2] >= 0.0) {
                t.back += kev;
                break;
            }
            if at[2] > self.grid.thickness {
                t.through += kev;
                break;
            }
            let (pixel, in_crystal) = self.grid.pixel(at);
            let (table, material) = if in_crystal { (&self.tables[0], self.crystal) } else { (&self.tables[1], self.septum) };
            let which = r.next() * most;
            if which >= table.total[i] {
                continue;
            }
            met = true;
            let mut deposit = |kev: f64| {
                if in_crystal {
                    deposits.push(Deposit { pixel: [pixel[0] - home[0], pixel[1] - home[1]], depth: self.grid.depth_bin(at[2]), kev });
                } else {
                    t.septa += kev;
                }
            };
            if which < table.absorption[i] {
                if born.is_some_and(|b| b != pixel) {
                    t.fluorescent += 1;
                }
                // Which element took it, and whether its K shell glows.
                let mut left = r.next() * material.parts.iter().map(|(e, n)| n * e.absorption(kev)).sum::<f64>();
                let mut line = None;
                for (element, n) in &material.parts {
                    left -= n * element.absorption(kev);
                    if left <= 0.0 {
                        if let Some(k) = element.k.as_ref().filter(|k| kev > k.edge_kev) {
                            if r.next() < k.share {
                                let mut u = r.next();
                                for (energy, share) in k.lines {
                                    u -= share;
                                    if u < 0.0 {
                                        line = Some(energy);
                                        break;
                                    }
                                }
                            }
                        }
                        break;
                    }
                }
                match line.filter(|l| *l >= LOWEST_KEV && *l < kev) {
                    Some(l) => {
                        deposit(kev - l);
                        kev = l;
                        dir = r.isotropic();
                        born = Some(pixel);
                    }
                    None => {
                        deposit(kev);
                        break;
                    }
                }
            } else if which < table.absorption[i] + table.incoherent[i] {
                // Klein and Nishina's distribution by rejection.
                let a = kev / ELECTRON_KEV;
                let (cos, kept) = loop {
                    let c = 1.0 - 2.0 * r.next();
                    let p = 1.0 / (1.0 + a * (1.0 - c));
                    if 2.0 * r.next() <= p * p * (p + 1.0 / p - 1.0 + c * c) {
                        break (c, p);
                    }
                };
                deposit(kev * (1.0 - kept));
                kev *= kept;
                dir = turned(dir, cos, r);
                if kev < LOWEST_KEV {
                    deposit(kev);
                    break;
                }
            } else {
                // Coherent: Thomson's distribution times the form factor of a screened atom,
                // (1 + (x / x0)²)^-1 with x0 = Z^(1/3) / 5.89 per ångström.
                let z = {
                    let (top, bottom) = material
                        .parts
                        .iter()
                        .map(|(e, n)| (n * e.coherent(kev) * e.z, n * e.coherent(kev)))
                        .fold((0.0, 0.0), |a, b| (a.0 + b.0, a.1 + b.1));
                    top / bottom.max(f64::MIN_POSITIVE)
                };
                let a = (z.cbrt() / 5.89).powi(2);
                let most = (kev / 12.398).powi(2);
                let cos = loop {
                    let u = r.next() * most / (most + a);
                    let x2 = a * u / (1.0 - u);
                    let c = 1.0 - 2.0 * (x2 / most).min(1.0);
                    if 2.0 * r.next() <= 1.0 + c * c {
                        break c;
                    }
                };
                dir = turned(dir, cos, r);
            }
        }
        t.stopped += u64::from(met);
        // The light of all it left, pixel by pixel.
        let mut made = [0.0; CELLS + 1];
        for d in deposits.iter() {
            t.depth[d.depth] += d.kev;
            match offset_cell(d.pixel) {
                Some(cell) => t.energy[cell] += d.kev,
                None => t.beyond += d.kev,
            }
            for (cell, share) in self.collect[d.depth].iter().enumerate().filter(|(_, s)| **s > 0.0) {
                let (dx, dy) = ((cell % SPAN) as i64 - REACH, (cell / SPAN) as i64 - REACH);
                let c = if cell < CELLS { offset_cell([d.pixel[0] + dx, d.pixel[1] + dy]) } else { None };
                made[c.unwrap_or(CELLS)] += d.kev * self.electrons_per_kev * share;
            }
        }
        let sum: f64 = made.iter().sum();
        t.first += sum;
        t.second += sum * sum;
        for (total, m) in t.electrons.iter_mut().zip(made) {
            *total += m;
            t.pixel_second += m * m;
        }
    }
}

// ---------------------------------------------------------------- light in a pixel

struct Optics {
    index: f64,
    scattering: f64,
    absorption: f64,
    septum_reflectance: f64,
    septum_transmittance: f64,
    cover_reflectance: f64,
    coupling: f64,
}

/// Where a light photon started at depth `z` of pixel (0, 0) ends: the offset of the diode that
/// takes it, or None when it is lost.
fn light_photon(grid: &Grid, o: &Optics, z: f64, r: &mut Random) -> Option<[i64; 2]> {
    // Position about the middle of the pixel it is in.
    let mut at = [(2.0 * r.next() - 1.0) * grid.half[0], (2.0 * r.next() - 1.0) * grid.half[1], z];
    let mut pixel = [0i64; 2];
    let mut dir = r.isotropic();
    let matt = |normal_axis: usize, sign: f64, r: &mut Random| {
        // Cosine law about the inward normal.
        let c = r.next().sqrt();
        let (s, phi) = ((1.0 - c * c).max(0.0).sqrt(), 2.0 * PI * r.next());
        let mut d = [0.0; 3];
        d[normal_axis] = sign * c;
        d[(normal_axis + 1) % 3] = s * phi.cos();
        d[(normal_axis + 2) % 3] = s * phi.sin();
        d
    };
    for _ in 0..100_000 {
        // The nearest of the six faces.
        let (mut far, mut face) = (f64::INFINITY, 0);
        for k in 0..3 {
            let (low, high) = if k < 2 { (-grid.half[k], grid.half[k]) } else { (0.0, grid.thickness) };
            let t = if dir[k] > 1e-12 {
                (high - at[k]) / dir[k]
            } else if dir[k] < -1e-12 {
                (low - at[k]) / dir[k]
            } else {
                f64::INFINITY
            };
            if t < far {
                (far, face) = (t.max(0.0), k);
            }
        }
        let turn = r.free(o.scattering);
        let step = turn.min(far);
        if r.free(o.absorption) < step {
            return None;
        }
        for k in 0..3 {
            at[k] += dir[k] * step;
        }
        if turn < far {
            dir = r.isotropic();
            continue;
        }
        let outward = dir[face].signum();
        if face < 2 {
            at[face] = outward * grid.half[face];
            let u = r.next();
            if u < o.septum_reflectance {
                dir = matt(face, -outward, r);
            } else if u < o.septum_reflectance + o.septum_transmittance {
                pixel[face] += outward as i64;
                at[face] = -at[face];
                dir = matt(face, outward, r);
            } else {
                return None;
            }
        } else if outward < 0.0 {
            at[2] = 0.0;
            if r.next() >= o.cover_reflectance {
                return None;
            }
            dir = matt(2, 1.0, r);
        } else {
            at[2] = grid.thickness;
            // Fresnel's law into the glue; what passes is the diode's.
            let cos_i = dir[2];
            let eta = o.index / o.coupling;
            let sin_t2 = eta * eta * (1.0 - cos_i * cos_i);
            let reflect = if sin_t2 >= 1.0 {
                1.0
            } else {
                let cos_t = (1.0 - sin_t2).sqrt();
                let rs = (o.index * cos_i - o.coupling * cos_t) / (o.index * cos_i + o.coupling * cos_t);
                let rp = (o.index * cos_t - o.coupling * cos_i) / (o.index * cos_t + o.coupling * cos_i);
                0.5 * (rs * rs + rp * rp)
            };
            if r.next() >= reflect {
                return Some(pixel);
            }
            dir[2] = -dir[2];
        }
    }
    None
}

/// For each depth, the part of the light that each diode takes, by pixel offset and last all
/// those beyond the map.
fn collection(grid: &Grid, optics: &Optics, photons: usize, seed: u64) -> Vec<Vec<f64>> {
    let each = photons.div_ceil(DEPTHS).max(1);
    let one = |depth: usize| -> Vec<f64> {
        let mut found = vec![0.0; CELLS + 1];
        let mut r = Random::new(seed ^ 0x11_6847, depth as u64, 1);
        for _ in 0..each {
            let z = (depth as f64 + r.next()) / DEPTHS as f64 * grid.thickness;
            if let Some(pixel) = light_photon(grid, optics, z, &mut r) {
                found[offset_cell(pixel).unwrap_or(CELLS)] += 1.0 / each as f64;
            }
        }
        found
    };
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        (0..DEPTHS).into_par_iter().map(one).collect()
    }
    #[cfg(not(feature = "parallel"))]
    {
        (0..DEPTHS).map(one).collect()
    }
}

// ---------------------------------------------------------------- the run

impl ScintillatorCase {
    fn check(&self) -> Result<()> {
        let within = |v: f64, low: f64, high: f64| v.is_finite() && v >= low && v <= high;
        let above = |v: f64, high: f64| v.is_finite() && v > 0.0 && v <= high;
        let b = &self.beam;
        require(b.tube_kvp.is_some() != !b.spectrum.is_empty(), "beam: give tube_kvp or spectrum, one of them")?;
        if let Some(kvp) = b.tube_kvp {
            require(within(kvp, 30.0, HIGHEST_KEV), format!("beam: the tube voltage is from 30 to {HIGHEST_KEV} kV"))?;
        }
        require(within(b.anode_angle_deg, 2.0, 45.0), "beam: the anode angle is from 2 to 45 degrees")?;
        if let Some(h) = b.half_value_layer_mm_al {
            require(b.tube_kvp.is_some() && above(h, 100.0), "beam: a half-value layer is above 0 and at most 100 mm, and goes with tube_kvp")?;
        }
        require(b.spectrum.len() <= 1000, "beam: at most 1000 spectrum points")?;
        for [e, n] in &b.spectrum {
            require(
                within(*e, LOWEST_KEV, HIGHEST_KEV) && within(*n, 0.0, 1e30),
                format!("beam: spectrum energies are from {LOWEST_KEV} to {HIGHEST_KEV} keV, with numbers of 0 or more"),
            )?;
        }
        require(b.spectrum.is_empty() || b.spectrum.iter().any(|p| p[1] > 0.0), "beam: the spectrum has no photons")?;
        require(
            b.filters.len() <= MAX_LAYERS && b.object.len() <= MAX_LAYERS,
            format!("beam: at most {MAX_LAYERS} filters and as many object layers"),
        )?;
        for l in b.filters.iter().chain(&b.object) {
            require(within(l.thickness_mm, 0.0, 10_000.0), "beam: a layer's thickness is from 0 to 10000 mm")?;
        }
        if let Some(k) = b.air_kerma_mgy_per_s {
            require(above(k, 1e6), "beam: the dose rate is above 0 and at most 1e6 mGy/s")?;
        }
        let a = &self.array;
        require(above(a.thickness_mm, 100.0), "array: the crystal's thickness is above 0 and at most 100 mm")?;
        require(a.pitch_mm.iter().all(|p| above(*p, 100.0)), "array: the pitch is above 0 and at most 100 mm")?;
        require(
            a.septum_mm.is_finite() && a.septum_mm >= 0.0 && a.pitch_mm.iter().all(|p| a.septum_mm < 0.9 * p),
            "array: the septum is thinner than the pitch",
        )?;
        let l = &self.light;
        for (value, what) in [
            (l.septum_reflectance, "septum_reflectance"),
            (l.septum_transmittance, "septum_transmittance"),
            (l.cover_reflectance, "cover_reflectance"),
            (l.diode_quantum_efficiency, "diode_quantum_efficiency"),
        ] {
            require(within(value, 0.0, 1.0), format!("light: {what} is from 0 to 1"))?;
        }
        require(l.septum_reflectance + l.septum_transmittance <= 1.0 + 1e-12, "light: a septum cannot reflect and pass more than all of the light")?;
        require(within(l.coupling_index, 1.0, 4.0), "light: the coupling index is from 1 to 4")?;
        for (value, low, high, what) in [
            (l.yield_per_kev, 0.0, 1000.0, "yield_per_kev is from 0 to 1000"),
            (l.wavelength_nm, 200.0, 2000.0, "wavelength_nm is from 200 to 2000"),
            (l.refractive_index, 1.0, 4.0, "refractive_index is from 1 to 4"),
            (l.scattering_per_mm, 0.0, 1000.0, "scattering_per_mm is from 0 to 1000"),
            (l.absorption_per_mm, 0.0, 1000.0, "absorption_per_mm is from 0 to 1000"),
        ] {
            require(value.map_or(true, |v| within(v, low, high)), format!("light: {what}"))?;
        }
        if let Some(s) = &self.stray_light {
            require(within(s.illuminance_lux, 0.0, 1e6), "stray_light: the illuminance is from 0 to 1e6 lux")?;
            require(above(s.luminous_efficacy_lm_per_w, 683.0), "stray_light: the efficacy is above 0 and at most 683 lm/W")?;
            require(within(s.wavelength_nm, 200.0, 2000.0), "stray_light: the wavelength is from 200 to 2000 nm")?;
            require(within(s.cover_transmittance, 0.0, 1.0), "stray_light: the cover passes from 0 to 1 of the light")?;
        }
        require(above(self.view_ms, 1e6), "the reading time is above 0 and at most 1e6 ms")?;
        require((1..=MAX_PHOTONS).contains(&self.photons), format!("1 to {MAX_PHOTONS} X-ray photons"))?;
        require((1..=MAX_LIGHT_PHOTONS).contains(&self.light_photons), format!("1 to {MAX_LIGHT_PHOTONS} light photons"))
    }

    pub(crate) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        self.check()?;
        let mut notes: Vec<String> = Vec::new();
        let crystal = self.array.crystal.material()?;
        let septum = self.array.septum.material()?;
        let named = |n: &str| MaterialSpec::Named(n.into()).material();
        let (air, aluminium, tungsten) = (named("air")?, named("aluminium")?, named("tungsten")?);
        let layers = |l: &[Layer]| -> Result<Vec<(Material, f64)>> { l.iter().map(|l| Ok((l.material.material()?, l.thickness_mm))).collect() };
        let defaults = match &self.array.crystal {
            MaterialSpec::Named(n) => crystal_light(n),
            MaterialSpec::Custom(_) => None,
        };
        let l = &self.light;
        let given = [l.yield_per_kev, l.wavelength_nm, l.refractive_index, l.scattering_per_mm, l.absorption_per_mm];
        let mut light = [0.0; 5];
        for (k, what) in ["yield_per_kev", "wavelength_nm", "refractive_index", "scattering_per_mm", "absorption_per_mm"].iter().enumerate() {
            light[k] = given[k]
                .or(defaults.map(|d| d[k]))
                .ok_or_else(|| crate::SolverError::InvalidInput(format!("light: give {what}; it is known for gos, csi, cdwo4 and lyso only")))?;
        }
        let [yield_per_kev, wavelength, index, scattering, absorption] = light;

        // The beam: at the tube, after its filters, after the object.
        let filters = layers(&self.beam.filters)?;
        let open = match self.beam.tube_kvp {
            Some(kvp) => {
                let made = |depth: f64| tube(kvp, self.beam.anode_angle_deg, depth, &tungsten).through(&filters);
                let depth = match self.beam.half_value_layer_mm_al {
                    Some(wanted) => {
                        let (mut low, mut high) = (0.0, 8.0);
                        let (softest, hardest) = (made(low).half_value(&air, &aluminium), made(high).half_value(&air, &aluminium));
                        require(
                            (softest..=hardest).contains(&wanted),
                            format!(
                                "beam: with these filters a {kvp} kV tube's half-value layer is from {softest:.2} to {hardest:.2} mm of aluminium"
                            ),
                        )?;
                        for _ in 0..40 {
                            let mid = 0.5 * (low + high);
                            if made(mid).half_value(&air, &aluminium) < wanted {
                                low = mid;
                            } else {
                                high = mid;
                            }
                        }
                        0.5 * (low + high)
                    }
                    None => {
                        if self.beam.anode_angle_deg < 30.0 {
                            notes.push("the tube's spectrum at a small anode angle is estimated and somewhat too hard: give its measured half_value_layer_mm_al".into());
                        }
                        1.0
                    }
                };
                made(depth)
            }
            None => {
                let mut points = self.beam.spectrum.clone();
                points.sort_by(|a, b| a[0].total_cmp(&b[0]));
                Spectrum { kev: points.iter().map(|p| p[0]).collect(), number: points.iter().map(|p| p[1]).collect() }.through(&filters)
            }
        };
        let behind = open.through(&layers(&self.beam.object)?);
        require(behind.total() > 0.0 && behind.total().is_finite(), "no photon gets through the filters and the object")?;
        let passed = behind.total() / open.total();

        let grid = Grid {
            pitch: self.array.pitch_mm,
            half: self.array.pitch_mm.map(|p| 0.5 * (p - self.array.septum_mm)),
            thickness: self.array.thickness_mm,
        };
        let optics = Optics {
            index,
            scattering,
            absorption,
            septum_reflectance: l.septum_reflectance,
            septum_transmittance: l.septum_transmittance,
            cover_reflectance: l.cover_reflectance,
            coupling: l.coupling_index,
        };
        let collect = collection(&grid, &optics, self.light_photons, self.seed);
        let mut sum = 0.0;
        let running: Vec<f64> = behind
            .number
            .iter()
            .map(|n| {
                sum += n;
                sum
            })
            .collect();
        let transport = Transport {
            grid: &grid,
            crystal: &crystal,
            septum: &septum,
            tables: [table(&crystal), table(&septum)],
            running,
            kev: &behind.kev,
            collect: &collect,
            electrons_per_kev: yield_per_kev * l.diode_quantum_efficiency,
        };
        let chunk = |c: usize| -> XTally {
            let mut t = XTally::new();
            let mut r = Random::new(self.seed, 0x58_5241, c as u64);
            let mut deposits = Vec::new();
            for _ in 0..CHUNK.min(self.photons - c * CHUNK) {
                transport.photon(&mut r, &mut t, &mut deposits);
            }
            t
        };
        let chunks: Vec<usize> = (0..self.photons.div_ceil(CHUNK)).collect();
        let mut t = XTally::new();
        for batch in chunks.chunks(64) {
            #[cfg(feature = "parallel")]
            let parts: Vec<XTally> = {
                use rayon::prelude::*;
                batch.par_iter().map(|&c| chunk(c)).collect()
            };
            #[cfg(not(feature = "parallel"))]
            let parts: Vec<XTally> = batch.iter().map(|&c| chunk(c)).collect();
            parts.iter().for_each(|p| t.merge(p));
        }

        let n = self.photons as f64;
        let centre = CELLS / 2;
        let share = |v: &[f64], total: f64| -> Vec<Vec<f64>> {
            v.chunks(SPAN).map(|row| row.iter().map(|e| if total > 0.0 { e / total } else { 0.0 }).collect()).collect()
        };
        let in_crystal: f64 = t.energy.iter().sum::<f64>() + t.beyond;
        let accounted = in_crystal + t.septa + t.back + t.through;
        let electrons: f64 = t.electrons.iter().sum();
        // Every pixel alike and evenly lit: what one pixel gives off to the others comes back
        // from them, so a pixel's signal per photon on its cell is the sum over all offsets.
        let per_photon = t.first / n;
        let area = grid.pitch[0] * grid.pitch[1];
        let dqe = if t.second > 0.0 { t.first * t.first / n / (t.second + t.first) } else { 0.0 };
        let collected: Vec<f64> = collect.iter().map(|c| c.iter().sum()).collect();
        let mean_collected = {
            let total: f64 = t.depth.iter().sum();
            if total > 0.0 {
                collected.iter().zip(&t.depth).map(|(c, e)| c * e).sum::<f64>() / total
            } else {
                0.0
            }
        };
        if in_crystal > 0.0 && (t.beyond / in_crystal) > 0.01 {
            notes.push(format!(
                "{:.1}% of the energy lands more than {REACH} pixels away and is left out of the crosstalk maps",
                100.0 * t.beyond / in_crystal
            ));
        }

        // Rates: photons from the dose in air of the open beam, thinned by the object.
        let signal = self.beam.air_kerma_mgy_per_s.map(|dose| {
            let fluence = dose / (open.kerma(&air) / open.total());
            let photons = fluence * passed * area;
            let rate = photons * per_photon;
            let view = self.view_ms * 1e-3;
            // One pixel's noise: the spread of what each photon leaves in it, and the electrons' own.
            let variance = photons * view * t.pixel_second / n + rate * view;
            (photons, rate, rate * view, variance.sqrt(), dose, fluence)
        });
        let signal_report = signal.map(|(photons, rate, electrons, noise, dose, fluence)| {
            json!({
                "air_kerma_without_object_mgy_per_s": dose,
                "photons_per_mm2_s_without_object": fluence,
                "photons_per_pixel_s": photons,
                "electrons_per_pixel_s": rate,
                "current_na": rate * ELECTRON_C * 1e9,
                "electrons_per_view": electrons,
                "noise_electrons_per_view": noise,
                "signal_to_noise": if noise > 0.0 { electrons / noise } else { 0.0 },
            })
        });
        let stray = self.stray_light.as_ref().map(|s| {
            let photons = s.illuminance_lux / s.luminous_efficacy_lm_per_w * s.wavelength_nm * 1e-9 / HC * 1e-6;
            let open_area = 4.0 * grid.half[0] * grid.half[1];
            // It enters at the face and is collected like light made in the top layer.
            let rate = photons * open_area * s.cover_transmittance * collected[0] * l.diode_quantum_efficiency;
            let view = rate * self.view_ms * 1e-3;
            json!({
                "illuminance_lux": s.illuminance_lux,
                "photons_per_mm2_s": photons,
                "electrons_per_pixel_s": rate,
                "current_na": rate * ELECTRON_C * 1e9,
                "electrons_per_view": view,
                "over_xray_signal": signal.map(|x| if x.1 > 0.0 { rate / x.1 } else { 0.0 }),
                // Its steady part can be subtracted as an offset; its noise and flicker cannot.
                "shot_noise_over_xray_noise": signal.map(|x| if x.3 > 0.0 { view.sqrt() / x.3 } else { 0.0 }),
                // The illuminance whose signal is a thousandth of the X-rays'.
                "lux_for_a_thousandth_of_the_signal": signal.filter(|_| rate > 0.0).map(|x| s.illuminance_lux * 1e-3 * x.1 / rate),
            })
        });
        if self.stray_light.is_some() && signal.is_none() {
            notes.push("give beam.air_kerma_mgy_per_s to put the stray light against the X-ray signal".into());
        }
        notes.push(format!("{} X-ray photons; a share p of them is known to about sqrt(p (1 - p) / {})", self.photons, self.photons));
        let bin = grid.thickness / DEPTHS as f64;
        let depth: Vec<[f64; 2]> = t.depth.iter().enumerate().map(|(i, e)| [(i as f64 + 0.5) * bin, e / n / bin]).collect();
        let curve =
            |s: &Spectrum| -> Vec<[f64; 2]> { s.kev.iter().zip(&s.number).map(|(e, v)| [*e, v / s.total().max(f64::MIN_POSITIVE)]).collect() };
        let interacting = t.stopped as f64 / n;
        let absorbed = in_crystal / t.incident_kev;
        let xray_spill = 1.0 - t.energy[centre] / in_crystal.max(f64::MIN_POSITIVE);
        let spill = 1.0 - t.electrons[centre] / electrons.max(f64::MIN_POSITIVE);
        let report = json!({
            "beam": {
                "mean_kev_without_object": open.mean(),
                "mean_kev_at_detector": behind.mean(),
                "half_value_layer_mm_al": open.half_value(&air, &aluminium),
                "object_transmission": passed,
                // Photons per keV bin, adding up to one.
                "spectrum_without_object": curve(&open),
                "spectrum_at_detector": curve(&behind),
            },
            "xray": {
                "interacting_fraction": interacting,
                "energy_absorbed_in_crystal": absorbed,
                "energy_absorbed_in_septa": t.septa / t.incident_kev,
                "energy_through": t.through / t.incident_kev,
                "energy_back_out": t.back / t.incident_kev,
                "kev_absorbed_per_photon": in_crystal / n,
                "fluorescence_to_other_pixels": t.fluorescent as f64 / n,
                "crosstalk": xray_spill,
                // Rows along y, columns along x, the struck pixel in the middle.
                "energy_by_pixel": share(&t.energy, in_crystal),
                // [mm from the face, keV per mm per photon]
                "energy_by_depth": depth,
            },
            "light": {
                "yield_per_kev": yield_per_kev,
                "wavelength_nm": wavelength,
                "refractive_index": index,
                "scattering_per_mm": scattering,
                "absorption_per_mm": absorption,
                "collected_mean": mean_collected,
                // [mm from the face, part of the light that reaches a diode]
                "collected_by_depth": collected.iter().enumerate().map(|(i, c)| [(i as f64 + 0.5) * bin, *c]).collect::<Vec<_>>(),
                "electrons_per_absorbed_kev": if in_crystal > 0.0 { electrons / in_crystal } else { 0.0 },
            },
            "detector": {
                "electrons_per_photon": per_photon,
                "crosstalk": spill,
                "signal_by_pixel": share(&t.electrons[..CELLS], electrons),
                "detective_quantum_efficiency": dqe,
            },
            "signal": signal_report,
            "stray_light": stray,
            "balance_error": (accounted - t.incident_kev).abs() / t.incident_kev,
            "notes": notes,
        });
        super::domains::json(out, m, "scintillator_report.json", &report)?;
        super::domains::metric(m, "interacting_fraction", interacting);
        super::domains::metric(m, "energy_absorbed_in_crystal", absorbed);
        super::domains::metric(m, "crosstalk", spill);
        super::domains::metric(m, "detective_quantum_efficiency", dqe);
        if let Some(x) = signal {
            super::domains::metric(m, "current_na", x.1 * ELECTRON_C * 1e9);
        }
        Ok(())
    }
}
