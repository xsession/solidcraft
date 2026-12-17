//! Corrosion of plated metal surfaces and of the electrical contact between two of them
//! (`contact_corrosion_v1`): connectors, slip rings with their brushes, coated terminals.
//!
//! The air comes in periods (say a humid summer and a dry winter) that repeat in turn: its
//! temperature, humidity and gases. A surface warmer than the air is drier than it, one colder is
//! wetter, down to dew, so each surface's own humidity counts.
//!
//! Rates:
//! - silver and copper indoors: the film's growth measured each month in heritage buildings and
//!   fitted by linear regression to H2S, NO2, SO2, HCl, O3, humidity and temperature (Thickett,
//!   Chishol and Lankester, "Development of damage functions for copper, silver and enamels on
//!   copper", Climate for Collections, Munich 2012);
//! - steel, zinc, copper and aluminium outdoors: the first-year loss by the dose-response
//!   functions of ISO 9223:2012 (SO2, salt, humidity, temperature) and its slowing, `D = r t^b`,
//!   by ISO 9224. Steel, zinc and aluminium use them indoors too, silver its indoor rate outdoors;
//! - tin, nickel, palladium and gold: no rate but one given (`other_vapours`); tin, nickel and
//!   aluminium always carry a thin oxide.
//!
//! A coating is used up by its own corrosion and by sliding wear, and then bares the layer below.
//! Its pores let the air reach the layer below sooner; what forms there creeps out over the
//! coating as a disc around each pore. Sliding wipes the film off, a parked contact lets it grow.
//!
//! The contact is one round spot (Holm): its size follows from the force and the softer metal's
//! hardness. The film's thickness and the pores' discs leave a part of it metallic; the rest
//! conducts through the film, which a high enough voltage breaks through.
use super::RunManifest;
use crate::{require, Result};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::{collections::BTreeMap, f64::consts::PI, path::Path};

pub const MAX_SURFACES: usize = 16;
pub const MAX_PERIODS: usize = 64;
pub const MAX_LAYERS: usize = 6;
pub const MAX_YEARS: f64 = 50.0;
const YEAR: f64 = 365.25;
/// Voltage a contact falls to once its film is broken through (about the metal's melting voltage).
const BROKEN_THROUGH_V: f64 = 0.4;
/// A contact's own heating is followed up to this rise.
const MAX_HEATING_K: f64 = 200.0;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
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

struct Properties {
    resistivity_ohm_m: f64,
    hardness_pa: f64,
    /// Thickness of metal used up per thickness of film formed.
    metal_per_film: f64,
    /// The oxide it always carries, m.
    native_m: f64,
    /// Anodic index, V below gold.
    anodic_v: f64,
}

impl Metal {
    /// Handbook resistivities; hardness of contact finishes (hard gold, soft tin); the film's
    /// volume from the densities of Ag2S, Cu2S, Fe2O3, ZnO, Al2O3, SnO2 and NiO.
    fn properties(self) -> Properties {
        let (resistivity_ohm_m, hardness_pa, metal_per_film, native_m, anodic_v) = match self {
            Metal::Silver => (1.59e-8, 0.7e9, 0.60, 0.0, 0.15),
            Metal::Copper => (1.72e-8, 0.9e9, 0.50, 0.0, 0.35),
            Metal::Steel => (1.7e-7, 1.5e9, 0.47, 0.0, 0.85),
            Metal::Zinc => (5.9e-8, 0.5e9, 0.63, 0.0, 1.25),
            Metal::Aluminium => (2.65e-8, 0.4e9, 0.78, 4e-9, 0.90),
            Metal::Tin => (1.1e-7, 0.1e9, 0.76, 3e-9, 0.65),
            Metal::Nickel => (6.99e-8, 3.0e9, 0.60, 3e-9, 0.30),
            Metal::Palladium => (1.05e-7, 1.5e9, 1.0, 0.0, 0.05),
            Metal::Gold => (2.21e-8, 1.5e9, 1.0, 0.0, 0.0),
        };
        Properties { resistivity_ohm_m, hardness_pa, metal_per_film, native_m, anodic_v }
    }
}

/// The gases that corrode, parts per billion, and the salt that settles.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Air {
    pub h2s_ppb: f64,
    pub no2_ppb: f64,
    pub so2_ppb: f64,
    pub hcl_ppb: f64,
    pub o3_ppb: f64,
    /// Chloride settling outdoors, mg/(m^2 day): a few inland, hundreds beside the sea.
    pub chloride_mg_per_m2_day: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Period {
    pub name: String,
    pub days: f64,
    pub temperature_c: f64,
    pub relative_humidity_pct: f64,
    #[serde(default)]
    pub air: Air,
    /// Rain, dew and salt reach the surfaces: the outdoor rates.
    #[serde(default)]
    pub outdoor: bool,
    /// How much warmer the surfaces are than the air (below 0: colder), K.
    #[serde(default)]
    pub surface_rise_k: f64,
    /// The contact's current, and how often a day each place of it is slid over.
    #[serde(default)]
    pub current_a: f64,
    #[serde(default)]
    pub passes_per_day: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Layer {
    pub metal: Metal,
    /// Absent: the part itself, which must be the last layer.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thickness_m: Option<f64>,
    /// Pores that go through this layer, as a porosity test counts them.
    #[serde(default)]
    pub pores_per_cm2: f64,
    /// Times the metal's own rate (an alloy that corrodes slower or faster).
    #[serde(default = "one")]
    pub rate_factor: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Surface {
    pub name: String,
    /// From the outside in.
    pub layers: Vec<Layer>,
    /// Coating worn off each time the contact slides over a place, m.
    #[serde(default)]
    pub wear_m_per_pass: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Contact {
    /// The two surfaces that touch, by name.
    pub surfaces: [String; 2],
    pub force_n: f64,
    /// Absent: the softer metal's.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hardness_pa: Option<f64>,
    /// The film thickness of which the force still breaks through 1/e of the spot.
    #[serde(default = "broken")]
    pub film_broken_m: f64,
    #[serde(default = "film_resistivity")]
    pub film_resistivity_ohm_m: f64,
    /// The field at which a film breaks through electrically.
    #[serde(default = "breakdown")]
    pub film_breakdown_v_per_m: f64,
    /// Film wiped off by one pass, m.
    #[serde(default = "wiped")]
    pub film_wiped_m_per_pass: f64,
    /// How much the contact warms per watt lost in it, K/W.
    #[serde(default)]
    pub heating_k_per_w: f64,
    /// The resistance at which the contact counts as failed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub limit_ohm: Option<f64>,
}

/// Something else in the air (an acid vapour, ammonia, a cleaning agent), with rates the user has.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Vapour {
    pub name: String,
    pub ppb: f64,
    /// Film growth, m per 30 days for each ppb, by metal.
    pub film_m_per_month_per_ppb: BTreeMap<Metal, f64>,
}

fn one() -> f64 {
    1.0
}
fn broken() -> f64 {
    5e-8
}
fn film_resistivity() -> f64 {
    10.0
}
fn breakdown() -> f64 {
    1e8
}
fn wiped() -> f64 {
    1e-8
}
fn spread() -> f64 {
    300.0
}
fn points() -> usize {
    121
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ContactCorrosion {
    pub years: f64,
    /// Repeated in turn until the years are over.
    pub periods: Vec<Period>,
    pub surfaces: Vec<Surface>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub contact: Option<Contact>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub other_vapours: Vec<Vapour>,
    /// The film's creep out of a pore, over its growth in thickness.
    #[serde(default = "spread")]
    pub pore_creep_ratio: f64,
    /// Speeds up the film's growth with temperature above 20 °C beyond the measured term.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub activation_kj_per_mol: Option<f64>,
    /// Times reported, evenly spaced.
    #[serde(default = "points")]
    pub points: usize,
}

/// Water vapour's pressure at saturation over that at 0 °C (Magnus).
fn saturation(celsius: f64) -> f64 {
    (17.62 * celsius / (243.12 + celsius)).exp()
}

/// The humidity (%) at a surface at `surface_c` in air at `air_c`; 100 and more is dew.
pub fn surface_humidity(air_c: f64, humidity_pct: f64, surface_c: f64) -> f64 {
    humidity_pct * saturation(air_c) / saturation(surface_c)
}

/// The film's growth indoors, m per 30 days.
pub fn indoor_film(metal: Metal, air: &Air, humidity_pct: f64, celsius: f64) -> f64 {
    let (rh, t) = (humidity_pct.min(100.0), celsius.max(0.0));
    let angstrom = match metal {
        Metal::Silver => {
            45.30 * air.h2s_ppb + 1.46 * air.no2_ppb + 3.90 * air.so2_ppb + 4.81 * air.hcl_ppb + 0.20 * air.o3_ppb + 1.04 * rh + 0.79 * t
        }
        Metal::Copper => 5.71 * air.h2s_ppb + 0.35 * air.no2_ppb + 7.30 * air.so2_ppb + 2.09 * air.hcl_ppb + 1.24 * air.o3_ppb + 0.17 * rh + 1.00 * t,
        _ => 0.0,
    };
    angstrom * 1e-10
}

/// The metal lost outdoors in the first year, m (ISO 9223:2012), and the exponent of its slowing
/// (ISO 9224).
pub fn first_year(metal: Metal, air: &Air, humidity_pct: f64, celsius: f64) -> Option<(f64, f64)> {
    let (rh, t) = (humidity_pct.min(100.0), celsius);
    // SO2: ppb to ug/m^3, and its settling, mg/(m^2 day), 0.8 times that (ISO 9223).
    let (pd, sd) = (air.so2_ppb * 2.62 * 0.8, air.chloride_mg_per_m2_day);
    let f = |cold: f64, warm: f64| if t <= 10.0 { cold * (t - 10.0) } else { warm * (t - 10.0) };
    let (um, b) = match metal {
        Metal::Steel => {
            (1.77 * pd.powf(0.52) * (0.020 * rh + f(0.150, -0.054)).exp() + 0.102 * sd.powf(0.62) * (0.033 * rh + 0.040 * t).exp(), 0.523)
        }
        Metal::Zinc => {
            (0.0129 * pd.powf(0.44) * (0.046 * rh + f(0.038, -0.071)).exp() + 0.0175 * sd.powf(0.57) * (0.008 * rh + 0.085 * t).exp(), 0.813)
        }
        Metal::Copper => {
            (0.0053 * pd.powf(0.26) * (0.059 * rh + f(0.126, -0.080)).exp() + 0.01025 * sd.powf(0.27) * (0.036 * rh + 0.049 * t).exp(), 0.667)
        }
        Metal::Aluminium => {
            (0.0042 * pd.powf(0.73) * (0.025 * rh + f(0.009, -0.043)).exp() + 0.0018 * sd.powf(0.60) * (0.020 * rh + 0.094 * t).exp(), 0.728)
        }
        _ => return None,
    };
    Some((um * 1e-6, b))
}

/// ISA-71.04's severity by how fast copper tarnishes, angstroms in 30 days.
fn severity(copper: f64) -> &'static str {
    match copper {
        c if c < 300.0 => "G1",
        c if c < 1000.0 => "G2",
        c if c < 2000.0 => "G3",
        _ => "GX",
    }
}

/// Film growth: after `t` years of one air a bare surface has a film of `per_year * t^exponent`.
#[derive(Clone, Copy)]
struct Growth {
    per_year: f64,
    exponent: f64,
}

impl Growth {
    fn after(&self, film: f64, years: f64) -> f64 {
        if self.per_year <= 0.0 {
            return film;
        }
        (film.max(0.0).powf(1.0 / self.exponent) + self.per_year.powf(1.0 / self.exponent) * years).powf(self.exponent)
    }
}

/// A surface as it goes through the years.
struct State {
    /// The layer now outside, and what is left of it.
    layer: usize,
    left: f64,
    film: f64,
    /// Metal lost in all, m.
    lost: f64,
    /// The film at the bottom of the pores, and how many pores per cm2 reach that deep.
    pore_film: f64,
    pores: f64,
    bared: Vec<f64>,
}

impl ContactCorrosion {
    pub fn validate(&self) -> Result<()> {
        let within = |v: f64, low: f64, high: f64| v.is_finite() && (low..=high).contains(&v);
        require(self.years > 0.0 && within(self.years, 0.0, MAX_YEARS), format!("above 0 and at most {MAX_YEARS} years"))?;
        require((1..=MAX_PERIODS).contains(&self.periods.len()), format!("1 to {MAX_PERIODS} periods of air"))?;
        for p in &self.periods {
            let n = &p.name;
            require(within(p.days, 0.04, 36_525.0), format!("period {n}: 0.04 to 36525 days"))?;
            require(within(p.temperature_c, -40.0, 120.0), format!("period {n}: -40 to 120 °C"))?;
            require(within(p.relative_humidity_pct, 0.0, 100.0), format!("period {n}: a humidity of 0 to 100 %"))?;
            let a = &p.air;
            require(
                [a.h2s_ppb, a.no2_ppb, a.so2_ppb, a.hcl_ppb, a.o3_ppb, a.chloride_mg_per_m2_day].iter().all(|g| within(*g, 0.0, 1e5)),
                format!("period {n}: gases of 0 to 1e5 ppb and salt of 0 to 1e5 mg/(m2 day)"),
            )?;
            require(within(p.surface_rise_k, -50.0, 200.0), format!("period {n}: surfaces 50 K colder to 200 K warmer than the air"))?;
            require(within(p.current_a, 0.0, 1e5), format!("period {n}: a current of 0 to 1e5 A"))?;
            require(within(p.passes_per_day, 0.0, 1e8), format!("period {n}: 0 to 1e8 passes a day"))?;
        }
        require((1..=MAX_SURFACES).contains(&self.surfaces.len()), format!("1 to {MAX_SURFACES} surfaces"))?;
        for (at, s) in self.surfaces.iter().enumerate() {
            let n = &s.name;
            require(!n.trim().is_empty() && !self.surfaces[..at].iter().any(|o| o.name == *n), "surfaces need different names")?;
            require((1..=MAX_LAYERS).contains(&s.layers.len()), format!("{n}: 1 to {MAX_LAYERS} layers"))?;
            require(within(s.wear_m_per_pass, 0.0, 1e-3), format!("{n}: wear of 0 to 1 mm a pass"))?;
            for (i, l) in s.layers.iter().enumerate() {
                let last = i + 1 == s.layers.len();
                require(l.thickness_m.is_none() == last, format!("{n}: every layer but the last, the part itself, has a thickness"))?;
                require(l.thickness_m.is_none_or_within(1e-9, 1e-2), format!("{n}: coatings of 1 nm to 10 mm"))?;
                require(within(l.pores_per_cm2, 0.0, 1e6), format!("{n}: 0 to 1e6 pores per cm2"))?;
                require(within(l.rate_factor, 0.0, 1e4), format!("{n}: a rate factor of 0 to 1e4"))?;
            }
        }
        if let Some(c) = &self.contact {
            require(c.surfaces[0] != c.surfaces[1], "a contact is between two different surfaces")?;
            for s in &c.surfaces {
                require(self.surfaces.iter().any(|o| o.name == *s), format!("the contact names surface {s}, which is not there"))?;
            }
            require(within(c.force_n, 1e-4, 1e6), "a contact force of 1e-4 to 1e6 N")?;
            require(c.hardness_pa.is_none_or_within(1e6, 1e11), "a hardness of 1e6 to 1e11 Pa")?;
            require(
                within(c.film_broken_m, 1e-10, 1e-3) && within(c.film_resistivity_ohm_m, 1e-6, 1e15) && within(c.film_breakdown_v_per_m, 1e5, 1e11),
                "the contact's film: what the force breaks, its resistivity and its breakdown field are above 0",
            )?;
            require(within(c.film_wiped_m_per_pass, 0.0, 1e-3) && within(c.heating_k_per_w, 0.0, 1e6), "wiping and heating are at least 0")?;
            require(c.limit_ohm.is_none_or_within(1e-9, 1e9), "a resistance limit above 0")?;
        }
        for v in &self.other_vapours {
            require(within(v.ppb, 0.0, 1e9), format!("{}: 0 to 1e9 ppb", v.name))?;
            require(v.film_m_per_month_per_ppb.values().all(|r| within(*r, 0.0, 1e-3)), format!("{}: rates of at least 0", v.name))?;
        }
        require(within(self.pore_creep_ratio, 0.0, 1e6), "a pore creep ratio of 0 to 1e6")?;
        require(self.activation_kj_per_mol.is_none_or_within(0.0, 300.0), "an activation energy of 0 to 300 kJ/mol")?;
        require((2..=2001).contains(&self.points), "2 to 2001 reported times")
    }

    fn growth(&self, layer: &Layer, period: &Period, celsius: f64) -> Growth {
        let metal = layer.metal;
        let rh = surface_humidity(period.temperature_c, period.relative_humidity_pct, celsius);
        let hotter = self.activation_kj_per_mol.map_or(1.0, |e| (e * 1e3 / 8.314 * (1.0 / 293.15 - 1.0 / (celsius + 273.15))).exp());
        let extra: f64 = self.other_vapours.iter().map(|v| v.ppb * v.film_m_per_month_per_ppb.get(&metal).copied().unwrap_or(0.0)).sum();
        let extra = extra * YEAR / 30.0;
        let indoor = matches!(metal, Metal::Silver) || (metal == Metal::Copper && !period.outdoor);
        let factor = layer.rate_factor * hotter;
        match first_year(metal, &period.air, rh, celsius) {
            Some((loss, exponent)) if !indoor => {
                let film = loss / metal.properties().metal_per_film;
                Growth { per_year: (film + extra) * factor, exponent }
            }
            _ => Growth { per_year: (indoor_film(metal, &period.air, rh, celsius) * YEAR / 30.0 + extra) * factor, exponent: 1.0 },
        }
    }

    /// One step of `days` for a surface at `celsius`.
    fn step(&self, surface: &Surface, state: &mut State, period: &Period, celsius: f64, day: f64, days: f64, wiped: f64) {
        let Some(layer) = surface.layers.get(state.layer) else { return };
        let properties = layer.metal.properties();
        let growth = self.growth(layer, period, celsius);
        let grown = growth.after(state.film, days / YEAR);
        let passes = period.passes_per_day * days;
        let mut lost = (grown - state.film).max(0.0) * properties.metal_per_film + surface.wear_m_per_pass * passes;
        // Wiped each pass, the film keeps at least what grows between two passes.
        state.film = if passes > 0.0 && wiped > 0.0 {
            let between = growth.after(0.0, 1.0 / period.passes_per_day / YEAR).min(grown);
            (grown - wiped * passes).max(between)
        } else {
            grown
        };
        // Pores reach the first layer below that corrodes, through all above it.
        let mut pores = layer.pores_per_cm2;
        for below in surface.layers.iter().skip(state.layer + 1) {
            let growth = self.growth(below, period, celsius);
            if pores > 0.0 && growth.per_year > 0.0 {
                state.pore_film = growth.after(state.pore_film, days / YEAR);
                state.pores = pores;
                break;
            }
            pores = pores.min(below.pores_per_cm2);
        }
        state.lost += lost;
        while lost >= state.left && state.layer + 1 < surface.layers.len() {
            lost -= state.left;
            state.layer += 1;
            state.left = surface.layers.get(state.layer).and_then(|l| l.thickness_m).unwrap_or(f64::INFINITY);
            state.bared.push(day + days);
            state.pore_film = 0.0;
        }
        state.left -= lost;
    }

    /// The part of a surface that what creeps out of its pores covers.
    fn covered(&self, state: &State) -> f64 {
        let reach = state.pore_film * self.pore_creep_ratio;
        1.0 - (-PI * reach * reach * state.pores * 1e4).exp()
    }

    /// The contact's resistance with films of `film` in all and `covered` of it under creep: as
    /// found by a small signal, and while it carries `current`.
    fn resistance(&self, contact: &Contact, metals: [Metal; 2], film: f64, creep: f64, covered: f64, current: f64) -> (f64, f64, bool) {
        let [a, b] = metals.map(Metal::properties);
        let hardness = contact.hardness_pa.unwrap_or(a.hardness_pa.min(b.hardness_pa));
        let area = contact.force_n / hardness;
        let resistivity = 0.5 * (a.resistivity_ohm_m + b.resistivity_ohm_m);
        let metallic = (-film / contact.film_broken_m).exp() * (1.0 - covered);
        let spot = |part: f64| 2.0 * (part * area / PI).sqrt() / resistivity;
        let thickness = if covered > 0.0 { film.max(creep) } else { film };
        let through = if thickness > 0.0 { (1.0 - metallic) * area / (contact.film_resistivity_ohm_m * thickness) } else { 0.0 };
        let cold = 1.0 / (spot(metallic) + through).max(1e-12);
        let cold = cold.max(1.0 / spot(1.0));
        let breaks = current > 0.0 && current * cold > contact.film_breakdown_v_per_m * thickness && current * cold > BROKEN_THROUGH_V;
        let loaded = if breaks { (BROKEN_THROUGH_V / current).max(1.0 / spot(1.0)) } else { cold };
        (cold, loaded, breaks)
    }

    pub fn solve(&self) -> Result<Value> {
        self.validate()?;
        let total = self.years * YEAR;
        let mut states: Vec<State> = self
            .surfaces
            .iter()
            .map(|s| State {
                layer: 0,
                left: s.layers.first().and_then(|l| l.thickness_m).unwrap_or(f64::INFINITY),
                film: 0.0,
                lost: 0.0,
                pore_film: 0.0,
                pores: 0.0,
                bared: Vec::new(),
            })
            .collect();
        let pair = self.contact.as_ref().map(|c| [0, 1].map(|i| self.surfaces.iter().position(|s| s.name == c.surfaces[i]).unwrap_or(0)));
        let film_of = |surface: &Surface, state: &State| {
            let native = surface.layers.get(state.layer).map_or(0.0, |l| l.metal.properties().native_m);
            state.film.max(native)
        };
        let metal_of = |surface: &Surface, state: &State| surface.layers.get(state.layer).map_or(Metal::Copper, |l| l.metal);
        let touch = |states: &[State], current: f64| {
            self.contact.as_ref().zip(pair).map(|(c, [i, j])| {
                let film = film_of(&self.surfaces[i], &states[i]) + film_of(&self.surfaces[j], &states[j]);
                let creep = states[i].pore_film.max(states[j].pore_film);
                let open = (1.0 - self.covered(&states[i])) * (1.0 - self.covered(&states[j]));
                let metals = [metal_of(&self.surfaces[i], &states[i]), metal_of(&self.surfaces[j], &states[j])];
                self.resistance(c, metals, film, creep, 1.0 - open, current)
            })
        };

        let mut days = Vec::new();
        let mut curves: Vec<[Vec<f64>; 3]> = self.surfaces.iter().map(|_| Default::default()).collect();
        let (mut cold, mut loaded, mut warm) = (Vec::new(), Vec::new(), Vec::new());
        let (mut broken_days, mut dew_days, mut limit_day, mut hottest, mut capped) = (0.0, 0.0, None, f64::NEG_INFINITY, false);
        let heating = self.contact.as_ref().map_or(0.0, |c| c.heating_k_per_w);
        let wiped = self.contact.as_ref().map_or(0.0, |c| c.film_wiped_m_per_pass);
        let (mut day, mut at, mut inside) = (0.0, 0, 0.0);
        let mut next = 0;
        // Between two reported times a standstill may have come and gone: kept apart.
        let mut highest = (0.0, 0.0);
        loop {
            let period = &self.periods[at % self.periods.len()];
            let held = touch(&states, period.current_a);
            let contact_rise = held.map_or(0.0, |(_, r, _)| {
                let rise = period.current_a * period.current_a * r * heating;
                capped |= rise > MAX_HEATING_K;
                rise.min(MAX_HEATING_K)
            });
            let base = period.temperature_c + period.surface_rise_k;
            if next < self.points && day >= total * next as f64 / (self.points - 1) as f64 - 1e-9 {
                days.push(day);
                for (curve, (surface, state)) in curves.iter_mut().zip(self.surfaces.iter().zip(&states)) {
                    curve[0].push(film_of(surface, state));
                    curve[1].push(state.lost);
                    curve[2].push(self.covered(state));
                }
                if let Some((r, l, _)) = held {
                    cold.push(r);
                    loaded.push(l);
                    warm.push(base + contact_rise);
                }
                next += 1;
            }
            if let (Some((r, ..)), Some(contact)) = (held, &self.contact) {
                if limit_day.is_none() && contact.limit_ohm.is_some_and(|limit| r > limit) {
                    limit_day = Some(day);
                }
                hottest = hottest.max(base + contact_rise);
                if r > highest.0 {
                    highest = (r, day);
                }
            }
            if day >= total - 1e-9 {
                break;
            }
            let due = total * next as f64 / (self.points - 1) as f64;
            let step = 1.0f64.min(period.days - inside).min(due - day).min(total - day).max(1e-6);
            if surface_humidity(period.temperature_c, period.relative_humidity_pct, base) >= 100.0 {
                dew_days += step;
            }
            if held.is_some_and(|(_, _, broken)| broken) {
                broken_days += step;
            }
            for (index, (surface, state)) in self.surfaces.iter().zip(states.iter_mut()).enumerate() {
                let touching = pair.is_some_and(|p| p.contains(&index));
                let still = Period { passes_per_day: 0.0, ..period.clone() };
                let (period, celsius) = if touching { (period, base + contact_rise) } else { (&still, base) };
                self.step(surface, state, period, celsius, day, step, if touching { wiped } else { 0.0 });
            }
            day += step;
            inside += step;
            if inside >= period.days - 1e-9 {
                inside = 0.0;
                at += 1;
            }
        }

        let air: Vec<Value> = self
            .periods
            .iter()
            .map(|p| {
                let surface_c = p.temperature_c + p.surface_rise_k;
                let rh = surface_humidity(p.temperature_c, p.relative_humidity_pct, surface_c);
                let angstrom = |m| indoor_film(m, &p.air, rh, surface_c) * 1e10;
                json!({
                    "name": p.name,
                    "surface_humidity_pct": rh.min(100.0),
                    "dew": rh >= 100.0,
                    "silver_film_angstrom_per_30_days": angstrom(Metal::Silver),
                    "copper_film_angstrom_per_30_days": angstrom(Metal::Copper),
                    "severity": severity(angstrom(Metal::Copper)),
                })
            })
            .collect();
        let surfaces: Vec<Value> = self
            .surfaces
            .iter()
            .zip(&states)
            .zip(&curves)
            .map(|((s, state), [film, lost, covered])| {
                json!({
                    "name": s.name,
                    "film_m": film,
                    "metal_lost_m": lost,
                    "pore_cover": covered,
                    "outside_now": metal_of(s, state),
                    "layers_gone_after_days": state.bared,
                })
            })
            .collect();
        let contact = self.contact.as_ref().zip(pair).map(|(c, [i, j])| {
            let metals = [metal_of(&self.surfaces[i], &states[i]), metal_of(&self.surfaces[j], &states[j])];
            let apart = (metals[0].properties().anodic_v - metals[1].properties().anodic_v).abs();
            let damp = self.periods.iter().any(|p| p.outdoor || p.relative_humidity_pct > 60.0);
            json!({
                "surfaces": c.surfaces,
                "resistance_ohm": cold,
                "resistance_with_current_ohm": loaded,
                "temperature_c": warm,
                "hottest_c": hottest,
                "highest_ohm": highest.0,
                "highest_after_days": highest.1,
                "limit_reached_after_days": limit_day,
                "film_broken_through_days": broken_days,
                "galvanic_v": apart,
                "galvanic_risk": apart > if damp { 0.15 } else { 0.25 },
            })
        });
        Ok(json!({
            "days": days,
            "periods": air,
            "surfaces": surfaces,
            "contact": contact,
            "dew_days": dew_days,
            "notes": self.notes(capped),
        }))
    }

    fn notes(&self, capped: bool) -> Vec<String> {
        let mut notes = vec![
            "Silver and copper indoors: a linear fit to monthly measurements, mostly below 20 °C; far dirtier, hotter or wetter air lies outside it.".to_string(),
            "The film's resistivity, the thickness the force breaks, the wiping and the creep out of pores are assumptions to replace with your own measurements: the years a film takes are far better known than the resistance it gives.".to_string(),
        ];
        let metals: Vec<Metal> = self.surfaces.iter().flat_map(|s| s.layers.iter().map(|l| l.metal)).collect();
        if metals.iter().any(|m| matches!(m, Metal::Tin | Metal::Nickel | Metal::Palladium | Metal::Gold)) {
            notes.push("Tin, nickel, palladium and gold corrode only by what other_vapours gives them; fretting of tin is not modelled.".into());
        }
        if self.periods.iter().any(|p| !p.outdoor) && metals.iter().any(|m| matches!(m, Metal::Steel | Metal::Zinc | Metal::Aluminium)) {
            notes.push("Steel, zinc and aluminium use the outdoor functions indoors too, where rain does not wash them.".into());
        }
        if self.periods.iter().any(|p| p.outdoor) && metals.contains(&Metal::Silver) {
            notes.push("Silver outdoors uses its indoor rate: ISO 9223 has none for it.".into());
        }
        if self.periods.iter().any(|p| surface_humidity(p.temperature_c, p.relative_humidity_pct, p.temperature_c + p.surface_rise_k) >= 100.0) {
            notes.push("Dew forms on the surfaces: expect more than the rates here give, above all between different metals.".into());
        }
        if capped {
            notes.push(format!("The contact's own heating went past {MAX_HEATING_K} K and was held there: it would burn out."));
        }
        notes
    }

    pub(super) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        let report = self.solve()?;
        std::fs::write(out.join("corrosion_report.json"), serde_json::to_vec_pretty(&report)?)?;
        m.files.push("corrosion_report.json".into());
        let last = |pointer: &str| report.pointer(pointer).and_then(Value::as_array).and_then(|a| a.last()).and_then(Value::as_f64);
        if let Some(film) = last("/surfaces/0/film_m") {
            m.metrics.insert("film_m".into(), film);
        }
        if let Some(r) = last("/contact/resistance_ohm") {
            m.metrics.insert("contact_resistance_ohm".into(), r);
        }
        Ok(())
    }
}

trait Within {
    fn is_none_or_within(&self, low: f64, high: f64) -> bool;
}

impl Within for Option<f64> {
    fn is_none_or_within(&self, low: f64, high: f64) -> bool {
        self.is_none_or(|v| v.is_finite() && (low..=high).contains(&v))
    }
}
