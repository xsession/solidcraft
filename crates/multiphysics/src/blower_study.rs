//! Tests of a blower ([`crate::blower`]) as the companion's `fan_aeroacoustic3d` cases, and what
//! their reports say: flow, pressure, power, noise, and which fan does best.
//!
//! A run is one fan, one blockage, one speed and one loss of the fins. Many runs make a table
//! ([`Row`]), from which come the comparison at the same speed, flow or pressure ([`at_equal`]),
//! the ranking ([`rank`]) and the fans no other beats at once in noise, flow and power
//! ([`pareto`]). Nothing here is estimated in place of a run: a value a run did not give is
//! `None`.
use cad_geom::det::DetMath as _;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::blower::{self, BlockPattern, Blockage, BlowerDesign, Prism, Surface, Variant};
use crate::{Error, Result};

pub const SOLVER: &str = "fan_aeroacoustic3d";
pub const CAPABILITY: &str = "fan_aeroacoustic3d_v1";
/// The blockages the test matrix goes through, percent of the inlets' and of the outlet's area.
pub const SHARES: [f64; 4] = [0.0, 25.0, 50.0, 75.0];
/// And the speeds, as shares of the rated one.
pub const SPEEDS: [f64; 4] = [0.25, 0.5, 0.75, 1.0];
/// Air round the fan, mm: beside it, above and below, before the outlet.
const ROOM: [f64; 3] = [9.0, 8.0, 15.0];
/// The blades' tip speed over the speed of sound in quick runs: low enough that the air is still as
/// good as incompressible (its density changes by about 1 %).
const QUICK_MACH: f64 = 0.13;
const AIR: f64 = 1.204;

/// What a run is made with.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct RunSettings {
    pub rpm: f64,
    /// Pressure lost in the fins, in dynamic pressures of the outlet's mean speed.
    pub fin_loss: f64,
    pub cell_mm: f64,
    pub settle_turns: f64,
    pub measure_turns: f64,
    /// Sound at its true speed. Without it a run is several times shorter and gives flow, pressure
    /// and power only.
    pub noise: bool,
    /// Write the fields (velocity, pressure, vortices).
    pub fields: bool,
}

impl Default for RunSettings {
    fn default() -> Self {
        Self { rpm: 4000.0, fin_loss: 2.0, cell_mm: 0.25, settle_turns: 4.0, measure_turns: 6.0, noise: true, fields: true }
    }
}

/// Where the noise is listened to, mm from the axis: a metre from each side, and where the user
/// of a laptop sits whose fan blows out at the back (half a metre before the fan and 45 cm up,
/// after ECMA-74's seated operator).
pub fn microphones() -> Vec<(&'static str, [f64; 3])> {
    vec![
        ("above the inlet", [0.0, 0.0, 1000.0]),
        ("below", [0.0, 0.0, -1000.0]),
        ("left", [-1000.0, 0.0, 0.0]),
        ("right", [1000.0, 0.0, 0.0]),
        ("behind the outlet, aslant", [0.0, 707.0, 707.0]),
        ("user", [0.0, -500.0, 450.0]),
    ]
}

/// The domain of a design: where the fan's axis and lower cover lie in it (mm), and its cells.
fn domain(design: &BlowerDesign, cell: f64) -> ([f64; 3], [usize; 3]) {
    let (lo, hi) = blower::bounds(&design.housing());
    let low = [ROOM[0], ROOM[0], ROOM[1]];
    let high = [ROOM[0], ROOM[2], ROOM[1]];
    // The covers lie on cell faces, whatever the cell.
    let shift = [0, 1, 2].map(|a| ((low[a] - lo[a]) / cell).ceil() * cell);
    let cells = [0, 1, 2].map(|a| ((shift[a] + hi[a] + high[a]) / cell).ceil() as usize);
    (shift, cells)
}

/// The speed of sound a run is made with, as a share of the true one: in a quick run it follows
/// the blades.
fn sound_factor(design: &BlowerDesign, run: &RunSettings) -> f64 {
    let tip = run.rpm / 60.0 * std::f64::consts::TAU * design.radius() * 1e-3;
    if run.noise { 1.0 } else { (tip / (343.0 * QUICK_MACH)).clamp(0.02, 1.0) }
}

/// The case of one run.
pub fn case(design: &BlowerDesign, blockage: &Blockage, run: &RunSettings) -> Result<Value> {
    design.check()?;
    let bad = |what: &str| Err(Error::Invalid(what.into()));
    if !(run.rpm.is_finite() && (100.0..=30_000.0).contains(&run.rpm)) {
        return bad("the speed must be 100 to 30 000 rpm");
    }
    if !(0.05..=2.0).contains(&run.cell_mm) || run.cell_mm > design.cover_thickness {
        return bad("cells must be 0.05 mm or more, and no larger than the covers are thick");
    }
    if !(run.fin_loss >= 0.0
        && run.fin_loss <= 1e6
        && run.settle_turns >= 1.0
        && run.measure_turns >= 0.5
        && run.settle_turns + run.measure_turns <= 200.0)
    {
        return bad("the fins' loss must be 0 or more, and a run settles a turn and measures half a turn at least, 200 together at most");
    }
    let (shift, cells) = domain(design, run.cell_mm);
    let place = |p: [f64; 3]| [0, 1, 2].map(|a| (p[a] + shift[a]) * 1e-3);
    let body = |s: &Surface| json!({"name": s.name, "vertices": s.vertices.iter().map(|v| place(*v)).collect::<Vec<_>>(), "triangles": s.triangles});
    let bodies = |prisms: &[Prism]| blower::surfaces(prisms).iter().map(body).collect::<Vec<_>>();
    let mut still = design.housing();
    still.extend(design.plates(blockage)?);
    let turn = 60.0 / run.rpm;
    let (left, right) = design.outlet_x();
    let (h, c, y) = (design.housing_height, design.cover_thickness, design.outlet_y);
    let before = y - design.fin_length;
    let plane = |name: &str, lo: [f64; 3], hi: [f64; 3], axis: usize, toward_low: bool| json!({"name": name, "min_m": place(lo), "max_m": place(hi), "axis": axis, "toward_low": toward_low});
    let hole = 0.5 * design.inlet_diameter + design.inlet_step + 0.5;
    let mut planes = vec![
        plane("outlet", [left, before - 0.6, c], [right, before - 0.6, h - c], 1, false),
        plane("upper inlet", [-hole, -hole, h - 0.5 * c], [hole, hole, h - 0.5 * c], 2, true),
    ];
    let (side_low, side_high) = design.side_outlet_y();
    let (duct, end) = (left - design.corner_post, design.side_end_x());
    let two = design.corner_post > 0.0;
    if two {
        planes.push(plane("side outlet", [duct + 0.6, side_low, c], [duct + 0.6, side_high, h - c], 0, true));
    }
    if design.lower_inlet_diameter > 0.0 {
        let hole = 0.5 * design.lower_inlet_diameter + 0.5;
        planes.push(plane("lower inlet", [-hole, -hole, 0.5 * c], [hole, hole, 0.5 * c], 2, false));
    }
    let resistances = if design.fin_length > 0.0 && run.fin_loss > 0.0 {
        let fins = |name: &str, lo: [f64; 3], hi: [f64; 3]| json!({"name": name, "min_m": place(lo), "max_m": place(hi), "inertial_per_m": run.fin_loss / (design.fin_length * 1e-3)});
        let mut all = vec![fins("Fins", [left, before, c], [right, y, h - c])];
        if two {
            all.push(fins("Side fins", [end, side_low, c], [duct, side_high, h - c]));
        }
        Value::Array(all)
    } else {
        json!([])
    };
    let mics: Vec<Value> =
        if run.noise { microphones().iter().map(|(name, p)| json!({"name": name, "position_m": place(*p)})).collect() } else { Vec::new() };
    Ok(json!({
        "solver": SOLVER,
        "dimensions": cells,
        "cell_m": run.cell_mm * 1e-3,
        "sound_speed_factor": sound_factor(design, run),
        "rotor": {"bodies": bodies(&design.impeller()), "axis_m": [shift[0] * 1e-3, shift[1] * 1e-3], "rpm": run.rpm, "blades": design.blades, "ramp_revolutions": 1.0, "grip": GRIP},
        "bodies": bodies(&still),
        "resistances": resistances,
        "flow_planes": planes,
        "microphones": mics,
        "settle_s": run.settle_turns * turn,
        "duration_s": (run.settle_turns + run.measure_turns) * turn,
        "patch_m": 0.003,
        "field_block": if run.fields { 2 } else { 0 },
    }))
}

/// How hard a cell the blades fill in part pulls its air along, in tip speeds per cell: chosen so
/// that a blower's flow changes least between coarse and fine cells. It still grows on finer ones.
const GRIP: f64 = 0.5;
/// The most runs one plan holds.
pub const MAX_RUNS: usize = 512;
const SCHEMA: &str = "solidcraft/blower-study/1";

/// What to run: every fan with every blockage at every speed and fins' loss. Lists left out take
/// the test matrix's own.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct Matrix {
    /// Variants by id; empty for all.
    pub variants: Vec<String>,
    pub inlet: Vec<f64>,
    pub outlet: Vec<f64>,
    pub patterns: Vec<BlockPattern>,
    pub rpm: Vec<f64>,
    pub fin_loss: Vec<f64>,
}

impl Default for Matrix {
    fn default() -> Self {
        Self {
            variants: Vec::new(),
            inlet: vec![0.0],
            outlet: vec![0.0],
            patterns: vec![BlockPattern::Centred],
            rpm: vec![4000.0],
            fin_loss: vec![2.0],
        }
    }
}

impl Matrix {
    /// Every blockage of inlet and outlet: the sixteen combinations of [`SHARES`].
    pub fn blockages() -> Self {
        Self { inlet: SHARES.to_vec(), outlet: SHARES.to_vec(), ..Self::default() }
    }
}

/// One run a plan asks for; its name is that of its case file and its results' folder.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PlannedRun {
    pub name: String,
    pub variant: String,
    pub blockage: Blockage,
    pub settings: RunSettings,
}

/// A study: the fans and the runs. A folder holds it as `plan.json`, the runs' cases under
/// `cases/` and their results under `runs/` (`cfd-solve batch` works through it).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Plan {
    pub schema: String,
    pub name: String,
    /// The variant the others are held against.
    pub base: String,
    pub variants: Vec<Variant>,
    pub runs: Vec<PlannedRun>,
}

fn run_name(variant: &str, blockage: &Blockage, s: &RunSettings) -> String {
    let pattern = if blockage.inlet == 0.0 && blockage.outlet == 0.0 { "" } else { &blockage.pattern.name()[..1] };
    format!(
        "{variant}_i{}_o{}{pattern}_r{}_k{}_h{}_{}",
        blockage.inlet,
        blockage.outlet,
        s.rpm.round(),
        s.fin_loss,
        (s.cell_mm * 1000.0).round(),
        if s.noise { "noise" } else { "flow" }
    )
}

impl Plan {
    /// A plan without runs.
    pub fn new(name: &str, variants: Vec<Variant>) -> Result<Self> {
        let Some(first) = variants.first() else { return Err(Error::Invalid("a study needs a fan".into())) };
        let plan = Self { schema: SCHEMA.into(), name: name.into(), base: first.id.clone(), variants, runs: Vec::new() };
        plan.check()?;
        Ok(plan)
    }

    pub fn variant(&self, id: &str) -> Result<&Variant> {
        self.variants.iter().find(|v| v.id == id).ok_or_else(|| Error::NotFound(format!("the fan {id}")))
    }

    /// Refuse a plan that cannot be carried out, such as one read from a file.
    pub fn check(&self) -> Result<()> {
        if self.schema != SCHEMA {
            return Err(Error::Invalid(format!("not a blower study of this version: {}", self.schema)));
        }
        if self.variants.len() > 64 || self.runs.len() > MAX_RUNS {
            return Err(Error::Limit(format!("a study holds 64 fans and {MAX_RUNS} runs at most")));
        }
        // The names become file names.
        let plain = |name: &str| {
            !name.is_empty() && name.len() <= 120 && !name.starts_with('.') && name.chars().all(|c| c.is_ascii_alphanumeric() || "_-.".contains(c))
        };
        let mut ids = std::collections::BTreeSet::new();
        for v in &self.variants {
            if !plain(&v.id) || v.id.len() > 40 || !ids.insert(v.id.as_str()) {
                return Err(Error::Invalid(format!("a fan's id must be letters, digits, _ and -, and its own: {:?}", v.id)));
            }
            v.design.check().map_err(|e| Error::Invalid(format!("{}: {e}", v.name)))?;
        }
        self.variant(&self.base)?;
        let mut names = std::collections::BTreeSet::new();
        for r in &self.runs {
            if !plain(&r.name) || !names.insert(r.name.as_str()) {
                return Err(Error::Invalid(format!("a run's name must be plain and its own: {:?}", r.name)));
            }
            self.variant(&r.variant)?;
        }
        Ok(())
    }

    /// Add the runs of a matrix; those the plan has already are left out. Returns the new ones'
    /// names.
    pub fn add(&mut self, matrix: &Matrix, settings: &RunSettings) -> Result<Vec<String>> {
        let ids: Vec<String> =
            if matrix.variants.is_empty() { self.variants.iter().map(|v| v.id.clone()).collect() } else { matrix.variants.clone() };
        let mut new = self.clone();
        let mut names = Vec::new();
        for id in &ids {
            self.variant(id)?;
            for rpm in &matrix.rpm {
                for fin_loss in &matrix.fin_loss {
                    for inlet in &matrix.inlet {
                        for outlet in &matrix.outlet {
                            for pattern in &matrix.patterns {
                                // Nothing blocked is the same in every pattern.
                                let open = *inlet == 0.0 && *outlet == 0.0;
                                let blockage =
                                    Blockage { inlet: *inlet, outlet: *outlet, pattern: if open { BlockPattern::Centred } else { *pattern } };
                                let settings = RunSettings { rpm: *rpm, fin_loss: *fin_loss, ..settings.clone() };
                                let name = run_name(id, &blockage, &settings);
                                if new.runs.iter().any(|r| r.name == name) {
                                    continue;
                                }
                                if new.runs.len() >= MAX_RUNS {
                                    return Err(Error::Limit(format!("a study holds {MAX_RUNS} runs at most")));
                                }
                                names.push(name.clone());
                                new.runs.push(PlannedRun { name, variant: id.clone(), blockage, settings });
                            }
                        }
                    }
                }
            }
        }
        new.check()?;
        // Each must be a case before the plan is changed.
        for r in new.runs.iter().filter(|r| names.contains(&r.name)) {
            case(&new.variant(&r.variant)?.design, &r.blockage, &r.settings)?;
        }
        *self = new;
        Ok(names)
    }

    pub fn case_of(&self, run: &PlannedRun) -> Result<Value> {
        case(&self.variant(&run.variant)?.design, &run.blockage, &run.settings)
    }

    /// The row of a finished run from its report's text.
    pub fn row_of(&self, run: &PlannedRun, report: &str) -> Result<Row> {
        let report: Value = serde_json::from_str(report).map_err(|e| Error::Json(e.to_string()))?;
        row(&run.variant, &self.variant(&run.variant)?.design, &run.blockage, &run.settings, &report)
    }

    /// Cell updates of a run, for how long it will take.
    pub fn work(&self, run: &PlannedRun) -> Result<f64> {
        Ok(work(&self.variant(&run.variant)?.design, &run.settings))
    }
}

/// Cell updates of a run.
pub fn work(design: &BlowerDesign, run: &RunSettings) -> f64 {
    let (_, cells) = domain(design, run.cell_mm);
    let turn = 60.0 / run.rpm;
    let step = run.cell_mm * 1e-3 / (3f64.sqrt() * 343.0 * sound_factor(design, run));
    cells.iter().map(|n| *n as f64).product::<f64>() * (run.settle_turns + run.measure_turns) * turn / step
}

/// The smallest measures of a design that the flow must see, mm: what it is and its size.
pub fn details(design: &BlowerDesign) -> Vec<(&'static str, f64)> {
    let mut out = vec![("cover gap", design.cover_gap), ("tongue gap", design.tongue_gap), ("blade thickness", design.blade_thickness)];
    let (low, high) = design.blade_z();
    let mut layers = |on: bool, name: &'static str, deep: f64, tall_name: &'static str, tall: f64| {
        if on {
            out.extend([(name, deep), (tall_name, tall)]);
        }
    };
    layers(
        design.notch_depth > 0.0 && design.notches > 0,
        "notch depth",
        design.notch_depth,
        "notch height",
        (high - low) / (2 * design.notches + 1) as f64,
    );
    layers(design.channel_depth > 0.0, "rib height", design.channel_depth, "channel width", (high - low) / (2 * design.channels + 1) as f64);
    layers(design.dent_depth > 0.0, "wall texture depth", design.dent_depth, "wall texture height", 0.5 * design.dent_pitch);
    if design.inlet_step > 0.0 {
        out.extend([("inlet step", design.inlet_step), ("step height", 0.5 * design.cover_thickness)]);
    }
    out
}

/// One run of the study.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct Row {
    /// The variant's id, the blockage and the settings.
    pub variant: String,
    pub blockage: Blockage,
    pub rpm: f64,
    pub fin_loss: f64,
    pub cell_mm: f64,
    /// Air through the inlets, m³/h.
    pub flow_m3_per_h: Option<f64>,
    /// Static pressure before the fins above the room's, Pa.
    pub static_pressure_pa: Option<f64>,
    pub torque_mn_m: Option<f64>,
    pub shaft_power_w: Option<f64>,
    /// Pressure times flow over shaft power, percent (static).
    pub efficiency_percent: Option<f64>,
    /// Per microphone: A-weighted level, dB, and how far the two halves of the record differ.
    pub noise_dba: Vec<(String, f64, f64)>,
    /// Per microphone, the levels of the blade-passing frequency and its harmonics, dB.
    pub blade_tones_db: Vec<(String, Vec<(f64, f64)>)>,
    pub blade_passing_hz: f64,
    pub valid_up_to_hz: f64,
    /// Heat the fins would give off, W per K of their excess over the air ([`cooling`]).
    pub cooling_w_per_k: Option<f64>,
    /// Air created or lost through the surface round the fan, percent of what passes.
    pub imbalance_percent: f64,
    /// How much the flow of the two halves of the record differs, percent.
    pub drift_percent: f64,
}

impl Row {
    pub fn cfm(&self) -> Option<f64> {
        self.flow_m3_per_h.map(|q| q / 1.699_010_8)
    }

    pub fn dba(&self, microphone: &str) -> Option<f64> {
        self.noise_dba.iter().find(|(name, ..)| name == microphone).map(|(_, level, _)| *level)
    }

    /// The mean of the microphones' levels as energies: what the fan sends out in all.
    pub fn mean_dba(&self) -> Option<f64> {
        let n = self.noise_dba.len();
        (n > 0).then(|| 10.0 * (self.noise_dba.iter().map(|(_, level, _)| ten_to(level / 10.0)).sum::<f64>() / n as f64).det_log10())
    }

    /// The level of all blade tones together at a microphone, dB.
    pub fn tone_db(&self, microphone: &str) -> Option<f64> {
        let (_, tones) = self.blade_tones_db.iter().find(|(name, _)| name == microphone)?;
        (!tones.is_empty()).then(|| 10.0 * tones.iter().map(|(_, level)| ten_to(level / 10.0)).sum::<f64>().det_log10())
    }
}

fn ten_to(x: f64) -> f64 {
    (x * std::f64::consts::LN_10).det_exp()
}

/// The heat a stack of 0.2 mm aluminium fins, 1.2 mm apart, in the outlet gives to `flow` (m³/h)
/// of air per kelvin it is hotter: laminar flow developing between plates (Hausen's Nu at
/// constant wall temperature), with the air warming along the fins. A model of its own, not part of the flow
/// run; it rises with the flow alone, so equal flow is equal cooling.
pub fn cooling(design: &BlowerDesign, flow_m3_per_h: f64) -> f64 {
    let (_, outlet) = design.open_areas();
    let (gap, pitch) = (1.0e-3, 1.2e-3);
    let faces = 2.0 * outlet * 1e-6 / pitch * design.fin_length * 1e-3;
    let speed = flow_m3_per_h.max(0.0) / 3600.0 / (outlet * 1e-6 * gap / pitch);
    let graetz = 2.0 * gap / (design.fin_length.max(0.1) * 1e-3) * (speed * 2.0 * gap / 1.51e-5) * 0.71;
    let nusselt = 7.54 + 0.03 * graetz / (1.0 + 0.016 * graetz.det_cbrt() * graetz.det_cbrt());
    let film = nusselt * 0.026 / (2.0 * gap);
    let capacity = AIR * 1006.0 * flow_m3_per_h / 3600.0;
    if capacity <= 0.0 { 0.0 } else { capacity * (1.0 - (-film * faces / capacity).det_exp()) }
}

/// The row of a run from its report (`fan_report.json`).
pub fn row(variant: &str, design: &BlowerDesign, blockage: &Blockage, run: &RunSettings, report: &Value) -> Result<Row> {
    let number = |v: &Value| v.as_f64().filter(|v| v.is_finite());
    let plane = |name: &str| report["planes"].as_array().into_iter().flatten().find(|p| p["name"] == name);
    let Some(outlet) = plane("outlet") else {
        return Err(Error::Json("the report has no outlet".into()));
    };
    let per_hour =
        |key: &str| ["upper inlet", "lower inlet"].iter().filter_map(|n| plane(n)).map(|p| number(&p[key])).sum::<Option<f64>>().map(|q| q * 3600.0);
    let flow = per_hour("flow_m3_per_s");
    let pressure = number(&outlet["static_pressure_pa"]);
    let rotor = &report["rotor"];
    let power = number(&rotor["shaft_power_w"]);
    let drift = match (per_hour("flow_first_half_m3_per_s"), per_hour("flow_second_half_m3_per_s"), flow) {
        (Some(a), Some(b), Some(q)) if q.abs() > 1e-9 => 100.0 * (b - a) / q,
        _ => 0.0,
    };
    let sound = report["true_sound_speed"] == true;
    let halves = report["a_weighted_halves_db"].as_array();
    let noise = report["microphones"]
        .as_array()
        .into_iter()
        .flatten()
        .enumerate()
        .filter(|_| sound)
        .filter_map(|(i, m)| {
            let half = halves.and_then(|h| h.get(i));
            let apart = half.and_then(|h| Some(number(&h[1])? - number(&h[0])?)).unwrap_or(0.0);
            Some((m["name"].as_str()?.to_owned(), number(&m["a_weighted_db"])?, apart))
        })
        .collect();
    let tones = rotor["blade_tones"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|_| sound)
        .filter_map(|m| {
            let levels = m["harmonics"].as_array()?.iter().filter_map(|h| Some((number(&h["frequency_hz"])?, number(&h["level_db"])?))).collect();
            Some((m["microphone"].as_str()?.to_owned(), levels))
        })
        .collect();
    Ok(Row {
        variant: variant.into(),
        blockage: *blockage,
        rpm: run.rpm,
        fin_loss: run.fin_loss,
        cell_mm: run.cell_mm,
        flow_m3_per_h: flow,
        static_pressure_pa: pressure,
        torque_mn_m: number(&rotor["torque_n_m"]).map(|t| t * 1e3),
        shaft_power_w: power,
        efficiency_percent: match (flow, pressure, power) {
            (Some(q), Some(p), Some(w)) if w > 0.0 => Some(100.0 * q / 3600.0 * p / w),
            _ => None,
        },
        noise_dba: noise,
        blade_tones_db: tones,
        blade_passing_hz: run.rpm / 60.0 * design.blades as f64,
        valid_up_to_hz: number(&report["valid_up_to_hz"]).unwrap_or(0.0),
        cooling_w_per_k: flow.map(|q| cooling(design, q.max(0.0))),
        imbalance_percent: 100.0 * number(&report["mass_balance"]["relative"]).unwrap_or(0.0),
        drift_percent: drift,
    })
}

/// What two fans are held equal in when their noise is compared.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Equal {
    Speed,
    /// Flow, and with it the fins' cooling.
    Flow,
    StaticPressure,
}

/// By how much `other` is louder than `base` at a microphone when both give the same, dB(A), and
/// the speed `other` then turns at. Both runs must have the same blockage and fins. The fan laws
/// carry `other` to the speed: flow with it, pressure with its square, noise with
/// `50 log10` of it, or with the exponent `noise_exponent` measured on the fan.
pub fn at_equal(base: &Row, other: &Row, what: Equal, microphone: &str, noise_exponent: f64) -> Option<(f64, f64)> {
    if base.blockage != other.blockage || base.fin_loss != other.fin_loss {
        return None;
    }
    let ratio = match what {
        Equal::Speed => base.rpm / other.rpm,
        Equal::Flow => base.flow_m3_per_h? / other.flow_m3_per_h?,
        Equal::StaticPressure => (base.static_pressure_pa? / other.static_pressure_pa?).sqrt(),
    };
    if !(ratio.is_finite() && ratio > 0.0) {
        return None;
    }
    let louder = other.dba(microphone)? + 10.0 * noise_exponent * ratio.det_log10() - base.dba(microphone)?;
    Some((louder, other.rpm * ratio))
}

/// The rows' numbers (into `rows`) that no other row beats in noise, flow and power at once.
pub fn pareto(rows: &[Row]) -> Vec<usize> {
    let of = |r: &Row| Some([r.mean_dba()?, -r.flow_m3_per_h?, r.shaft_power_w?]);
    let values: Vec<Option<[f64; 3]>> = rows.iter().map(of).collect();
    let beats = |a: &[f64; 3], b: &[f64; 3]| a.iter().zip(b).all(|(x, y)| x <= y) && a != b;
    (0..rows.len()).filter(|i| values[*i].as_ref().is_some_and(|v| !values.iter().flatten().any(|o| beats(o, v)))).collect()
}

/// One variant against the original at the same blockage, speed and fins.
#[derive(Clone, Debug, PartialEq, Serialize, JsonSchema)]
pub struct Ranked {
    pub variant: String,
    /// Changes against the original: dB(A) as the mean of all microphones, percent for the rest.
    pub noise_db: f64,
    /// The same with the variant turned at the speed that gives the original's flow.
    pub noise_at_equal_flow_db: f64,
    pub flow_percent: f64,
    pub static_pressure_percent: f64,
    pub power_percent: f64,
}

/// The variants against `base`, quietest at equal flow first.
pub fn rank(base: &str, rows: &[Row], noise_exponent: f64) -> Vec<Ranked> {
    let mut out = Vec::new();
    for other in rows.iter().filter(|r| r.variant != base) {
        let same = |r: &&Row| {
            r.variant == base && r.blockage == other.blockage && r.rpm == other.rpm && r.fin_loss == other.fin_loss && r.cell_mm == other.cell_mm
        };
        let Some(first) = rows.iter().find(same) else { continue };
        let percent = |a: Option<f64>, b: Option<f64>| Some(100.0 * (b? / a? - 1.0));
        let one = || {
            let noise_db = other.mean_dba()? - first.mean_dba()?;
            let flow = other.flow_m3_per_h? / first.flow_m3_per_h?;
            Some(Ranked {
                variant: other.variant.clone(),
                noise_db,
                noise_at_equal_flow_db: noise_db - 10.0 * noise_exponent * flow.max(1e-6).det_log10(),
                flow_percent: 100.0 * (flow - 1.0),
                static_pressure_percent: percent(first.static_pressure_pa, other.static_pressure_pa)?,
                power_percent: percent(first.shaft_power_w, other.shaft_power_w)?,
            })
        };
        out.extend(one());
    }
    out.sort_by(|a, b| a.noise_at_equal_flow_db.total_cmp(&b.noise_at_equal_flow_db));
    out
}

/// The rows as a table with a heading, one line each, for a spreadsheet.
pub fn csv(rows: &[Row]) -> String {
    let mics = microphones();
    let mut out = String::from(
        "variant,inlet_blocked_percent,outlet_blocked_percent,pattern,rpm,fin_loss,cell_mm,flow_m3_per_h,flow_cfm,static_pressure_pa,torque_mn_m,shaft_power_w,efficiency_percent,cooling_w_per_k,blade_passing_hz,valid_up_to_hz,imbalance_percent,drift_percent,mean_dba",
    );
    for (name, _) in &mics {
        out.push_str(&format!(",\"{name}, dB(A)\",\"{name}, blade tones dB\""));
    }
    out.push('\n');
    let cell = |v: Option<f64>| v.map(|v| format!("{v:.4}")).unwrap_or_default();
    for r in rows {
        let b = &r.blockage;
        out.push_str(&format!("{},{},{},{},{},{},{}", r.variant, b.inlet, b.outlet, b.pattern.name(), r.rpm, r.fin_loss, r.cell_mm));
        for v in [
            r.flow_m3_per_h,
            r.cfm(),
            r.static_pressure_pa,
            r.torque_mn_m,
            r.shaft_power_w,
            r.efficiency_percent,
            r.cooling_w_per_k,
            Some(r.blade_passing_hz),
            Some(r.valid_up_to_hz),
            Some(r.imbalance_percent),
            Some(r.drift_percent),
            r.mean_dba(),
        ] {
            out.push(',');
            out.push_str(&cell(v));
        }
        for (name, _) in &mics {
            out.push_str(&format!(",{},{}", cell(r.dba(name)), cell(r.tone_db(name))));
        }
        out.push('\n');
    }
    out
}

/// Where a run stands.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum RunState {
    Waiting,
    Running,
    Done,
    Failed,
}

#[derive(Clone, Debug, PartialEq, Serialize, JsonSchema)]
pub struct RunStatus {
    pub name: String,
    pub state: RunState,
    /// Of the running one, 0 to 1.
    pub progress: f64,
    /// Why it failed: the end of the solver's message.
    #[serde(skip_serializing_if = "String::is_empty")]
    pub message: String,
}

/// A layer of a run's field: cells along x and y from the low corner, and each cell's value, none
/// where a body fills it.
#[derive(Clone, Debug, PartialEq, Serialize, JsonSchema)]
pub struct FieldLayer {
    pub across: usize,
    pub up: usize,
    /// Edge of a cell, m.
    pub cell_m: f64,
    pub values: Vec<Option<f32>>,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn some(variant: &str, dba: f64, flow: f64, power: f64) -> Row {
        Row {
            variant: variant.into(),
            blockage: Blockage::default(),
            rpm: 4000.0,
            fin_loss: 2.0,
            cell_mm: 0.25,
            flow_m3_per_h: Some(flow),
            static_pressure_pa: Some(50.0),
            torque_mn_m: Some(1.0),
            shaft_power_w: Some(power),
            efficiency_percent: None,
            noise_dba: vec![("user".into(), dba, 0.0)],
            blade_tones_db: vec![("user".into(), vec![(1000.0, 20.0), (2000.0, 20.0)])],
            blade_passing_hz: 1000.0,
            valid_up_to_hz: 10_000.0,
            cooling_w_per_k: None,
            imbalance_percent: 0.0,
            drift_percent: 0.0,
        }
    }

    #[test]
    fn a_case_has_the_fan_in_its_domain() {
        let design = BlowerDesign::default();
        let case = case(&design, &Blockage { inlet: 25.0, outlet: 50.0, ..Default::default() }, &RunSettings::default()).unwrap();
        let cells: Vec<f64> = case["dimensions"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
        let size: Vec<f64> = cells.iter().map(|n| n * 0.25e-3).collect();
        for body in case["bodies"].as_array().unwrap().iter().chain(case["rotor"]["bodies"].as_array().unwrap()) {
            for v in body["vertices"].as_array().unwrap() {
                for a in 0..3 {
                    let x = v[a].as_f64().unwrap();
                    assert!(x > 0.0025 && x < size[a] - 0.0025);
                }
            }
        }
        assert!(self::case(&design, &Blockage::default(), &RunSettings { cell_mm: 0.6, ..Default::default() }).is_err());
        assert!(self::case(&design, &Blockage::default(), &RunSettings { rpm: f64::NAN, ..Default::default() }).is_err());
    }

    #[test]
    fn a_plan_holds_every_combination_once() {
        let mut plan = Plan::new("study", blower::variants(&BlowerDesign::default())).unwrap();
        let quick = RunSettings { noise: false, ..Default::default() };
        let matrix = Matrix { variants: vec!["baseline".into(), "combined".into()], patterns: BlockPattern::ALL.to_vec(), ..Matrix::blockages() };
        // Sixteen combinations, the open one the same in all three patterns.
        assert_eq!(plan.add(&matrix, &quick).unwrap().len(), 2 * (15 * 3 + 1));
        assert_eq!(plan.add(&Matrix::blockages(), &quick).unwrap().len(), (plan.variants.len() - 2) * 16);
        assert!(plan.add(&Matrix { variants: vec!["no such".into()], ..Default::default() }, &quick).is_err());
        let again: Plan = serde_json::from_str(&serde_json::to_string(&plan).unwrap()).unwrap();
        assert_eq!(again, plan);
        again.check().unwrap();
        let mut bad = again.clone();
        bad.runs[0].name = "../../x".into();
        assert!(bad.check().is_err());
        // A quick run at half the speed takes as many steps a turn.
        let work = |rpm: f64, noise: bool| {
            let mut p = Plan::new("s", blower::variants(&BlowerDesign::default())).unwrap();
            p.add(&Matrix { variants: vec!["baseline".into()], rpm: vec![rpm], ..Default::default() }, &RunSettings { noise, ..Default::default() })
                .unwrap();
            p.work(&p.runs[0]).unwrap()
        };
        assert!((work(2000.0, false) / work(4000.0, false) - 1.0).abs() < 1e-9);
        assert!((work(2000.0, true) / work(4000.0, true) - 2.0).abs() < 1e-9 && work(4000.0, true) > 3.0 * work(4000.0, false));
    }

    #[test]
    fn levels_add_as_energies() {
        let r = some("a", 30.0, 5.0, 0.3);
        assert!((r.mean_dba().unwrap() - 30.0).abs() < 1e-9);
        assert!((r.tone_db("user").unwrap() - 23.0103).abs() < 1e-3);
    }

    #[test]
    fn more_flow_is_worth_noise() {
        let (a, b) = (some("baseline", 30.0, 5.0, 0.3), some("b", 30.0, 5.5, 0.3));
        let (louder, rpm) = at_equal(&a, &b, Equal::Flow, "user", 5.0).unwrap();
        assert!((louder + 50.0 * 1.1f64.det_log10()).abs() < 1e-9 && (rpm - 4000.0 / 1.1).abs() < 1e-6);
        assert_eq!(at_equal(&a, &b, Equal::Speed, "user", 5.0).unwrap().0, 0.0);
        let ranked = rank("baseline", &[a.clone(), b.clone(), some("c", 33.0, 5.0, 0.3)], 5.0);
        assert_eq!(ranked.iter().map(|r| r.variant.as_str()).collect::<Vec<_>>(), ["b", "c"]);
        assert_eq!(pareto(&[a, b, some("c", 28.0, 4.0, 0.3)]), [1, 2]);
    }

    #[test]
    fn the_table_has_as_many_cells_in_every_line() {
        let text = csv(&[some("a", 30.0, 5.0, 0.3)]);
        let count = |line: &str| {
            let mut quoted = false;
            1 + line
                .chars()
                .filter(|c| {
                    if *c == '"' {
                        quoted = !quoted;
                    }
                    *c == ',' && !quoted
                })
                .count()
        };
        let lines: Vec<usize> = text.lines().map(count).collect();
        assert_eq!(lines[0], lines[1]);
    }

    /// More flow cools more, up to what the fins can give.
    #[test]
    fn cooling_rises_with_flow_and_levels_off() {
        let d = BlowerDesign::default();
        let q: Vec<f64> = [1.0, 2.0, 4.0, 8.0, 1000.0].iter().map(|f| cooling(&d, *f)).collect();
        assert!(q.windows(2).all(|w| w[1] > w[0]));
        assert!(q[1] / q[0] > 1.1 && q[1] / q[0] < 2.0);
        assert_eq!(cooling(&d, 0.0), 0.0);
    }
}
