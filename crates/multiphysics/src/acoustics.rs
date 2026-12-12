//! Sound around and inside the loaded model: an `acoustic_fdtd3d` case built from the design's
//! bodies, with sound sources and microphones placed at points of the design (mm).
//!
//! The case is the companion's (`acoustic_fdtd3d_v1`): a grid of cubes over the domain, the
//! bodies as closed triangle surfaces in metres, the sources and microphones at points of the
//! domain. The tessellation is the solver's input only; which cells are solid is the solver's
//! rasterisation, reported with the run. Results are read from the run's report
//! (`acoustics_report.json`), its microphone pressures (`microphones.csv`) and the level maps
//! (`acoustics.vti`, `acoustics_bands.vti`).
use std::collections::{BTreeMap, BTreeSet};

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::case_scene::{self, part_name};
use crate::model::{Analysis, Built, ModelInput, ModelLink, cell_scale};
use crate::{Error, Result};
use cad_geom::det::DetMath as _;

/// The companion solver of these studies.
pub const SOLVER: &str = "acoustic_fdtd3d";
/// The template an acoustic study starts from.
pub const TEMPLATE: &str = "acoustic-room";
/// The most cells of an acoustic grid (64³).
pub const MAX_CELLS: u64 = 262_144;
/// Cells along the longest side of an automatic grid.
pub const AUTOMATIC_AXIS_CELLS: f64 = 64.0;
pub const MAX_SOURCES: usize = 8;
pub const MAX_MICROPHONES: usize = 32;
pub const MAX_MAP_FREQUENCIES: usize = 4;
/// The companion's limits on one run (see its `acoustic3d` module).
pub const MAX_STEPS: f64 = 100_000.0;
pub const MAX_CELL_STEPS: f64 = 6.0e9;
pub const MAX_TRACE_VALUES: f64 = 250_000.0;
/// Cells per wavelength for a frequency to count as resolved.
pub const CELLS_PER_WAVELENGTH: f64 = 10.0;
/// The sides of the domain, as the case names them (x low/high, y low/high, z low/high).
pub const SIDES: [&str; 6] = ["left", "right", "bottom", "top", "front", "back"];
/// The reference pressure of sound pressure levels, Pa.
pub const P_REF: f64 = 20e-6;

fn air_speed() -> f64 {
    343.0
}
fn air_density() -> f64 {
    1.204
}
fn default_duration() -> f64 {
    0.05
}

/// What a source sends out; its level is its free-field level one metre away.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum SoundSignal {
    /// A sine at one frequency; the level is its rms level.
    Tone { frequency_hz: f64 },
    /// Random noise even in power between two frequencies; the level is its rms level.
    Noise {
        low_hz: f64,
        high_hz: f64,
        #[serde(default)]
        seed: u64,
    },
    /// One short pulse centred on a frequency; the level is its peak.
    Pulse { frequency_hz: f64 },
    /// A sine whose frequency rises linearly over the run; the level is its rms level.
    Sweep { from_hz: f64, to_hz: f64 },
}

impl SoundSignal {
    /// The frequency a level map of this source is made at, if it has one.
    pub fn frequency_hz(&self) -> Option<f64> {
        match self {
            Self::Tone { frequency_hz } | Self::Pulse { frequency_hz } => Some(*frequency_hz),
            Self::Noise { .. } | Self::Sweep { .. } => None,
        }
    }

    fn frequencies(&self) -> Vec<f64> {
        match self {
            Self::Tone { frequency_hz } | Self::Pulse { frequency_hz } => vec![*frequency_hz],
            Self::Noise { low_hz, high_hz, .. } => vec![*low_hz, *high_hz],
            Self::Sweep { from_hz, to_hz } => vec![*from_hz, *to_hz],
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelSoundSource {
    pub name: String,
    /// Where it is in the design, mm.
    pub point_mm: [f64; 3],
    /// Sound pressure level one metre away in free field, dB re 20 µPa.
    pub level_db: f64,
    pub signal: SoundSignal,
    /// When it starts, s.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub delay_s: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelMicrophone {
    pub name: String,
    /// Where it is in the design, mm.
    pub point_mm: [f64; 3],
}

fn is_zero(v: &f64) -> bool {
    *v == 0.0
}

/// The sound of a study of the model.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelAcoustics {
    #[serde(default = "air_speed")]
    pub sound_speed_m_per_s: f64,
    #[serde(default = "air_density")]
    pub density_kg_per_m3: f64,
    /// How long the run simulates, s.
    #[serde(default = "default_duration")]
    pub duration_s: f64,
    /// Levels and spectra are measured from this time on, s.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub analysis_start_s: f64,
    /// The fraction of sound energy the bodies' walls absorb, 0 (rigid) to 0.99.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub wall_absorption: f64,
    /// Absorption of single bodies (by name), in place of `wall_absorption`.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub body_absorption: BTreeMap<String, f64>,
    /// Sides of the domain that are rigid walls (a floor); the others let sound out.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub rigid_sides: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub sources: Vec<ModelSoundSource>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub microphones: Vec<ModelMicrophone>,
    /// Frequencies a level map is made at; none: the sources' tone and pulse frequencies.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub map_frequencies_hz: Vec<f64>,
}

impl Default for ModelAcoustics {
    fn default() -> Self {
        Self {
            sound_speed_m_per_s: air_speed(),
            density_kg_per_m3: air_density(),
            duration_s: default_duration(),
            analysis_start_s: 0.0,
            wall_absorption: 0.0,
            body_absorption: BTreeMap::new(),
            rigid_sides: Vec::new(),
            sources: Vec::new(),
            microphones: Vec::new(),
            map_frequencies_hz: Vec::new(),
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

impl ModelAcoustics {
    /// The settings alone; where the points fall is checked when the case is built.
    pub fn validate(&self) -> Result<()> {
        if !(self.sound_speed_m_per_s.is_finite() && (1.0..=20_000.0).contains(&self.sound_speed_m_per_s)) {
            return Err(bad("the speed of sound is 1 to 20000 m/s"));
        }
        if !(self.density_kg_per_m3.is_finite() && (1e-3..=30_000.0).contains(&self.density_kg_per_m3)) {
            return Err(bad("the density is 0.001 to 30000 kg/m³"));
        }
        if !(self.duration_s.is_finite() && self.duration_s > 0.0 && self.duration_s <= 10.0) {
            return Err(bad("the run lasts more than 0 s and at most 10 s"));
        }
        if !(self.analysis_start_s.is_finite() && self.analysis_start_s >= 0.0 && self.analysis_start_s < self.duration_s) {
            return Err(bad("levels are measured from a time between 0 s and the end of the run"));
        }
        let absorption = |a: f64| a.is_finite() && (0.0..=0.99).contains(&a);
        if !absorption(self.wall_absorption) {
            return Err(bad("wall absorption is 0 to 0.99"));
        }
        if self.body_absorption.len() > crate::model::MAX_BODIES {
            return Err(bad("too many bodies with their own absorption"));
        }
        for (body, a) in &self.body_absorption {
            if !name_ok(body) || !absorption(*a) {
                return Err(bad(format!("{body}: absorption is 0 to 0.99")));
            }
        }
        let mut sides = BTreeSet::new();
        for side in &self.rigid_sides {
            if !SIDES.contains(&side.as_str()) || !sides.insert(side) {
                return Err(bad(format!("{side} is not a side of the domain (left, right, bottom, top, front, back) or is named twice")));
            }
        }
        if self.sources.len() > MAX_SOURCES {
            return Err(bad(format!("at most {MAX_SOURCES} sound sources")));
        }
        if self.microphones.len() > MAX_MICROPHONES {
            return Err(bad(format!("at most {MAX_MICROPHONES} microphones")));
        }
        if self.map_frequencies_hz.len() > MAX_MAP_FREQUENCIES {
            return Err(bad(format!("at most {MAX_MAP_FREQUENCIES} map frequencies")));
        }
        if self.map_frequencies_hz.iter().any(|f| !(f.is_finite() && *f > 0.0 && *f <= 1e6)) {
            return Err(bad("map frequencies are more than 0 Hz and at most 1 MHz"));
        }
        let mut names = BTreeSet::new();
        for s in &self.sources {
            if !name_ok(&s.name) || !names.insert(s.name.as_str()) {
                return Err(bad("sound sources need different names of 1 to 80 characters"));
            }
            if !point_ok(&s.point_mm) {
                return Err(bad(format!("{}: the point is not a finite point", s.name)));
            }
            if !(s.level_db.is_finite() && (-20.0..=200.0).contains(&s.level_db)) {
                return Err(bad(format!("{}: the level is -20 to 200 dB", s.name)));
            }
            if !(s.delay_s.is_finite() && s.delay_s >= 0.0 && s.delay_s < self.duration_s) {
                return Err(bad(format!("{}: the source starts within the run", s.name)));
            }
            let frequencies = s.signal.frequencies();
            if frequencies.iter().any(|f| !(f.is_finite() && *f > 0.0 && *f <= 1e6)) {
                return Err(bad(format!("{}: frequencies are more than 0 Hz and at most 1 MHz", s.name)));
            }
            if let SoundSignal::Noise { low_hz, high_hz, .. } = s.signal
                && low_hz >= high_hz
            {
                return Err(bad(format!("{}: the noise's low frequency is under its high one", s.name)));
            }
        }
        names.clear();
        for m in &self.microphones {
            if !name_ok(&m.name) || !names.insert(m.name.as_str()) {
                return Err(bad("microphones need different names of 1 to 80 characters"));
            }
            if !point_ok(&m.point_mm) {
                return Err(bad(format!("{}: the point is not a finite point", m.name)));
            }
        }
        Ok(())
    }

    /// The companion's time step for cells of `cell_m`: its stable step rounded down to a whole
    /// sample rate.
    pub fn time_step(&self, cell_m: f64) -> f64 {
        let stable = 0.95 * cell_m / (self.sound_speed_m_per_s * 3f64.sqrt());
        1.0 / (1.0 / stable).ceil()
    }

    /// Up to which frequency cells of `cell_m` resolve sound.
    pub fn limit_hz(&self, cell_m: f64) -> f64 {
        self.sound_speed_m_per_s / (CELLS_PER_WAVELENGTH * cell_m)
    }
}

/// Whether a study's case is an acoustic one.
pub fn is_acoustic(case: &Value) -> bool {
    case.get("solver").and_then(Value::as_str) == Some(SOLVER)
}

/// Build the acoustic case of `link` from the design's bodies.
pub fn build(base: &Value, link: &ModelLink, input: &ModelInput) -> Result<Built> {
    link.validate()?;
    if !is_acoustic(base) {
        return Err(bad("an acoustic study needs an acoustic_fdtd3d case"));
    }
    let acoustics = link.acoustics.clone().unwrap_or_default();
    acoustics.validate()?;
    let mut notes = Vec::new();
    let mut issues = Vec::new();
    let margin = match link.analysis {
        Analysis::Internal => 0.0,
        Analysis::External => link.margin_mm,
    };
    let [low, high] = input.bounds_mm;
    if (0..3).any(|a| !(low[a].is_finite() && high[a].is_finite() && high[a] > low[a])) {
        return Err(bad("the bodies have no extent along every axis"));
    }
    let origin = low.map(|v| v - margin);
    let extent = [0, 1, 2].map(|a| high[a] - low[a] + 2.0 * margin);
    // The cell: the typed one, or the largest of the longest side over 64 and what keeps the
    // grid under its cell limit, scaled by the mesh level.
    let longest = extent.iter().cloned().fold(0.0, f64::max);
    let volume: f64 = extent.iter().product();
    let budget = (volume / MAX_CELLS as f64).det_cbrt();
    let mut cell_mm = match link.cell_mm {
        Some(cell) => cell,
        None => (longest / AUTOMATIC_AXIS_CELLS).max(budget) * link.mesh_level.map_or(1.0, cell_scale),
    };
    if !(cell_mm.is_finite() && cell_mm > 0.0) {
        return Err(bad("the cell size is more than 0 mm"));
    }
    let cells_of = |cell: f64| [0, 1, 2].map(|a| ((extent[a] / cell - 1e-9).ceil() as u64).max(2));
    let mut dimensions = cells_of(cell_mm);
    let count = |d: [u64; 3]| d.iter().product::<u64>();
    if count(dimensions) > MAX_CELLS {
        if link.cell_mm.is_some() {
            return Err(Error::Limit(format!(
                "{} cells of {cell_mm} mm fill the domain; the limit is {MAX_CELLS} (64³): use larger cells",
                count(dimensions)
            )));
        }
        let mut guard = 0;
        while count(dimensions) > MAX_CELLS && guard < 200 {
            cell_mm *= 1.02;
            dimensions = cells_of(cell_mm);
            guard += 1;
        }
    }
    let cell_m = cell_mm / 1000.0;
    let size_mm = [0, 1, 2].map(|a| dimensions[a] as f64 * cell_mm);
    // The bodies, in metres from the domain's low corner.
    let objects = case_scene::parse_obj(&input.obj)?;
    let mut bodies = Vec::new();
    let mut names = BTreeSet::new();
    for object in &objects {
        let name = part_name(&object.name);
        if !names.insert(name.clone()) {
            return Err(bad(format!("two bodies become {name}; rename one in the CAD model")));
        }
        let vertices: Vec<[f64; 3]> = object.vertices.iter().map(|p| [0, 1, 2].map(|a| (p[a] - origin[a]) / 1000.0)).collect();
        bodies.push(json!({"name": name, "vertices": vertices, "triangles": object.triangles}));
    }
    let mut body_absorption = serde_json::Map::new();
    for (body, a) in &acoustics.body_absorption {
        let name = part_name(body);
        if !names.contains(&name) {
            issues.push(format!("{body} has its own absorption but is not one of the study's bodies"));
            continue;
        }
        body_absorption.insert(name, json!(a));
    }
    let inside = |p: &[f64; 3]| (0..3).all(|a| p[a] >= origin[a] && p[a] <= origin[a] + size_mm[a]);
    let to_case = |p: &[f64; 3]| [0, 1, 2].map(|a| (p[a] - origin[a]) / 1000.0);
    let limit = acoustics.limit_hz(cell_m);
    let mut sources = Vec::new();
    for s in &acoustics.sources {
        if !inside(&s.point_mm) {
            issues.push(format!("the sound source {} is outside the study's domain", s.name));
        }
        if s.signal.frequencies().iter().any(|f| *f > limit) {
            notes.push(format!("{} sends sound above the {limit:.0} Hz the grid resolves; smaller cells resolve more", s.name));
        }
        sources.push(json!({"name": s.name, "position_m": to_case(&s.point_mm), "level_db": s.level_db, "signal": s.signal, "delay_s": s.delay_s}));
    }
    let mut microphones = Vec::new();
    for m in &acoustics.microphones {
        if !inside(&m.point_mm) {
            issues.push(format!("the microphone {} is outside the study's domain", m.name));
        }
        microphones.push(json!({"name": m.name, "position_m": to_case(&m.point_mm)}));
    }
    if acoustics.sources.is_empty() {
        notes.push("add a sound source before running".into());
    }
    let mut maps = acoustics.map_frequencies_hz.clone();
    if maps.is_empty() {
        for f in acoustics.sources.iter().filter_map(|s| s.signal.frequency_hz()) {
            if f <= limit && !maps.iter().any(|m: &f64| (m - f).abs() < 1e-9) && maps.len() < MAX_MAP_FREQUENCIES {
                maps.push(f);
            }
        }
    }
    let dt = acoustics.time_step(cell_m);
    let steps = (acoustics.duration_s / dt).ceil();
    let cells = count(dimensions) as f64;
    if maps.iter().any(|f| *f >= 0.5 / dt) {
        issues.push("a map frequency is above half the sample rate".into());
    }
    if steps > MAX_STEPS {
        issues.push(format!("the run takes {steps:.0} steps; at most {MAX_STEPS:.0}: shorten it or use larger cells"));
    } else if cells * steps > MAX_CELL_STEPS {
        issues.push(format!("{cells:.0} cells for {steps:.0} steps is more work than one run may take: shorten it or use larger cells"));
    }
    if acoustics.microphones.len() as f64 * steps > MAX_TRACE_VALUES {
        issues.push(format!(
            "{} microphones over {steps:.0} samples is too many values: use fewer microphones or a shorter run",
            acoustics.microphones.len()
        ));
    }
    notes.push(format!(
        "{} × {} × {} cells of {cell_mm:.2} mm: sound up to {limit:.0} Hz, sampled at {:.0} Hz",
        dimensions[0],
        dimensions[1],
        dimensions[2],
        1.0 / dt
    ));
    let mut case = base.clone();
    if let Some(object) = case.as_object_mut() {
        object.insert("solver".into(), json!(SOLVER));
        object.insert("dimensions".into(), json!(dimensions));
        object.insert("cell_m".into(), json!(cell_m));
        object.insert("sound_speed_m_per_s".into(), json!(acoustics.sound_speed_m_per_s));
        object.insert("density_kg_per_m3".into(), json!(acoustics.density_kg_per_m3));
        object.insert("duration_s".into(), json!(acoustics.duration_s));
        object.insert("analysis_start_s".into(), json!(acoustics.analysis_start_s));
        object.insert("rigid_sides".into(), json!(acoustics.rigid_sides));
        object.insert("wall_absorption".into(), json!(acoustics.wall_absorption));
        object.insert("body_absorption".into(), Value::Object(body_absorption));
        object.insert("bodies".into(), Value::Array(bodies));
        object.insert("sources".into(), Value::Array(sources));
        object.insert("microphones".into(), Value::Array(microphones));
        object.insert("map_frequencies_hz".into(), json!(maps));
    }
    if let Err(error) = crate::validate_case(&case) {
        issues.push(error.to_string());
    }
    Ok(Built {
        case,
        digest: input.digest(link)?,
        origin_mm: origin,
        placed: Vec::new(),
        // The solver decides which cells are solid; its report holds the count.
        solid_fraction: 1.0,
        fluid_regions: 1,
        notes,
        issues,
    })
}

// ---------------------------------------------------------------- results

/// A microphone's analysis, as the run's report gives it.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct MicrophoneResult {
    pub name: String,
    pub position_m: [f64; 3],
    pub rms_pa: f64,
    pub spl_db: f64,
    pub a_weighted_db: f64,
    pub peak_pa: f64,
    pub peak_spl_db: f64,
    pub peaks: Vec<SpectralPeak>,
    pub bands: Vec<BandLevel>,
    pub spectrum: SpectrumCurve,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct SpectralPeak {
    pub frequency_hz: f64,
    pub level_db: f64,
    /// Width between the points 3 dB under the peak, Hz.
    #[serde(default)]
    pub bandwidth_hz: f64,
    /// Quality factor (frequency over bandwidth); a resonance rings longer the higher it is.
    #[serde(default)]
    pub q: f64,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct BandLevel {
    pub centre_hz: f64,
    pub level_db: f64,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct SpectrumCurve {
    pub frequency_hz: Vec<f64>,
    pub level_db: Vec<f64>,
}

/// A loud point of the field, in the design (mm).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct LoudPoint {
    pub point_mm: [f64; 3],
    pub spl_db: f64,
    /// The map frequency it is loudest at, when the point is a map's loudest.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub frequency_hz: Option<f64>,
}

/// What an acoustic run found.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct AcousticResult {
    pub sample_rate_hz: f64,
    pub valid_up_to_hz: f64,
    pub cell_mm: f64,
    pub microphones: Vec<MicrophoneResult>,
    /// The loudest points of the field away from the sources, loudest first.
    pub loudest: Vec<LoudPoint>,
    /// The loudest point at each map frequency.
    pub map_loudest: Vec<LoudPoint>,
    pub notes: Vec<String>,
}

fn number(value: &Value, key: &str) -> Result<f64> {
    value.get(key).and_then(Value::as_f64).filter(|v| v.is_finite()).ok_or_else(|| bad(format!("the acoustic report has no {key}")))
}

fn point(value: &Value) -> Option<[f64; 3]> {
    let a = value.as_array()?;
    if a.len() != 3 {
        return None;
    }
    let v: Vec<f64> = a.iter().filter_map(Value::as_f64).filter(|v| v.is_finite()).collect();
    (v.len() == 3).then(|| [v[0], v[1], v[2]])
}

/// Read a run's `acoustics_report.json`; points come back in the design (mm) from `origin_mm`.
pub fn read_report(text: &str, origin_mm: [f64; 3]) -> Result<AcousticResult> {
    let report = crate::parse_json(text)?;
    let to_mm = |p: [f64; 3]| [0, 1, 2].map(|a| origin_mm[a] + p[a] * 1000.0);
    // Microphone positions stay the domain's (m); the study holds their design points.
    let microphones: Vec<MicrophoneResult> = serde_json::from_value(report.get("microphones").cloned().unwrap_or(Value::Array(vec![])))
        .map_err(|e| bad(format!("the acoustic report's microphones: {e}")))?;
    let field = report.get("field").cloned().unwrap_or(Value::Null);
    let loud = |rows: Option<&Value>, frequency: bool| -> Vec<LoudPoint> {
        rows.and_then(Value::as_array)
            .into_iter()
            .flatten()
            .filter_map(|row| {
                Some(LoudPoint {
                    point_mm: to_mm(point(row.get("position_m")?)?),
                    spl_db: row.get("spl_db")?.as_f64()?,
                    frequency_hz: if frequency { row.get("frequency_hz").and_then(Value::as_f64) } else { None },
                })
            })
            .collect()
    };
    Ok(AcousticResult {
        sample_rate_hz: number(&report, "sample_rate_hz")?,
        valid_up_to_hz: number(&report, "valid_up_to_hz")?,
        cell_mm: number(&report, "cell_m")? * 1000.0,
        microphones,
        loudest: loud(field.get("loudest_points"), false),
        map_loudest: loud(field.get("map_loudest"), true),
        notes: report.get("notes").and_then(Value::as_array).into_iter().flatten().filter_map(Value::as_str).map(str::to_owned).collect(),
    })
}

/// One microphone's pressures (Pa) from a run's `microphones.csv`, with the sample rate.
pub fn microphone_trace(csv: &str, microphone: &str) -> Result<(Vec<f64>, f64)> {
    let mut lines = csv.lines();
    let header: Vec<&str> = lines.next().ok_or_else(|| bad("the microphones' file is empty"))?.split(',').collect();
    let column =
        header.iter().position(|h| *h == microphone).filter(|c| *c > 0).ok_or_else(|| bad(format!("the run has no microphone {microphone}")))?;
    let mut times = Vec::new();
    let mut values = Vec::new();
    for line in lines {
        let cells: Vec<&str> = line.split(',').collect();
        let read = |i: usize| cells.get(i).and_then(|c| c.trim().parse::<f64>().ok()).filter(|v| v.is_finite());
        let (Some(t), Some(v)) = (read(0), read(column)) else { return Err(bad("the microphones' file has a row that is not numbers")) };
        times.push(t);
        values.push(v);
    }
    if values.len() < 2 {
        return Err(bad("the microphone has fewer than two samples"));
    }
    let dt = (times[times.len() - 1] - times[0]) / (times.len() - 1) as f64;
    if !(dt.is_finite() && dt > 0.0) {
        return Err(bad("the microphones' times do not advance"));
    }
    Ok((values, (1.0 / dt).round()))
}

/// The most samples a WAV file is written with.
pub const MAX_WAV_SAMPLES: usize = 10_000_000;

/// A mono 16-bit PCM WAV of `samples` (Pa) at `rate` Hz, `full_scale_pa` at full scale
/// (none: the loudest sample at 0.9 of full scale). Returns the bytes and the scale used.
pub fn wav(samples: &[f64], rate: f64, full_scale_pa: Option<f64>) -> Result<(Vec<u8>, f64)> {
    if samples.is_empty() || samples.len() > MAX_WAV_SAMPLES || samples.iter().any(|v| !v.is_finite()) {
        return Err(bad(format!("a WAV file holds 1 to {MAX_WAV_SAMPLES} finite samples")));
    }
    if !(rate.is_finite() && (1.0..=1_000_000.0).contains(&rate)) {
        return Err(bad("the sample rate is 1 Hz to 1 MHz"));
    }
    let loudest = samples.iter().fold(0.0f64, |a, v| a.max(v.abs()));
    let scale = match full_scale_pa {
        Some(s) if s.is_finite() && s > 0.0 => s,
        Some(_) => return Err(bad("the full-scale pressure is more than 0 Pa")),
        None if loudest > 0.0 => loudest / 0.9,
        None => 1.0,
    };
    let rate = rate.round() as u32;
    let data = (samples.len() * 2) as u32;
    let mut out = Vec::with_capacity(44 + samples.len() * 2);
    out.extend_from_slice(b"RIFF");
    out.extend_from_slice(&(36 + data).to_le_bytes());
    out.extend_from_slice(b"WAVEfmt ");
    out.extend_from_slice(&16u32.to_le_bytes());
    out.extend_from_slice(&1u16.to_le_bytes()); // PCM
    out.extend_from_slice(&1u16.to_le_bytes()); // mono
    out.extend_from_slice(&rate.to_le_bytes());
    out.extend_from_slice(&(rate * 2).to_le_bytes());
    out.extend_from_slice(&2u16.to_le_bytes());
    out.extend_from_slice(&16u16.to_le_bytes());
    out.extend_from_slice(b"data");
    out.extend_from_slice(&data.to_le_bytes());
    for v in samples {
        let s = (v / scale * 32767.0).round().clamp(-32768.0, 32767.0) as i16;
        out.extend_from_slice(&s.to_le_bytes());
    }
    Ok((out, scale))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::ModelInput;

    /// A 100 mm cube from the origin, as the OBJ export writes it.
    fn cube() -> ModelInput {
        let mut obj = String::from("o Box\n");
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

    fn link(acoustics: ModelAcoustics) -> ModelLink {
        ModelLink { analysis: Analysis::External, margin_mm: 100.0, acoustics: Some(acoustics), ..Default::default() }
    }

    fn sound() -> ModelAcoustics {
        ModelAcoustics {
            sources: vec![ModelSoundSource {
                name: "fan".into(),
                point_mm: [-50.0, 50.0, 50.0],
                level_db: 85.0,
                signal: SoundSignal::Tone { frequency_hz: 800.0 },
                delay_s: 0.0,
            }],
            microphones: vec![ModelMicrophone { name: "ear".into(), point_mm: [150.0, 50.0, 50.0] }],
            rigid_sides: vec!["bottom".into()],
            ..Default::default()
        }
    }

    #[test]
    fn the_case_holds_the_bodies_sources_and_microphones_in_the_domain() {
        let built = build(&base(), &link(sound()), &cube()).unwrap();
        assert!(built.issues.is_empty(), "{:?}", built.issues);
        let case = &built.case;
        assert_eq!(case["solver"], SOLVER);
        // 300 mm across, 64 cells along the longest side.
        assert_eq!(case["dimensions"], json!([64, 64, 64]));
        assert!((case["cell_m"].as_f64().unwrap() - 0.3 / 64.0).abs() < 1e-12);
        assert_eq!(built.origin_mm, [-100.0; 3]);
        // Points in metres from the domain's low corner.
        assert_eq!(case["sources"][0]["position_m"], json!([0.05, 0.15, 0.15]));
        assert_eq!(case["microphones"][0]["position_m"], json!([0.25, 0.15, 0.15]));
        assert_eq!(case["bodies"][0]["vertices"][0], json!([0.1, 0.1, 0.1]));
        // The tone becomes the level map's frequency; the floor is rigid.
        assert_eq!(case["map_frequencies_hz"], json!([800.0]));
        assert_eq!(case["rigid_sides"], json!(["bottom"]));
        assert_eq!(crate::airflow::requirements(case), vec![crate::airflow::ACOUSTIC_FDTD3D]);
        assert!(crate::validate_case(case).is_ok());
    }

    #[test]
    fn the_grid_stays_within_64_cubed_and_a_typed_cell_too_small_is_refused() {
        let mut l = link(sound());
        l.mesh_level = Some(7);
        let built = build(&base(), &l, &cube()).unwrap();
        let cells: u64 = built.case["dimensions"].as_array().unwrap().iter().map(|v| v.as_u64().unwrap()).product();
        assert!(cells <= MAX_CELLS, "{cells}");
        let mut l = link(sound());
        l.cell_mm = Some(1.0);
        assert!(matches!(build(&base(), &l, &cube()), Err(Error::Limit(_))));
    }

    #[test]
    fn points_outside_the_domain_and_bad_settings_are_refused() {
        let mut a = sound();
        a.microphones[0].point_mm = [5000.0, 0.0, 0.0];
        let built = build(&base(), &link(a), &cube()).unwrap();
        assert!(built.issues.iter().any(|i| i.contains("ear")), "{:?}", built.issues);
        for edit in [
            (|a: &mut ModelAcoustics| a.wall_absorption = 1.0) as fn(&mut ModelAcoustics),
            |a| a.rigid_sides = vec!["up".into()],
            |a| a.duration_s = f64::NAN,
            |a| a.sources[0].level_db = 1e9,
            |a| a.sources[0].signal = SoundSignal::Noise { low_hz: 900.0, high_hz: 100.0, seed: 0 },
            |a| a.microphones.push(a.microphones[0].clone()),
            |a| a.map_frequencies_hz = vec![1.0; 5],
        ] {
            let mut a = sound();
            edit(&mut a);
            assert!(build(&base(), &link(a), &cube()).is_err());
        }
        // A long run on a fine grid is more work than a run may take.
        let mut a = sound();
        a.duration_s = 10.0;
        assert!(!build(&base(), &link(a), &cube()).unwrap().issues.is_empty());
    }

    #[test]
    fn a_report_reads_back_with_points_in_the_design() {
        let text = json!({
            "sample_rate_hz": 48000.0, "valid_up_to_hz": 2000.0, "cell_m": 0.01,
            "microphones": [{"name": "ear", "position_m": [0.1, 0.2, 0.3], "rms_pa": 1.0, "spl_db": 94.0, "a_weighted_db": 90.0,
                "peak_pa": 1.4, "peak_spl_db": 97.0, "peaks": [{"frequency_hz": 343.0, "level_db": 93.0, "bandwidth_hz": 5.0, "q": 68.6}],
                "bands": [{"centre_hz": 315.0, "level_db": 93.5}], "spectrum": {"frequency_hz": [100.0], "level_db": [60.0]}}],
            "field": {"loudest_points": [{"position_m": [0.1, 0.0, 0.0], "spl_db": 100.0}],
                      "map_loudest": [{"frequency_hz": 343.0, "position_m": [0.0, 0.1, 0.0], "spl_db": 99.0}]},
            "notes": ["a note"],
        })
        .to_string();
        let r = read_report(&text, [-100.0, 0.0, 0.0]).unwrap();
        assert_eq!(r.cell_mm, 10.0);
        assert_eq!(r.microphones[0].peaks[0].q, 68.6);
        assert_eq!(r.loudest[0].point_mm, [0.0, 0.0, 0.0]);
        assert_eq!(r.map_loudest[0].frequency_hz, Some(343.0));
        assert!(read_report("{}", [0.0; 3]).is_err());
        assert!(read_report("not json", [0.0; 3]).is_err());
    }

    #[test]
    fn a_microphone_becomes_a_wav_file() {
        let csv = "time_s,a,b\n0.0e0,0.0e0,1.0e0\n2.5e-5,1.0e0,-2.0e0\n5.0e-5,-1.0e0,0.5e0\n";
        let (b, rate) = microphone_trace(csv, "b").unwrap();
        assert_eq!((b.as_slice(), rate), (&[1.0, -2.0, 0.5][..], 40000.0));
        assert!(microphone_trace(csv, "time_s").is_err() && microphone_trace(csv, "c").is_err());
        assert!(microphone_trace("time_s,a\n0,x\n1,2\n", "a").is_err());
        let (bytes, scale) = wav(&b, rate, None).unwrap();
        assert_eq!(&bytes[..4], b"RIFF");
        assert_eq!(bytes.len(), 44 + 6);
        assert_eq!(u32::from_le_bytes([bytes[24], bytes[25], bytes[26], bytes[27]]), 40000);
        assert!((scale - 2.0 / 0.9).abs() < 1e-12);
        // The loudest sample at 90 % of full scale.
        assert_eq!(i16::from_le_bytes([bytes[46], bytes[47]]), (-0.9f64 * 32767.0).round() as i16);
        assert!(wav(&[], rate, None).is_err() && wav(&[f64::NAN], rate, None).is_err() && wav(&b, rate, Some(-1.0)).is_err());
    }
}
