//! Sound in air around and inside solid bodies, in three dimensions (`acoustic_fdtd3d_v1`).
//!
//! Linear acoustics on a staggered grid of cubes: the pressure at cell centres, the particle
//! velocity on cell faces, stepped explicitly (finite differences in time and space). Solid
//! bodies are closed triangle surfaces, rasterised by cell centre (see `bodies`); the face
//! between air and a solid, and each side of the domain, is a wall of a given impedance: rigid
//! (no motion), absorbing a fraction of the sound that meets it, or, for the domain's sides by
//! default, the characteristic impedance of the air, which lets sound meeting it head-on leave.
//!
//! Each source is a point monopole whose free-field pressure one metre away is the signal its
//! level and kind describe; microphones record the pressure at a point (interpolated between the
//! air cells around it). The run writes the microphones' pressures, a report of their levels,
//! spectra, bands and peaks, and the sound pressure level of every cell as VTK image data.
//!
//! The grid resolves sound up to about `c / (10 h)` (ten cells to the wavelength); the report
//! names that limit, and content above it is dispersed by the grid.
use super::{bodies::SurfaceBody, poly::PolyMeshSpec, RunManifest};
use crate::{
    core::{fft, Vec3},
    require, Complex64, Result,
};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::{collections::BTreeMap, fmt::Write as _, path::Path};

/// The most cells (64³).
pub const MAX_CELLS: usize = 262_144;
/// The most time steps.
pub const MAX_STEPS: usize = 100_000;
/// The most cell updates of a run (cells times steps).
pub const MAX_CELL_STEPS: f64 = 6.0e9;
pub const MAX_SOURCES: usize = 8;
pub const MAX_MICROPHONES: usize = 32;
/// The most pressure values the microphones' file holds (microphones times samples).
pub const MAX_TRACE_VALUES: usize = 250_000;
/// The most frequencies a level map is made at.
pub const MAX_MAP_FREQUENCIES: usize = 4;
/// The reference pressure of sound pressure levels, Pa.
pub const P_REF: f64 = 20e-6;
/// Cells per wavelength the grid needs for a frequency to count as resolved.
pub const CELLS_PER_WAVELENGTH: f64 = 10.0;
/// The most points of a microphone's spectrum in the report.
const SPECTRUM_POINTS: usize = 400;
/// The spatial maxima the report lists.
const LOUDEST_POINTS: usize = 10;
/// The longest analysis segment of a spectrum (samples).
const SEGMENT: usize = 8192;
/// The frequency below which a source's volume flow is let go, so it holds no net flow.
const LEAK_HZ: f64 = 5.0;
const SIDES: [&str; 6] = ["left", "right", "bottom", "top", "front", "back"];

fn air_speed() -> f64 {
    343.0
}
fn air_density() -> f64 {
    1.204
}

/// What a source sends out; its level is the free-field level one metre away.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Signal {
    /// A sine at one frequency; the level is its rms level.
    Tone { frequency_hz: f64 },
    /// Random noise even in power between two frequencies; the level is its rms level.
    Noise {
        low_hz: f64,
        high_hz: f64,
        #[serde(default)]
        seed: u64,
    },
    /// One short pulse (a Ricker wavelet) centred on a frequency; the level is its peak.
    Pulse { frequency_hz: f64 },
    /// A sine whose frequency rises linearly over the run; the level is its rms level.
    Sweep { from_hz: f64, to_hz: f64 },
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SoundSource {
    pub name: String,
    /// In the domain, metres from its low corner.
    pub position_m: [f64; 3],
    /// Sound pressure level one metre away in free field, dB re 20 µPa.
    pub level_db: f64,
    pub signal: Signal,
    /// When the source starts, s.
    #[serde(default)]
    pub delay_s: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Microphone {
    pub name: String,
    pub position_m: [f64; 3],
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AcousticFdtd3dCase {
    /// Cells along x, y and z.
    pub dimensions: [usize; 3],
    /// The side of a cubic cell, m.
    pub cell_m: f64,
    #[serde(default = "air_speed")]
    pub sound_speed_m_per_s: f64,
    #[serde(default = "air_density")]
    pub density_kg_per_m3: f64,
    /// How long the run simulates, s.
    pub duration_s: f64,
    /// Levels, spectra and maps are measured from this time on, s (default 0).
    #[serde(default)]
    pub analysis_start_s: f64,
    /// Sides of the domain (`left`, `right`, `bottom`, `top`, `front`, `back`) that are rigid
    /// walls, such as a floor; the others let sound out.
    #[serde(default)]
    pub rigid_sides: Vec<String>,
    /// The fraction of sound energy the bodies' walls absorb at normal incidence, 0 (rigid) to
    /// just under 1.
    #[serde(default)]
    pub wall_absorption: f64,
    /// Per-body absorption, replacing `wall_absorption` for the bodies named.
    #[serde(default)]
    pub body_absorption: BTreeMap<String, f64>,
    #[serde(default)]
    pub bodies: Vec<SurfaceBody>,
    pub sources: Vec<SoundSource>,
    #[serde(default)]
    pub microphones: Vec<Microphone>,
    /// Frequencies at which a level map of the whole domain is made, Hz.
    #[serde(default)]
    pub map_frequencies_hz: Vec<f64>,
}

/// What a face of the grid does. A wall's outward velocity is its admittance times the air
/// cell's pressure, averaged over the step (semi-implicit, so stable at any absorption); it is
/// folded into that cell's pressure update and the face itself holds no velocity.
#[derive(Clone, Copy, PartialEq)]
enum Face {
    /// No velocity of its own: a wall or a face between two solid cells.
    Closed,
    /// Between two air cells: driven by the pressure difference.
    Open,
}

/// The admittance (1 / impedance) of a wall absorbing `alpha` of normally incident energy.
fn admittance(alpha: f64, rho_c: f64) -> f64 {
    if alpha <= 0.0 {
        return 0.0;
    }
    let r = (1.0 - alpha).max(0.0).sqrt();
    (1.0 - r) / ((1.0 + r) * rho_c)
}

/// A deterministic random sequence (SplitMix64), as Gaussian values by Box–Muller.
struct Random(u64);
impl Random {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        ((z >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
    fn gauss(&mut self) -> f64 {
        let (a, b) = (self.next(), self.next());
        (-2.0 * a.ln()).sqrt() * (std::f64::consts::TAU * b).cos()
    }
}

/// The A-weighting of a frequency, dB (IEC 61672).
pub fn a_weighting_db(f: f64) -> f64 {
    if f <= 0.0 {
        return -200.0;
    }
    let f2 = f * f;
    let ra = 12194.0f64.powi(2) * f2 * f2
        / ((f2 + 20.6f64.powi(2)) * ((f2 + 107.7f64.powi(2)) * (f2 + 737.9f64.powi(2))).sqrt() * (f2 + 12194.0f64.powi(2)));
    20.0 * ra.log10() + 2.0
}

fn db(mean_square: f64) -> f64 {
    10.0 * (mean_square.max(1e-30) / (P_REF * P_REF)).log10()
}

/// One microphone's analysis.
#[derive(Clone, Debug, Serialize)]
pub struct MicrophoneReport {
    pub name: String,
    pub position_m: [f64; 3],
    pub rms_pa: f64,
    pub spl_db: f64,
    pub a_weighted_db: f64,
    pub peak_pa: f64,
    pub peak_spl_db: f64,
    /// The strongest tones of its spectrum, loudest first.
    pub peaks: Vec<Peak>,
    /// Third-octave band levels up to the grid's limit.
    pub bands: Vec<Band>,
    pub spectrum: Spectrum,
}

/// A spectral peak: a tone or, after a pulse or sweep, a resonance.
#[derive(Clone, Debug, Serialize)]
pub struct Peak {
    pub frequency_hz: f64,
    pub level_db: f64,
    /// Width between the points 3 dB under the peak, Hz (at least one bin).
    pub bandwidth_hz: f64,
    /// Quality factor: frequency over bandwidth.
    pub q: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct Band {
    pub centre_hz: f64,
    pub level_db: f64,
}

/// Levels of a sine at each frequency (dB), so a tone reads its own level.
#[derive(Clone, Debug, Default, Serialize)]
pub struct Spectrum {
    pub frequency_hz: Vec<f64>,
    pub level_db: Vec<f64>,
}

/// The power spectrum of `x` (Welch's method, Hann windows overlapping by half): one-sided
/// mean-square per bin and the amplitude a sine at each bin would have, with the bin width.
fn welch(x: &[f64], fs: f64) -> Result<(Vec<f64>, Vec<f64>, f64)> {
    let mut n = SEGMENT;
    while n > x.len() && n > 16 {
        n /= 2;
    }
    require(x.len() >= n && n >= 16, "too few samples for a spectrum")?;
    let w: Vec<f64> = (0..n).map(|i| 0.5 - 0.5 * (std::f64::consts::TAU * i as f64 / n as f64).cos()).collect();
    let sum_w: f64 = w.iter().sum();
    let sum_w2: f64 = w.iter().map(|v| v * v).sum();
    let bins = n / 2 + 1;
    let mut power = vec![0.0; bins];
    let mut amplitude = vec![0.0; bins];
    let hop = n / 2;
    let mut segments = 0usize;
    let mut start = 0;
    let mut buffer = vec![Complex64::new(0.0, 0.0); n];
    while start + n <= x.len() {
        let mean = x[start..start + n].iter().sum::<f64>() / n as f64;
        for i in 0..n {
            buffer[i] = Complex64::new((x[start + i] - mean) * w[i], 0.0);
        }
        fft(&mut buffer, false)?;
        for k in 0..bins {
            let m2 = buffer[k].norm_sqr();
            let one_sided = if k == 0 || k == n / 2 { 1.0 } else { 2.0 };
            // Mean-square in the bin: the periodogram scaled by the window's energy.
            power[k] += one_sided * m2 / (sum_w2 * n as f64);
            amplitude[k] += 2.0 * m2.sqrt() / sum_w;
        }
        segments += 1;
        start += hop;
    }
    for k in 0..bins {
        power[k] /= segments as f64;
        amplitude[k] /= segments as f64;
    }
    Ok((power, amplitude, fs / n as f64))
}

/// The level and the A-weighted level of the sound between the lowest frequency of the analysis and `limit_hz`.
pub(super) fn levels_up_to(x: &[f64], fs: f64, limit_hz: f64) -> Result<(f64, f64)> {
    let (power, _, df) = welch(x, fs)?;
    let (mut all, mut weighted) = (0.0, 0.0);
    for (k, p) in power.iter().enumerate().skip(1) {
        let f = k as f64 * df;
        if f <= limit_hz {
            all += p;
            weighted += p * 10f64.powf(a_weighting_db(f) / 10.0);
        }
    }
    Ok((db(all), db(weighted)))
}

/// Analyse one microphone's pressures from the analysis start on.
pub(super) fn analyse(name: &str, position_m: [f64; 3], x: &[f64], fs: f64, limit_hz: f64) -> Result<MicrophoneReport> {
    let mean_square = x.iter().map(|v| v * v).sum::<f64>() / x.len().max(1) as f64;
    let peak = x.iter().fold(0.0f64, |a, v| a.max(v.abs()));
    let (power, amplitude, df) = welch(x, fs)?;
    let freq = |k: usize| k as f64 * df;
    let a_weighted = power.iter().enumerate().skip(1).map(|(k, p)| p * 10f64.powf(a_weighting_db(freq(k)) / 10.0)).sum::<f64>();
    // Peaks: local maxima of the sine-amplitude spectrum within 40 dB of the highest, below the limit.
    let top = amplitude.iter().skip(1).cloned().fold(0.0f64, f64::max);
    let mut peaks = Vec::new();
    for k in 1..amplitude.len().saturating_sub(1) {
        let (a, b, c) = (amplitude[k - 1], amplitude[k], amplitude[k + 1]);
        if b > a && b >= c && b > top * 0.01 && freq(k) <= limit_hz {
            // A parabola through the three log amplitudes places the peak between bins.
            let (la, lb, lc) = (a.max(1e-30).ln(), b.ln(), c.max(1e-30).ln());
            let d = la - 2.0 * lb + lc;
            let shift = if d.abs() > 1e-12 { (0.5 * (la - lc) / d).clamp(-0.5, 0.5) } else { 0.0 };
            let level = (lb - 0.25 * (la - lc) * shift).exp();
            // The -3 dB points, interpolated between bins on either side.
            let half = level / std::f64::consts::SQRT_2;
            let edge = |step: isize| -> f64 {
                let mut i = k as isize;
                while i + step >= 0 && ((i + step) as usize) < amplitude.len() && amplitude[(i + step) as usize] > half {
                    i += step;
                }
                let (inner, outer) = (amplitude[i as usize], amplitude.get((i + step).max(0) as usize).copied().unwrap_or(0.0));
                let t = if inner > outer { ((inner - half) / (inner - outer)).clamp(0.0, 1.0) } else { 0.0 };
                (i as f64 + step as f64 * t) * df
            };
            let frequency = (k as f64 + shift) * df;
            let bandwidth = (edge(1) - edge(-1)).max(df);
            peaks.push(Peak { frequency_hz: frequency, level_db: db(level * level / 2.0), bandwidth_hz: bandwidth, q: frequency / bandwidth });
        }
    }
    peaks.sort_by(|a, b| b.level_db.total_cmp(&a.level_db));
    peaks.truncate(5);
    // Third-octave bands (base-10 centres) whose upper edge is under the limit.
    let mut bands = Vec::new();
    for index in -20i32..=13 {
        let centre = 1000.0 * 10f64.powf(f64::from(index) / 10.0);
        let (low, high) = (centre / 10f64.powf(0.05), centre * 10f64.powf(0.05));
        if high > limit_hz || low < 2.0 * df {
            continue;
        }
        let ms: f64 = power.iter().enumerate().filter(|(k, _)| (low..high).contains(&freq(*k))).map(|(_, p)| p).sum();
        bands.push(Band { centre_hz: centre, level_db: db(ms) });
    }
    // The spectrum on a logarithmic frequency axis, the highest bin in each step kept.
    let mut spectrum = Spectrum::default();
    let (lowest, highest) = (df.max(1.0), (fs / 2.0).min(limit_hz * 1.5));
    if highest > lowest {
        let ratio = (highest / lowest).powf(1.0 / SPECTRUM_POINTS as f64);
        let mut f = lowest;
        let mut k = 1usize;
        while f < highest && k < amplitude.len() {
            let next = f * ratio;
            let mut best: Option<(usize, f64)> = None;
            while k < amplitude.len() && freq(k) < next {
                if best.is_none_or(|(_, a)| amplitude[k] > a) {
                    best = Some((k, amplitude[k]));
                }
                k += 1;
            }
            if let Some((at, a)) = best {
                spectrum.frequency_hz.push(freq(at));
                spectrum.level_db.push(db(a * a / 2.0));
            }
            f = next;
        }
    }
    Ok(MicrophoneReport {
        name: name.into(),
        position_m,
        rms_pa: mean_square.sqrt(),
        spl_db: db(mean_square),
        a_weighted_db: db(a_weighted),
        peak_pa: peak,
        peak_spl_db: db(peak * peak),
        peaks,
        bands,
        spectrum,
    })
}

/// A source's free-field pressure one metre away at each step.
fn signal(source: &SoundSource, steps: usize, dt: f64, limit_hz: f64) -> Result<Vec<f64>> {
    let rms = P_REF * 10f64.powf(source.level_db / 20.0);
    let t0 = source.delay_s;
    let tau = std::f64::consts::TAU;
    // A raised-cosine start over two periods, so a tone does not click on.
    let ramp = |t: f64, period: f64| -> f64 {
        let length = 2.0 * period;
        if t <= 0.0 {
            0.0
        } else if t >= length {
            1.0
        } else {
            0.5 - 0.5 * (std::f64::consts::PI * t / length).cos()
        }
    };
    let mut s = vec![0.0; steps];
    match &source.signal {
        Signal::Tone { frequency_hz: f } => {
            for (n, v) in s.iter_mut().enumerate() {
                let t = n as f64 * dt - t0;
                *v = std::f64::consts::SQRT_2 * rms * ramp(t, 1.0 / f) * (tau * f * t).sin();
            }
        }
        Signal::Sweep { from_hz, to_hz } => {
            let length = (steps as f64 * dt - t0).max(dt);
            let rate = (to_hz - from_hz) / length;
            for (n, v) in s.iter_mut().enumerate() {
                let t = n as f64 * dt - t0;
                let phase = tau * (from_hz * t + 0.5 * rate * t * t);
                *v = std::f64::consts::SQRT_2 * rms * ramp(t, 1.0 / from_hz) * phase.sin();
            }
        }
        Signal::Pulse { frequency_hz: f } => {
            // A Ricker wavelet centred 1.5 periods after the start, its peak the level's pressure.
            let peak = std::f64::consts::SQRT_2 * rms;
            for (n, v) in s.iter_mut().enumerate() {
                let t = n as f64 * dt - t0 - 1.5 / f;
                let a = (std::f64::consts::PI * f * t).powi(2);
                *v = peak * (1.0 - 2.0 * a) * (-a).exp();
            }
        }
        Signal::Noise { low_hz, high_hz, seed } => {
            let size = steps.next_power_of_two();
            let mut random = Random(*seed ^ 0x5EED);
            let mut buffer: Vec<Complex64> = (0..size).map(|_| Complex64::new(random.gauss(), 0.0)).collect();
            fft(&mut buffer, false)?;
            let df = 1.0 / (size as f64 * dt);
            let high = high_hz.min(limit_hz);
            for (k, v) in buffer.iter_mut().enumerate() {
                let f = k.min(size - k) as f64 * df;
                if !(f >= *low_hz && f <= high) {
                    *v = Complex64::new(0.0, 0.0);
                }
            }
            fft(&mut buffer, true)?;
            let start = (t0 / dt).ceil().max(0.0) as usize;
            let raw: Vec<f64> = buffer.iter().map(|c| c.re).collect();
            let level = (raw.iter().map(|v| v * v).sum::<f64>() / size as f64).sqrt();
            require(level > 0.0, "the noise band holds no frequency the grid resolves")?;
            for (n, v) in s.iter_mut().enumerate().skip(start) {
                *v = rms / level * raw[n - start] * ramp(n as f64 * dt - t0, 1.0 / low_hz.max(1.0));
            }
        }
    }
    Ok(s)
}

impl AcousticFdtd3dCase {
    fn check(&self) -> Result<()> {
        let [nx, ny, nz] = self.dimensions;
        require(nx >= 2 && ny >= 2 && nz >= 2, "the grid needs at least 2 cells along each axis")?;
        let cells = nx.checked_mul(ny).and_then(|v| v.checked_mul(nz)).unwrap_or(usize::MAX);
        require(cells <= MAX_CELLS, format!("the grid has {cells} cells; at most {MAX_CELLS} (64³)"))?;
        require(self.cell_m.is_finite() && self.cell_m > 1e-5 && self.cell_m < 100.0, "cell_m must be between 10 µm and 100 m")?;
        require(
            self.sound_speed_m_per_s.is_finite() && (1.0..=20_000.0).contains(&self.sound_speed_m_per_s),
            "sound_speed_m_per_s must be 1 to 20000",
        )?;
        require(
            self.density_kg_per_m3.is_finite() && (1e-3..=30_000.0).contains(&self.density_kg_per_m3),
            "density_kg_per_m3 must be 0.001 to 30000",
        )?;
        require(self.duration_s.is_finite() && self.duration_s > 0.0, "duration_s must be positive")?;
        require(
            self.analysis_start_s.is_finite() && self.analysis_start_s >= 0.0 && self.analysis_start_s < self.duration_s,
            "analysis_start_s must be at least 0 and before the end of the run",
        )?;
        for side in &self.rigid_sides {
            require(SIDES.contains(&side.as_str()), format!("{side} is not a side (left, right, bottom, top, front, back)"))?;
        }
        let absorbing = |a: f64| a.is_finite() && (0.0..0.999).contains(&a);
        require(absorbing(self.wall_absorption), "wall_absorption must be 0 to 0.999")?;
        for (name, a) in &self.body_absorption {
            require(absorbing(*a), format!("{name}: absorption must be 0 to 0.999"))?;
            require(self.bodies.iter().any(|b| &b.name == name), format!("body_absorption names {name}, which is not a body"))?;
        }
        require(!self.sources.is_empty() && self.sources.len() <= MAX_SOURCES, format!("give 1 to {MAX_SOURCES} sources"))?;
        require(self.microphones.len() <= MAX_MICROPHONES, format!("at most {MAX_MICROPHONES} microphones"))?;
        require(self.map_frequencies_hz.len() <= MAX_MAP_FREQUENCIES, format!("at most {MAX_MAP_FREQUENCIES} map frequencies"))?;
        let fs_half = 0.5 / self.time_step();
        for f in &self.map_frequencies_hz {
            require(f.is_finite() && *f > 0.0 && *f < fs_half, "map frequencies must be positive and under half the sample rate")?;
        }
        let size = [nx, ny, nz].map(|n| n as f64 * self.cell_m);
        let inside = |p: &[f64; 3]| (0..3).all(|a| p[a].is_finite() && p[a] >= 0.0 && p[a] <= size[a]);
        let mut names = std::collections::BTreeSet::new();
        for s in &self.sources {
            require(!s.name.is_empty() && s.name.len() <= 80 && names.insert(s.name.clone()), "sources need unique names of 1 to 80 characters")?;
            require(inside(&s.position_m), format!("source {} is outside the domain", s.name))?;
            require(s.level_db.is_finite() && (-20.0..=200.0).contains(&s.level_db), format!("source {}: level_db must be -20 to 200", s.name))?;
            require(
                s.delay_s.is_finite() && s.delay_s >= 0.0 && s.delay_s < self.duration_s,
                format!("source {}: delay_s must be within the run", s.name),
            )?;
            let positive = |f: f64| f.is_finite() && f > 0.0 && f < fs_half;
            let ok = match &s.signal {
                Signal::Tone { frequency_hz } | Signal::Pulse { frequency_hz } => positive(*frequency_hz),
                Signal::Noise { low_hz, high_hz, .. } => positive(*low_hz) && positive(*high_hz) && low_hz < high_hz,
                Signal::Sweep { from_hz, to_hz } => positive(*from_hz) && positive(*to_hz),
            };
            require(ok, format!("source {}: its frequencies must be positive, in order and under half the sample rate", s.name))?;
        }
        names.clear();
        for m in &self.microphones {
            require(!m.name.is_empty() && m.name.len() <= 80 && names.insert(m.name.clone()), "microphones need unique names of 1 to 80 characters")?;
            require(inside(&m.position_m), format!("microphone {} is outside the domain", m.name))?;
        }
        let steps = self.steps();
        require(
            steps >= 2 && steps <= MAX_STEPS,
            format!("the run takes {steps} steps; at most {MAX_STEPS} (shorten duration_s or use larger cells)"),
        )?;
        require(
            cells as f64 * steps as f64 <= MAX_CELL_STEPS,
            format!("{cells} cells for {steps} steps is more work than one run may take; use fewer cells or a shorter run"),
        )?;
        require(
            self.microphones.len() * steps <= MAX_TRACE_VALUES,
            format!(
                "{} microphones over {steps} samples is more than {MAX_TRACE_VALUES} values; use fewer microphones or a shorter run",
                self.microphones.len()
            ),
        )?;
        Ok(())
    }

    /// The time step: the stable step of the grid rounded down to a whole sample rate.
    pub fn time_step(&self) -> f64 {
        let stable = 0.95 * self.cell_m / (self.sound_speed_m_per_s * 3f64.sqrt());
        1.0 / (1.0 / stable).ceil()
    }

    pub fn steps(&self) -> usize {
        let steps = (self.duration_s / self.time_step()).ceil();
        if steps.is_finite() && steps >= 0.0 && steps < 1e12 {
            steps as usize
        } else {
            usize::MAX
        }
    }

    /// Up to which frequency the grid resolves sound.
    pub fn limit_hz(&self) -> f64 {
        self.sound_speed_m_per_s / (CELLS_PER_WAVELENGTH * self.cell_m)
    }

    pub(crate) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        self.check()?;
        let [nx, ny, nz] = self.dimensions;
        let cells = nx * ny * nz;
        let h = self.cell_m;
        let (c, rho) = (self.sound_speed_m_per_s, self.density_kg_per_m3);
        let rho_c = rho * c;
        let dt = self.time_step();
        let fs = (1.0 / dt).round();
        let steps = self.steps();
        let limit = self.limit_hz();
        let mut notes: Vec<String> = Vec::new();
        let at = |i: usize, j: usize, k: usize| (k * ny + j) * nx + i;

        // Solid cells, each with the body it belongs to (the first that holds it).
        let mut owner: Vec<u16> = vec![0; cells];
        if !self.bodies.is_empty() {
            let spec =
                PolyMeshSpec { dimensions: self.dimensions, lengths: Vec3::new(nx as f64 * h, ny as f64 * h, nz as f64 * h), ..Default::default() };
            for (b, body) in self.bodies.iter().enumerate() {
                let solid = body.voxelize(&spec)?;
                let mut count = 0usize;
                for (cell, s) in solid.iter().enumerate() {
                    if *s && owner[cell] == 0 {
                        owner[cell] = (b + 1).min(u16::MAX as usize) as u16;
                        count += 1;
                    }
                }
                if count == 0 {
                    notes.push(format!("{} holds no cell centre and is left out; use smaller cells to include it", body.name));
                }
            }
        }
        let wall_y: Vec<f64> = std::iter::once(0.0)
            .chain(self.bodies.iter().map(|b| admittance(*self.body_absorption.get(&b.name).unwrap_or(&self.wall_absorption), rho_c)))
            .collect();
        let side_y = |side: &str| if self.rigid_sides.iter().any(|s| s == side) { 0.0 } else { 1.0 / rho_c };
        // Faces normal to each axis: (n_axis + 1) along it. Each air cell sums the admittance of
        // its walls.
        let mut walls = vec![0.0f64; cells];
        let mut face_kind = |lo: Option<usize>, hi: Option<usize>, low_side: &str, high_side: &str| -> Face {
            match (lo, hi) {
                (Some(a), Some(b)) => match (owner[a], owner[b]) {
                    (0, 0) => return Face::Open,
                    (0, o) => walls[a] += wall_y[usize::from(o)],
                    (o, 0) => walls[b] += wall_y[usize::from(o)],
                    _ => {}
                },
                (None, Some(b)) if owner[b] == 0 => walls[b] += side_y(low_side),
                (Some(a), None) if owner[a] == 0 => walls[a] += side_y(high_side),
                _ => {}
            }
            Face::Closed
        };
        let mut fx = Vec::with_capacity((nx + 1) * ny * nz);
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..=nx {
                    fx.push(face_kind((i > 0).then(|| at(i - 1, j, k)), (i < nx).then(|| at(i, j, k)), "left", "right"));
                }
            }
        }
        let mut fy = Vec::with_capacity(nx * (ny + 1) * nz);
        for k in 0..nz {
            for j in 0..=ny {
                for i in 0..nx {
                    fy.push(face_kind((j > 0).then(|| at(i, j - 1, k)), (j < ny).then(|| at(i, j, k)), "bottom", "top"));
                }
            }
        }
        let mut fz = Vec::with_capacity(nx * ny * (nz + 1));
        for k in 0..=nz {
            for j in 0..ny {
                for i in 0..nx {
                    fz.push(face_kind((k > 0).then(|| at(i, j, k - 1)), (k < nz).then(|| at(i, j, k)), "front", "back"));
                }
            }
        }
        let fxi = |i: usize, j: usize, k: usize| (k * ny + j) * (nx + 1) + i;
        let fyi = |i: usize, j: usize, k: usize| (k * (ny + 1) + j) * nx + i;
        let fzi = |i: usize, j: usize, k: usize| (k * ny + j) * nx + i;

        let cell_of = |p: &[f64; 3]| -> [usize; 3] { [0, 1, 2].map(|a| ((p[a] / h).floor().max(0.0) as usize).min(self.dimensions[a] - 1)) };
        // Sources: each in the air cell holding its position, driven by its volume flow.
        let mut drives = Vec::new();
        for s in &self.sources {
            let [i, j, k] = cell_of(&s.position_m);
            require(owner[at(i, j, k)] == 0, format!("source {} is inside a solid body", s.name))?;
            let pressure = signal(s, steps, dt, limit)?;
            // q(t) = (4π r₀ / ρ) ∫ s dt gives s one metre away in free field; the integral lets
            // its mean go at LEAK_HZ, so the source holds no net flow.
            let keep = 1.0 - std::f64::consts::TAU * LEAK_HZ * dt;
            let mut flow = 0.0;
            let gain = rho * c * c * dt / (h * h * h) * 4.0 * std::f64::consts::PI / rho;
            let drive: Vec<f64> = pressure
                .iter()
                .map(|v| {
                    flow = flow * keep + v * dt;
                    gain * flow
                })
                .collect();
            if let Signal::Tone { frequency_hz } | Signal::Pulse { frequency_hz } = s.signal {
                if frequency_hz > limit {
                    notes.push(format!("source {} at {frequency_hz:.0} Hz is above the {limit:.0} Hz the grid resolves; use smaller cells", s.name));
                }
            }
            drives.push((at(i, j, k), drive));
        }
        // Microphones: weights of the air cell centres around each.
        let mut pickups: Vec<Vec<(usize, f64)>> = Vec::new();
        for mic in &self.microphones {
            let g = mic.position_m.map(|v| v / h - 0.5);
            let base = [0, 1, 2].map(|a| (g[a].floor().max(0.0) as usize).min(self.dimensions[a].saturating_sub(2)));
            let frac = [0, 1, 2].map(|a| (g[a] - base[a] as f64).clamp(0.0, 1.0));
            let mut w = Vec::new();
            for corner in 0..8usize {
                let o = [corner & 1, (corner >> 1) & 1, (corner >> 2) & 1];
                let cell = at(base[0] + o[0], base[1] + o[1], base[2] + o[2]);
                let weight: f64 = (0..3).map(|a| if o[a] == 1 { frac[a] } else { 1.0 - frac[a] }).product();
                if owner[cell] == 0 && weight > 0.0 {
                    w.push((cell, weight));
                }
            }
            let total: f64 = w.iter().map(|(_, v)| v).sum();
            if total <= 1e-9 {
                let cell = cell_of(&mic.position_m);
                require(owner[at(cell[0], cell[1], cell[2])] == 0, format!("microphone {} is inside a solid body", mic.name))?;
                w = vec![(at(cell[0], cell[1], cell[2]), 1.0)];
            } else {
                for (_, v) in &mut w {
                    *v /= total;
                }
            }
            pickups.push(w);
        }

        let mut p = vec![0.0f64; cells];
        let mut vx = vec![0.0f64; fx.len()];
        let mut vy = vec![0.0f64; fy.len()];
        let mut vz = vec![0.0f64; fz.len()];
        let kv = dt / (rho * h);
        let kp = rho * c * c * dt / h;
        let start = (self.analysis_start_s / dt).ceil() as usize;
        let mut square = vec![0.0f64; cells];
        let mut peak = vec![0.0f64; cells];
        let maps = &self.map_frequencies_hz;
        let mut re = vec![vec![0.0f64; cells]; maps.len()];
        let mut im = vec![vec![0.0f64; cells]; maps.len()];
        let mut traces: Vec<Vec<f64>> = vec![Vec::with_capacity(steps); pickups.len()];
        for n in 0..steps {
            let update = |faces: &[Face], v: &mut [f64], index: &dyn Fn(usize, usize, usize) -> usize, extent: [usize; 3], axis: usize| {
                for k in 0..extent[2] {
                    for j in 0..extent[1] {
                        for i in 0..extent[0] {
                            let f = index(i, j, k);
                            if faces[f] == Face::Open {
                                let lo = match axis {
                                    0 => at(i - 1, j, k),
                                    1 => at(i, j - 1, k),
                                    _ => at(i, j, k - 1),
                                };
                                v[f] -= kv * (p[at(i, j, k)] - p[lo]);
                            }
                        }
                    }
                }
            };
            update(&fx, &mut vx, &fxi, [nx + 1, ny, nz], 0);
            update(&fy, &mut vy, &fyi, [nx, ny + 1, nz], 1);
            update(&fz, &mut vz, &fzi, [nx, ny, nz + 1], 2);
            for k in 0..nz {
                for j in 0..ny {
                    for i in 0..nx {
                        let cell = at(i, j, k);
                        if owner[cell] != 0 {
                            continue;
                        }
                        let divergence = vx[fxi(i + 1, j, k)] - vx[fxi(i, j, k)] + vy[fyi(i, j + 1, k)] - vy[fyi(i, j, k)] + vz[fzi(i, j, k + 1)]
                            - vz[fzi(i, j, k)];
                        // The walls' outflow kp·Y·(p_old + p_new)/2, solved for p_new.
                        let a = 0.5 * kp * walls[cell];
                        p[cell] = ((1.0 - a) * p[cell] - kp * divergence) / (1.0 + a);
                    }
                }
            }
            for (cell, drive) in &drives {
                p[*cell] += drive[n];
            }
            for (trace, w) in traces.iter_mut().zip(&pickups) {
                trace.push(w.iter().map(|(cell, weight)| p[*cell] * weight).sum());
            }
            if n >= start {
                let t = n as f64 * dt;
                let phases: Vec<(f64, f64)> = maps.iter().map(|f| (std::f64::consts::TAU * f * t).sin_cos()).collect();
                for cell in 0..cells {
                    let v = p[cell];
                    square[cell] += v * v;
                    peak[cell] = peak[cell].max(v.abs());
                    for (m, (s, co)) in phases.iter().enumerate() {
                        re[m][cell] += v * co;
                        im[m][cell] += v * s;
                    }
                }
            }
            if n % 256 == 0 {
                require(p.iter().all(|v| v.is_finite()), "the pressure stopped being finite; the run diverged")?;
            }
        }
        require(p.iter().all(|v| v.is_finite()), "the pressure stopped being finite; the run diverged")?;
        let samples = (steps - start).max(1) as f64;

        // Microphones: their pressures and their analysis.
        let mut reports = Vec::new();
        for (mic, trace) in self.microphones.iter().zip(&traces) {
            reports.push(analyse(&mic.name, mic.position_m, &trace[start.min(trace.len())..], fs, limit)?);
        }
        if !self.microphones.is_empty() {
            let mut text = String::from("time_s");
            for mic in &self.microphones {
                text.push(',');
                text.push_str(&mic.name.replace([',', '"', '\n', '\r'], "_"));
            }
            text.push('\n');
            for n in 0..steps {
                let _ = write!(text, "{:.7e}", n as f64 * dt);
                for trace in &traces {
                    let _ = write!(text, ",{:.6e}", trace[n]);
                }
                text.push('\n');
            }
            std::fs::write(out.join("microphones.csv"), text)?;
            m.files.push("microphones.csv".into());
        }

        // The level of every air cell; the loudest points away from the sources.
        let spl: Vec<f64> = (0..cells).map(|cell| if owner[cell] == 0 { db(square[cell] / samples) } else { 0.0 }).collect();
        let near_source = |cell: usize| {
            let (i, j, k) = (cell % nx, (cell / nx) % ny, cell / (nx * ny));
            drives.iter().any(|(s, _)| {
                let (a, b, c) = (s % nx, (s / nx) % ny, s / (nx * ny));
                i.abs_diff(a) <= 2 && j.abs_diff(b) <= 2 && k.abs_diff(c) <= 2
            })
        };
        let centre = |cell: usize| [(cell % nx) as f64, ((cell / nx) % ny) as f64, (cell / (nx * ny)) as f64].map(|v| (v + 0.5) * h);
        let mut maxima: Vec<(usize, f64)> = Vec::new();
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let cell = at(i, j, k);
                    if owner[cell] != 0 || near_source(cell) {
                        continue;
                    }
                    let mut top = true;
                    'around: for dk in -1i64..=1 {
                        for dj in -1i64..=1 {
                            for di in -1i64..=1 {
                                let (a, b, c) = (i as i64 + di, j as i64 + dj, k as i64 + dk);
                                if (di, dj, dk) == (0, 0, 0) || a < 0 || b < 0 || c < 0 || a >= nx as i64 || b >= ny as i64 || c >= nz as i64 {
                                    continue;
                                }
                                let other = at(a as usize, b as usize, c as usize);
                                if owner[other] == 0 && spl[other] > spl[cell] {
                                    top = false;
                                    break 'around;
                                }
                            }
                        }
                    }
                    if top {
                        maxima.push((cell, spl[cell]));
                    }
                }
            }
        }
        maxima.sort_by(|a, b| b.1.total_cmp(&a.1));
        maxima.truncate(LOUDEST_POINTS);
        let (loudest_cell, loudest_db) =
            (0..cells).filter(|c| owner[*c] == 0 && !near_source(*c)).map(|c| (c, spl[c])).max_by(|a, b| a.1.total_cmp(&b.1)).unwrap_or((0, 0.0));
        let map_levels: Vec<Vec<f64>> = (0..maps.len())
            .map(|m| {
                (0..cells)
                    .map(|cell| {
                        if owner[cell] != 0 {
                            return 0.0;
                        }
                        // The DFT's amplitude, as the level of a sine of that amplitude.
                        let a = 2.0 * (re[m][cell].powi(2) + im[m][cell].powi(2)).sqrt() / samples;
                        db(a * a / 2.0)
                    })
                    .collect()
            })
            .collect();
        let dominant: Vec<f64> = (0..cells)
            .map(|cell| {
                (0..maps.len()).max_by(|a, b| map_levels[*a][cell].total_cmp(&map_levels[*b][cell])).map_or(0.0, |m| {
                    if owner[cell] == 0 {
                        maps[m]
                    } else {
                        0.0
                    }
                })
            })
            .collect();

        // Fields as VTK image data: one value per cell, solid cells hidden (vtkGhostType 32).
        let image = |fields: &[(&str, &dyn Fn(usize) -> String)]| -> String {
            let mut x = String::with_capacity(cells * 8 * (fields.len() + 1));
            let _ = writeln!(x, "<?xml version=\"1.0\"?>");
            let _ = writeln!(x, "<VTKFile type=\"ImageData\" version=\"0.1\" byte_order=\"LittleEndian\">");
            let _ = writeln!(x, "<ImageData WholeExtent=\"0 {nx} 0 {ny} 0 {nz}\" Origin=\"0 0 0\" Spacing=\"{h:e} {h:e} {h:e}\">");
            let _ = writeln!(x, "<Piece Extent=\"0 {nx} 0 {ny} 0 {nz}\">");
            let _ = writeln!(x, "<CellData>");
            let ghosts: &dyn Fn(usize) -> String = &|cell| if owner[cell] == 0 { "0".into() } else { "32".into() };
            for (name, value) in fields.iter().copied().chain(std::iter::once(("vtkGhostType", ghosts))) {
                let kind = if name == "vtkGhostType" { "UInt8" } else { "Float32" };
                let _ = writeln!(x, "<DataArray type=\"{kind}\" Name=\"{name}\" format=\"ascii\">");
                for cell in 0..cells {
                    x.push_str(&value(cell));
                    x.push(if cell % 16 == 15 { '\n' } else { ' ' });
                }
                let _ = writeln!(x, "\n</DataArray>");
            }
            let _ = writeln!(x, "</CellData>\n</Piece>\n</ImageData>\n</VTKFile>");
            x
        };
        let level = |v: f64| format!("{v:.1}");
        let spl_text = |cell: usize| level(spl[cell]);
        let peak_text = |cell: usize| format!("{:.3e}", peak[cell]);
        let dominant_text = |cell: usize| format!("{:.0}", dominant[cell]);
        let mut main: Vec<(&str, &dyn Fn(usize) -> String)> = vec![("spl_db", &spl_text), ("peak_pa", &peak_text)];
        if !maps.is_empty() {
            main.push(("dominant_hz", &dominant_text));
        }
        std::fs::write(out.join("acoustics.vti"), image(&main))?;
        m.files.push("acoustics.vti".into());
        if !maps.is_empty() {
            let names: Vec<String> = maps.iter().map(|f| format!("spl_db_{f:.0}hz")).collect();
            let levels = &map_levels;
            let closures: Vec<Box<dyn Fn(usize) -> String + '_>> = (0..maps.len())
                .map(|mi| Box::new(move |cell: usize| format!("{:.1}", levels[mi][cell])) as Box<dyn Fn(usize) -> String + '_>)
                .collect();
            let fields: Vec<(&str, &dyn Fn(usize) -> String)> = names.iter().map(String::as_str).zip(closures.iter().map(|c| c.as_ref())).collect();
            std::fs::write(out.join("acoustics_bands.vti"), image(&fields))?;
            m.files.push("acoustics_bands.vti".into());
        }

        let report = json!({
            "sample_rate_hz": fs,
            "time_step_s": dt,
            "steps": steps,
            "cell_m": h,
            "dimensions": self.dimensions,
            "valid_up_to_hz": limit,
            "analysis_start_s": self.analysis_start_s,
            "air_cells": owner.iter().filter(|o| **o == 0).count(),
            "sources": self.sources.iter().zip(&drives).map(|(s, (cell, _))| json!({"name": s.name, "position_m": s.position_m, "cell_centre_m": centre(*cell)})).collect::<Vec<_>>(),
            "microphones": reports,
            "field": {
                "loudest_spl_db": loudest_db,
                "loudest_at_m": centre(loudest_cell),
                "loudest_points": maxima.iter().map(|(cell, level)| json!({"position_m": centre(*cell), "spl_db": level})).collect::<Vec<_>>(),
                "map_frequencies_hz": maps,
                "map_loudest": (0..maps.len()).map(|mi| {
                    let (cell, level) = (0..cells).filter(|c| owner[*c] == 0 && !near_source(*c)).map(|c| (c, map_levels[mi][c])).max_by(|a, b| a.1.total_cmp(&b.1)).unwrap_or((0, 0.0));
                    json!({"frequency_hz": maps[mi], "position_m": centre(cell), "spl_db": level})
                }).collect::<Vec<_>>(),
            },
            "notes": notes,
        });
        super::domains::json(out, m, "acoustics_report.json", &report)?;
        super::domains::metric(m, "loudest_spl_db", loudest_db);
        super::domains::metric(m, "valid_up_to_hz", limit);
        super::domains::metric(m, "sample_rate_hz", fs);
        Ok(())
    }
}
