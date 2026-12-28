//! A fan's air and sound on a graphics card (`fan_aeroacoustic3d_v1`), against exact solutions.
//! These tests need a Vulkan card and pass without checking anything where there is none.
#![cfg(feature = "gpu")]

use cfd_solvers::case::Case;
use serde_json::{json, Value};

struct Scratch(std::path::PathBuf);
impl Scratch {
    fn new(tag: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("gpu-fan-noise-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        Self(dir)
    }
}
impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// One test on the card at a time.
static CARD: std::sync::Mutex<()> = std::sync::Mutex::new(());

/// The run's report and the microphones' columns, or nothing where there is no card.
fn run(tag: &str, case: Value) -> Option<(Value, Vec<Vec<f64>>)> {
    let _card = CARD.lock().unwrap_or_else(|e| e.into_inner());
    if let Err(e) = cfd_solvers::gpu::open(None) {
        eprintln!("skipped: {e}");
        return None;
    }
    let dir = Scratch::new(tag);
    let case: Case = serde_json::from_value(case).unwrap();
    case.run(&dir.0).unwrap();
    let report = serde_json::from_slice(&std::fs::read(dir.0.join("fan_report.json")).unwrap()).unwrap();
    let mut columns: Vec<Vec<f64>> = Vec::new();
    if let Ok(text) = std::fs::read_to_string(dir.0.join("microphones.csv")) {
        for line in text.lines().skip(1) {
            let values: Vec<f64> = line.split(',').map(|v| v.parse().unwrap()).collect();
            columns.resize(values.len(), Vec::new());
            for (c, v) in columns.iter_mut().zip(values) {
                c.push(v);
            }
        }
    }
    Some((report, columns))
}

/// A Gaussian pulse in still air spreads as the exact solution says, arrives when sound does,
/// leaves the domain, and is heard outside through the surface as it would be directly.
#[test]
fn a_pulse_spreads_as_sound_does() {
    // Two thirds of a millimetre: at a whole one the pulse is only six cells wide and its trough 5 % off, at half 2 %.
    let h = 0.096 / 144.0;
    let (c, b, p0) = (343.0, 0.006, 20.0);
    let centre = [0.048; 3];
    // A microphone within hears the cell it is in, so it stands in the middle of one.
    let cell = |at: [f64; 3]| at.map(|i| (i + 0.5) * h);
    let (inside, corner) = (cell([117.0, 72.0, 72.0]), cell([102.0, 102.0, 102.0]));
    let Some((_, columns)) = run(
        "pulse",
        json!({
            "solver": "fan_aeroacoustic3d", "dimensions": [144, 144, 144], "cell_m": h, "smagorinsky": 0.0,
            "duration_s": 0.0014, "settle_s": 0.0, "sample_rate_hz": 6.0e5, "patch_m": 0.002, "field_block": 0,
            "pulse": {"centre_m": centre, "radius_m": b, "pressure_pa": p0},
            "microphones": [
                {"name": "inside", "position_m": inside},
                {"name": "corner", "position_m": corner},
                {"name": "outside", "position_m": [0.348, 0.048, 0.048]},
                {"name": "outside, aslant", "position_m": [0.248, 0.248, 0.148]},
            ],
        }),
    ) else {
        return;
    };
    let exact = |r: f64, t: f64| {
        let part = |s: f64| s * (-(s / b).powi(2)).exp();
        p0 / (2.0 * r) * (part(r - c * t) + part(r + c * t))
    };
    let distance = |p: [f64; 3]| (0..3).map(|a| (p[a] - centre[a]).powi(2)).sum::<f64>().sqrt();
    // Within: sample by sample, in the time of the wave and after it.
    for (column, place) in [(1, inside), (2, corner)] {
        let r = distance(place);
        let peak = (0..2000).map(|i| exact(r, i as f64 * 1e-6).abs()).fold(0.0, f64::max);
        let worst = columns[0].iter().zip(&columns[column]).map(|(t, p)| (p - exact(r, *t)).abs()).fold(0.0, f64::max);
        eprintln!("inside at {r:.4} m: peak {peak:.4} Pa, largest error {:.2}%", 100.0 * worst / peak);
        assert!(worst < 0.05 * peak, "error {worst} of {peak}");
    }
    // Beyond the surface: the crest and the trough.
    for (column, place) in [(3, [0.348, 0.048, 0.048]), (4, [0.248, 0.248, 0.148])] {
        let r = distance(place);
        let of = |f: fn(f64, f64) -> f64, from: f64| (0..4000).map(|i| exact(r, i as f64 * 1e-6)).fold(from, f);
        let (high, low) = (of(f64::max, 0.0), of(f64::min, 0.0));
        let (heard_high, heard_low) = columns[column].iter().fold((0f64, 0f64), |(a, b), p| (a.max(*p), b.min(*p)));
        eprintln!("outside at {r:.4} m: {heard_high:.4}/{heard_low:.4} Pa, exact {high:.4}/{low:.4}");
        assert!((heard_high / high - 1.0).abs() < 0.04 && (heard_low / low - 1.0).abs() < 0.04);
    }
}

/// A closed box, in metres.
fn block(name: &str, lo: [f64; 3], hi: [f64; 3]) -> Value {
    let v: Vec<[f64; 3]> = (0..8).map(|i| [0, 1, 2].map(|a| if i >> a & 1 == 1 { hi[a] } else { lo[a] })).collect();
    json!({"name": name, "vertices": v, "triangles": [
        [0, 2, 3], [0, 3, 1], [4, 5, 7], [4, 7, 6], [0, 1, 5], [0, 5, 4], [2, 6, 7], [2, 7, 3], [0, 4, 6], [0, 6, 2], [1, 3, 7], [1, 7, 5]]})
}

/// Paddles in the open: they push the air round, take power for it, and beat at the
/// blade-passing frequency; turned the other way they take the same.
#[test]
fn paddles_take_power_and_beat() {
    let h = 0.001;
    let mid = 0.032;
    let case = |rpm: f64| {
        json!({
            "solver": "fan_aeroacoustic3d", "dimensions": [64, 64, 48], "cell_m": h, "sound_speed_m_per_s": 343.0,
            "duration_s": 0.012, "settle_s": 0.006, "patch_m": 0.003,
            "rotor": {
                "bodies": [block("bar", [mid - 0.016, mid - 0.0015, 0.018], [mid + 0.016, mid + 0.0015, 0.030])],
                "axis_m": [mid, mid], "rpm": rpm, "blades": 2, "ramp_revolutions": 0.5,
            },
            "microphones": [{"name": "side", "position_m": [0.5, mid, 0.024]}],
        })
    };
    let Some((there, _)) = run("paddle", case(12_000.0)) else { return };
    let Some((back, _)) = run("paddle-back", case(-12_000.0)) else { return };
    let power = |r: &Value| r["rotor"]["shaft_power_w"].as_f64().unwrap();
    eprintln!("power {} and {} W, {} million updates a second", power(&there), power(&back), there["million_cell_updates_per_second"]);
    assert!(power(&there) > 0.0);
    assert!((power(&back) / power(&there) - 1.0).abs() < 0.1);
    // Drag of a flat bar: P = 2 ∫ ½ ρ Cd (ω r)³ b dr with Cd between 1 and 3 in its own wake.
    let omega: f64 = 12_000.0 / 60.0 * std::f64::consts::TAU;
    let scale = 2.0 * 0.5 * 1.204 * omega.powi(3) * 0.012 * 0.016f64.powi(4) / 4.0;
    let cd = power(&there) / scale;
    eprintln!("drag coefficient {cd}");
    assert!((0.5..4.0).contains(&cd));
    assert_eq!(there["rotor"]["blade_passing_hz"], 400.0);
}

/// With `grip` a thin blade takes the same power whatever the length of the steps; by the bare
/// share it acts thicker the shorter they are.
#[test]
fn blades_act_alike_at_any_step() {
    let (h, mid) = (0.001, 0.032);
    let case = |factor: f64, grip: f64| {
        json!({
            "solver": "fan_aeroacoustic3d", "dimensions": [64, 64, 48], "cell_m": h, "sound_speed_factor": factor,
            "duration_s": 0.016, "settle_s": 0.008, "patch_m": 0.003, "field_block": 0,
            "rotor": {
                "bodies": [block("bar", [mid - 0.016, mid - 0.001, 0.018], [mid + 0.016, mid + 0.001, 0.030])],
                "axis_m": [mid, mid], "rpm": 10_000.0, "blades": 2, "ramp_revolutions": 0.5, "grip": grip,
            },
        })
    };
    let power = |name: &str, factor: f64, grip: f64| run(name, case(factor, grip)).map(|r| r.0["rotor"]["shaft_power_w"].as_f64().unwrap());
    let Some(long) = power("grip-long", 0.33, 1.0) else { return };
    let Some(short) = power("grip-short", 1.0, 1.0) else { return };
    eprintln!("power {long} W with long steps, {short} W with short ones");
    assert!((short / long - 1.0).abs() < 0.08);
}

#[test]
fn a_case_that_cannot_be_right_is_refused() {
    let bad = |change: Value| {
        let mut case = json!({"solver": "fan_aeroacoustic3d", "dimensions": [32, 32, 32], "cell_m": 0.001, "duration_s": 0.001, "settle_s": 0.0});
        for (k, v) in change.as_object().unwrap() {
            case[k] = v.clone();
        }
        let dir = Scratch::new("bad");
        serde_json::from_value::<Case>(case).map(|c| c.run(&dir.0).is_err()).unwrap_or(true)
    };
    assert!(bad(json!({"settle_s": 0.002})));
    assert!(bad(json!({"dimensions": [16, 16, 16]})));
    assert!(bad(json!({"dimensions": [2000, 2000, 2000]})));
    assert!(bad(json!({"sound_speed_factor": 0.0})));
    assert!(bad(json!({"microphones": [{"name": "a", "position_m": [0.5, 0.0, 0.0]}, {"name": "a", "position_m": [0.6, 0.0, 0.0]}]})));
}
