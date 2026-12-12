//! `acoustic_fdtd3d`: a source's level against the free-field 1/r law, a closed box's first mode
//! against c / 2L, the shipped example end to end, and refusals of input it cannot run.
use cfd_solvers::case::Case;
use serde_json::{json, Value};
use std::path::PathBuf;

fn run(case: Value, tag: &str) -> (PathBuf, Value) {
    let case: Case = serde_json::from_value(case).unwrap();
    let dir = std::env::temp_dir().join(format!("cfd_acoustic3d_{}_{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let m = case.run(&dir).unwrap();
    assert!(m.execution_completed && m.capabilities.iter().any(|c| c == "acoustic_fdtd3d_v1"));
    for f in &m.files {
        assert!(dir.join(f).exists(), "missing {f}");
    }
    let report: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("acoustics_report.json")).unwrap()).unwrap();
    (dir, report)
}

fn mic<'a>(report: &'a Value, name: &str) -> &'a Value {
    report["microphones"].as_array().unwrap().iter().find(|m| m["name"] == name).unwrap()
}

#[test]
fn a_tone_one_metre_scaled_follows_the_free_field_law() {
    // 40 mm from a 1 kHz source of 80 dB at 1 m the free field gives 80 + 20 log10(1/0.04).
    // A grid of 1 cm cells resolves 3.4 kHz; the sides let sound out.
    let (dir, report) = run(
        json!({
            "solver": "acoustic_fdtd3d", "dimensions": [40, 40, 40], "cell_m": 0.01,
            "duration_s": 0.006, "analysis_start_s": 0.002,
            "sources": [{"name": "s", "position_m": [0.205, 0.205, 0.205], "level_db": 80.0, "signal": {"kind": "tone", "frequency_hz": 1000.0}}],
            "microphones": [{"name": "near", "position_m": [0.245, 0.205, 0.205]}, {"name": "far", "position_m": [0.285, 0.205, 0.205]}],
        }),
        "free",
    );
    let near = mic(&report, "near")["spl_db"].as_f64().unwrap();
    let far = mic(&report, "far")["spl_db"].as_f64().unwrap();
    let expected = 80.0 + 20.0 * (1.0f64 / 0.04).log10();
    assert!((near - expected).abs() < 1.0, "{near} dB for {expected}");
    // Twice as far, 6 dB less.
    assert!(((near - far) - 6.02).abs() < 1.0, "{near} and {far}");
    // The tone is the strongest peak of the spectrum.
    let peak = &mic(&report, "near")["peaks"][0];
    assert!((peak["frequency_hz"].as_f64().unwrap() - 1000.0).abs() < 50.0, "{peak}");
    assert!(report["valid_up_to_hz"].as_f64().unwrap() > 3000.0);
    let csv = std::fs::read_to_string(dir.join("microphones.csv")).unwrap();
    assert!(csv.starts_with("time_s,near,far\n"));
    let vti = std::fs::read_to_string(dir.join("acoustics.vti")).unwrap();
    assert!(vti.contains("<ImageData WholeExtent=\"0 40 0 40 0 40\"") && vti.contains("Name=\"spl_db\""));
}

#[test]
fn a_closed_box_rings_at_its_first_mode() {
    // Rigid on every side, 0.5 m long: the first axial mode is c / 2L = 343 Hz.
    let (_, report) = run(
        json!({
            "solver": "acoustic_fdtd3d", "dimensions": [50, 6, 6], "cell_m": 0.01, "duration_s": 0.25,
            "rigid_sides": ["left", "right", "bottom", "top", "front", "back"],
            "sources": [{"name": "s", "position_m": [0.035, 0.03, 0.03], "level_db": 80.0, "signal": {"kind": "pulse", "frequency_hz": 300.0}}],
            "microphones": [{"name": "end", "position_m": [0.47, 0.03, 0.03]}],
        }),
        "box",
    );
    let peaks = mic(&report, "end")["peaks"].as_array().unwrap();
    let mode = 343.0 / (2.0 * 0.5);
    let resonance = peaks.iter().find(|p| (p["frequency_hz"].as_f64().unwrap() / mode - 1.0).abs() < 0.02).unwrap_or_else(|| panic!("{peaks:?}"));
    // A rigid box barely loses sound: the resonance is sharp (its Q is bounded by the bins).
    assert!(resonance["q"].as_f64().unwrap() > 20.0, "{resonance}");
}

#[test]
fn the_example_runs_and_maps_its_tone() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("examples/acoustic-room.json");
    let case: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let (dir, report) = run(case, "example");
    let bands = std::fs::read_to_string(dir.join("acoustics_bands.vti")).unwrap();
    assert!(bands.contains("Name=\"spl_db_500hz\""));
    // The block shades the microphone behind it.
    let front = mic(&report, "front")["spl_db"].as_f64().unwrap();
    let behind = mic(&report, "behind_block")["spl_db"].as_f64().unwrap();
    assert!(front > behind, "{front} {behind}");
    assert!(!report["field"]["loudest_points"].as_array().unwrap().is_empty());
}

#[test]
fn input_it_cannot_run_is_refused() {
    let base = json!({
        "solver": "acoustic_fdtd3d", "dimensions": [8, 8, 8], "cell_m": 0.01, "duration_s": 0.001,
        "sources": [{"name": "s", "position_m": [0.04, 0.04, 0.04], "level_db": 80.0, "signal": {"kind": "tone", "frequency_hz": 500.0}}],
    });
    let refused = |edit: &dyn Fn(&mut Value)| {
        let mut v = base.clone();
        edit(&mut v);
        let Ok(case) = serde_json::from_value::<Case>(v) else { return true };
        let dir = std::env::temp_dir().join(format!("cfd_acoustic3d_{}_refused", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        case.run(&dir).is_err()
    };
    assert!(!refused(&|_| {}));
    assert!(refused(&|v| v["dimensions"] = json!([65, 64, 64])));
    assert!(refused(&|v| v["sources"][0]["position_m"] = json!([1.0, 0.0, 0.0])));
    assert!(refused(&|v| v["sources"] = json!([])));
    assert!(refused(&|v| v["rigid_sides"] = json!(["up"])));
    assert!(refused(&|v| v["wall_absorption"] = json!(1.0)));
    assert!(refused(&|v| v["duration_s"] = json!(f64::MAX)));
    assert!(refused(&|v| v["sources"][0]["signal"] = json!({"kind": "noise", "low_hz": 900.0, "high_hz": 100.0})));
    assert!(refused(&|v| v["microphones"] = json!([{"name": "m", "position_m": [0.0, 0.0, -1.0]}])));
}
