//! `structural_modal3d`: a cantilever's and a free-free beam's bending frequencies against
//! Euler–Bernoulli, the cantilever's effective mass, a strip one cell thick still bending at the
//! thin-plate frequency, a tip force's response against the static deflection and the damping's
//! Q, the shipped casing example end to end, and refusals of input it cannot run.
use cfd_solvers::case::Case;
use serde_json::{json, Value};
use std::{f64::consts::PI, path::PathBuf};

fn run(case: Value, tag: &str) -> (PathBuf, Value) {
    let case: Case = serde_json::from_value(case).unwrap();
    let dir = std::env::temp_dir().join(format!("cfd_modal3d_{}_{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let m = case.run(&dir).unwrap();
    assert!(m.execution_completed && m.capabilities.iter().any(|c| c == "structural_modal3d_v1"));
    for f in &m.files {
        assert!(dir.join(f).exists(), "missing {f}");
    }
    let report: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("modal_report.json")).unwrap()).unwrap();
    assert_eq!(report["converged"], true, "{}", report["notes"]);
    (dir, report)
}

fn refused(case: Value) -> String {
    let case: Case = match serde_json::from_value(case) {
        Ok(case) => case,
        Err(e) => return e.to_string(),
    };
    let dir = std::env::temp_dir().join(format!("cfd_modal3d_{}_refused", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    case.run(&dir).unwrap_err().to_string()
}

/// A closed box from `lo` to `hi`, wound counter-clockwise seen from outside.
fn cuboid(name: &str, lo: [f64; 3], hi: [f64; 3]) -> Value {
    let v: Vec<[f64; 3]> = (0..8)
        .map(|i| [if i & 1 == 0 { lo[0] } else { hi[0] }, if i & 2 == 0 { lo[1] } else { hi[1] }, if i & 4 == 0 { lo[2] } else { hi[2] }])
        .collect();
    let t = [[0, 4, 6], [0, 6, 2], [1, 3, 7], [1, 7, 5], [0, 1, 5], [0, 5, 4], [2, 6, 7], [2, 7, 3], [0, 2, 3], [0, 3, 1], [4, 5, 7], [4, 7, 6]];
    json!({"name": name, "vertices": v, "triangles": t})
}

fn num(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("not a number: {v}"))
}

fn frequencies(report: &Value) -> Vec<f64> {
    report["frequencies_hz"].as_array().unwrap().iter().map(num).collect()
}

const E: f64 = 200e9;
const RHO: f64 = 7850.0;

/// Euler–Bernoulli bending frequency of a uniform beam: (βL)² / (2π L²) · √(EI / ρA).
fn beam_hz(beta_l: f64, length: f64, i: f64, area: f64) -> f64 {
    beta_l * beta_l / (2.0 * PI * length * length) * (E * i / (RHO * area)).sqrt()
}

/// A 200 × 10 × 10 mm steel bar along x.
fn bar() -> Value {
    cuboid("bar", [0.0, 0.0, 0.0], [0.2, 0.01, 0.01])
}

fn clamp_at_x0() -> Value {
    json!([{"kind": "box", "name": "wall", "min_m": [-1, -1, -1], "max_m": [0, 1, 1]}])
}

#[test]
fn a_cantilever_bends_at_the_euler_bernoulli_frequency() {
    let (dir, report) = run(
        json!({"solver": "structural_modal3d", "cell_m": 0.0025, "bodies": [bar()],
               "supports": clamp_at_x0(), "modes": 4}),
        "cantilever",
    );
    let a = 0.01f64;
    let expected = beam_hz(1.875104, 0.2, a.powi(4) / 12.0, a * a);
    let f = frequencies(&report);
    // The square bar bends alike in y and z: two modes at the first frequency.
    for got in &f[..2] {
        assert!((got / expected - 1.0).abs() < 0.03, "{got} Hz for {expected} Hz");
    }
    assert_eq!(report["rigid_modes"], 0);
    // The first bending mode carries 61.3 % of a cantilever's mass in its direction; the two
    // share it between y and z however they turned out.
    for axis in [1, 2] {
        let share: f64 = (0..2).map(|m| num(&report["modes"][m]["effective_mass_fraction"][axis])).sum();
        assert!((share - 0.613).abs() < 0.03, "axis {axis}: {share}");
    }
    assert_eq!(report["modes"][0]["dominant_body"], "bar");
    let vti = std::fs::read_to_string(dir.join("modes.vti")).unwrap();
    assert!(vti.contains("Name=\"mode_1\"") && vti.contains("Name=\"mode_4\""));
    // A plot opens on the first field, which is the first mode.
    assert!(vti.find("Name=\"mode_1\"") < vti.find("Name=\"body\""));
}

#[test]
fn a_free_bar_has_six_rigid_modes_and_bends_at_the_free_free_frequency() {
    let (_, report) = run(json!({"solver": "structural_modal3d", "cell_m": 0.0025, "bodies": [bar()], "modes": 2}), "free");
    assert_eq!(report["rigid_modes"], 6, "{}", report["notes"]);
    let a = 0.01f64;
    let expected = beam_hz(4.730041, 0.2, a.powi(4) / 12.0, a * a);
    for got in frequencies(&report) {
        // Shear and rotary inertia lower the free-free mode of a bar this stocky by about 1 %.
        assert!((got / expected - 1.0).abs() < 0.04, "{got} Hz for {expected} Hz");
    }
}

#[test]
fn a_strip_one_cell_thick_still_bends_like_a_thin_plate() {
    // 100 × 20 × 2 mm, one 2 mm cell through the thickness. Its flapping frequency lies between
    // the beam's (E) and the plate's (E / (1 − ν²)), 2.4 % apart; plain eight-node bricks would
    // be several times too stiff here.
    let (_, report) = run(
        json!({"solver": "structural_modal3d", "cell_m": 0.002,
               "bodies": [cuboid("strip", [0.0, 0.0, 0.0], [0.1, 0.02, 0.002])],
               "supports": clamp_at_x0(), "modes": 1}),
        "strip",
    );
    let (w, t) = (0.02f64, 0.002f64);
    let beam = beam_hz(1.875104, 0.1, w * t.powi(3) / 12.0, w * t);
    let plate = beam / (1.0f64 - 0.09).sqrt();
    let got = frequencies(&report)[0];
    assert!(got > 0.97 * beam && got < 1.04 * plate, "{got} Hz for {beam}..{plate} Hz");
}

#[test]
fn a_tip_force_moves_the_tip_by_the_static_deflection_and_rings_with_the_damping_q() {
    let (dir, report) = run(
        json!({"solver": "structural_modal3d", "cell_m": 0.0025, "bodies": [bar()],
               "supports": clamp_at_x0(), "modes": 10, "damping_ratio": 0.02,
               "forces": [{"name": "tap", "position_m": [0.2, 0.005, 0.005], "direction": [0, 1, 0]}],
               "probes": [{"name": "tip", "position_m": [0.2, 0.005, 0.005], "direction": [0, 1, 0]}],
               "frf": {"start_hz": 1.0, "stop_hz": 400.0, "points": 2000}}),
        "frf",
    );
    let frf: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("frf.json")).unwrap()).unwrap();
    let tip = &frf["probes"][0];
    // F L³ / (3 E I) far below resonance.
    let a = 0.01f64;
    let stat = 0.2f64.powi(3) / (3.0 * E * a.powi(4) / 12.0);
    let low = num(&tip["displacement_m"][0]);
    assert!((low / stat - 1.0).abs() < 0.05, "{low} m for {stat} m");
    // The first resonance peaks at the first mode with Q = 1 / (2ζ) = 25.
    let first = frequencies(&report)[0];
    let peak = &tip["peaks"][0];
    assert!((num(&peak["frequency_hz"]) / first - 1.0).abs() < 0.005, "{peak} vs {first}");
    let q = num(&peak["q"]);
    assert!((q / 25.0 - 1.0).abs() < 0.1, "Q {q}");
    assert!(num(&peak["acceleration_m_per_s2"]) > 0.0);
}

#[test]
fn the_shipped_casing_example_rings_on_its_rubber_feet() {
    let case: Value = serde_json::from_str(include_str!("../examples/casing-modes.json")).unwrap();
    let (dir, report) = run(case, "casing");
    let f = frequencies(&report);
    assert_eq!(f.len(), 8);
    assert!(f.windows(2).all(|w| w[0] <= w[1] * (1.0 + 1e-9)), "{f:?}");
    // On soft feet the whole box first bounces and rocks: almost all its kinetic energy is in
    // the casing, far below the panels' own frequencies.
    assert!(num(&report["modes"][0]["body_energy"]["casing"]) > 0.9);
    assert!(dir.join("frf.json").exists() && dir.join("modes.vti").exists());
    assert_eq!(report["probes"].as_array().unwrap().len(), 2);
}

#[test]
fn input_it_cannot_run_is_refused() {
    let base = || {
        json!({"solver": "structural_modal3d", "cell_m": 0.0025, "bodies": [bar()],
               "supports": clamp_at_x0(), "modes": 2})
    };
    let with = |key: &str, value: Value| {
        let mut c = base();
        c[key] = value;
        refused(c)
    };
    assert!(with("cell_m", json!(0.0)).contains("cell_m"));
    assert!(with("bodies", json!([])).contains("bodies"));
    assert!(with("modes", json!(0)).contains("modes"));
    assert!(with("damping_ratio", json!(0.0)).contains("damping"));
    assert!(with("materials", json!({"ghost": {"young_modulus_pa": 1e9, "poisson_ratio": 0.3, "density_kg_per_m3": 1000}})).contains("names no body"));
    assert!(with("materials", json!({"bar": {"young_modulus_pa": 1e9, "poisson_ratio": 0.5, "density_kg_per_m3": 1000}})).contains("Poisson"));
    assert!(with("supports", json!([{"kind": "body", "name": "s", "body": "ghost"}])).contains("names no body"));
    assert!(with("supports", json!([{"kind": "box", "name": "s", "min_m": [5, 5, 5], "max_m": [6, 6, 6]}])).contains("holds no node"));
    assert!(with("forces", json!([{"name": "f", "position_m": [0, 0, 0], "direction": [0, 0, 0]}])).contains("direction"));
    assert!(with("cell_m", json!(0.00001)).contains("cells"));
    assert!(with("surprise", json!(1)).contains("unknown field"));
    // Held everywhere, nothing can move.
    assert!(with("supports", json!([{"kind": "body", "name": "all", "body": "bar"}])).contains("nothing can move"));
}
