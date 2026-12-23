//! `antenna_fdtd3d` against antennas and lines whose behaviour is known.
use cfd_solvers::case::Case;
use serde_json::{json, Value};
use std::path::PathBuf;

const MM: f64 = 1e-3;

fn block(name: &str, low: [f64; 3], high: [f64; 3]) -> Value {
    let vertices: Vec<[f64; 3]> = (0..8).map(|i| [0, 1, 2].map(|a| MM * if (i >> a) & 1 == 1 { high[a] } else { low[a] })).collect();
    let mut triangles = Vec::new();
    for q in [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]] {
        triangles.push([q[0], q[1], q[2]]);
        triangles.push([q[0], q[2], q[3]]);
    }
    json!({"name": name, "vertices": vertices, "triangles": triangles})
}

fn metal() -> Value {
    json!({"kind": "conductor"})
}

fn report(tag: &str, case: Value) -> Value {
    let out: PathBuf = std::env::temp_dir().join(format!("cfd-antenna-{tag}-{}", std::process::id()));
    let case: Case = serde_json::from_value(case).unwrap();
    case.run(&out).unwrap();
    let value = serde_json::from_str(&std::fs::read_to_string(out.join("antenna_report.json")).unwrap()).unwrap();
    std::fs::remove_dir_all(&out).unwrap();
    value
}

fn number(v: &Value) -> f64 {
    v.as_f64().unwrap()
}

/// A scattering parameter: (frequency, real, imaginary).
fn s(report: &Value, name: &str) -> Vec<(f64, f64, f64)> {
    let list = |v: &Value| v.as_array().unwrap().iter().map(number).collect::<Vec<_>>();
    let (f, re, im) = (list(&report["frequency_hz"]), list(&report["s"][name][0]), list(&report["s"][name][1]));
    (0..f.len()).map(|i| (f[i], re[i], im[i])).collect()
}

/// A thin half-wave dipole: about 73 ohm where it resonates, a little under half a wavelength
/// long, 2.15 dBi, and the field a lossless dipole makes.
#[test]
fn a_half_wave_dipole_resonates_and_radiates_as_it_should() {
    let half = 0.5;
    let r = report(
        "dipole",
        json!({"solver": "antenna_fdtd3d",
            "bodies": [block("up", [-half, -half, 1.0], [half, half, 75.0]), block("down", [-half, -half, -75.0], [half, half, -1.0])],
            "materials": {"up": metal(), "down": metal()},
            "ports": [{"name": "gap", "from_m": [0.0, 0.0, -0.001], "to_m": [0.0, 0.0, 0.001], "resistance_ohm": 73.0}],
            "start_hz": 0.5e9, "stop_hz": 1.5e9, "field_hz": [0.93e9]}),
    );
    let z: Vec<(f64, f64, f64)> = s(&r, "s11")
        .into_iter()
        .map(|(f, a, b)| {
            let d = (1.0 - a).powi(2) + b * b;
            (f, 73.0 * (1.0 - a * a - b * b) / d, 73.0 * 2.0 * b / d)
        })
        .collect();
    let at = z.windows(2).find(|w| w[0].2 < 0.0 && w[1].2 >= 0.0).unwrap()[1];
    let wavelengths = 0.15 * at.0 / 299_792_458.0;
    assert!((0.44..0.49).contains(&wavelengths), "resonates {wavelengths} wavelengths long");
    assert!((65.0..80.0).contains(&at.1), "{} ohm at resonance", at.1);
    let field = &r["fields"][0];
    assert!((number(&field["directivity_dbi"]) - 2.15).abs() < 0.15, "{field}");
    assert!((number(&field["peak_theta_deg"]) - 90.0).abs() < 6.0, "{field}");
    assert!((number(&field["balance"]) - 1.0).abs() < 0.03, "{field}");
    // 1 W into a lossless dipole: sqrt(30 · 1.64 · P) / r in the strongest direction.
    let near = r["emission"]["points"].as_array().unwrap().iter().min_by(|a, b| (number(&a["frequency_hz"]) - 0.95e9).abs().total_cmp(&(number(&b["frequency_hz"]) - 0.95e9).abs())).unwrap();
    let expected = (30.0f64 * 1.64 * number(&near["accepted_w"])).sqrt() / 3.0;
    assert!((number(&near["field_v_per_m"]) / expected - 1.0).abs() < 0.04, "{near} against {expected}");
}

/// The patch antenna example: resonance within 3 % of the transmission-line formula, a beam
/// straight up, and every watt accounted for.
#[test]
fn a_patch_antenna_resonates_where_the_formula_says() {
    let case: Value = serde_json::from_str(include_str!("../examples/patch-antenna.json")).unwrap();
    let r = report("patch", case);
    let (er, h, w, l): (f64, f64, f64, f64) = (3.38, 1.524, 40.0, 32.0);
    let e = 0.5 * (er + 1.0) + 0.5 * (er - 1.0) / (1.0 + 12.0 * h / w).sqrt();
    let longer = 0.412 * h * (e + 0.3) * (w / h + 0.264) / ((e - 0.258) * (w / h + 0.8));
    let formula = 299_792_458.0 / (2.0 * (l + 2.0 * longer) * MM * e.sqrt());
    let best = number(&r["best_match"]["frequency_hz"]);
    assert!((best / formula - 1.0).abs() < 0.03, "best at {best}, formula {formula}");
    assert!(number(&r["best_match"]["s11_db"]) < -12.0, "{}", r["best_match"]);
    let field = &r["fields"][0];
    assert!((5.5..7.5).contains(&number(&field["directivity_dbi"])), "{field}");
    assert!(number(&field["peak_theta_deg"]) <= 15.0, "{field}");
    assert!((number(&field["balance"]) - 1.0).abs() < 0.03, "{field}");
    let heat = &field["heat_w"];
    assert!(number(&heat["board"]) > number(&heat["patch"]) && number(&heat["patch"]) > 0.0, "{heat}");
    assert!((0.75..1.0).contains(&number(&field["efficiency"])), "{field}");
}

/// A 50 ohm microstrip line passes a wave on with little reflection and the right delay, and
/// both ports give the same transmission.
#[test]
fn a_microstrip_line_is_matched_reciprocal_and_delays() {
    let r = report(
        "line",
        json!({"solver": "antenna_fdtd3d",
            "bodies": [block("board", [0.0, -7.0, 0.0], [30.0, 7.0, 0.508]), block("ground", [0.0, -7.0, -0.035], [30.0, 7.0, 0.0]),
                block("strip", [0.0, -0.54, 0.508], [30.0, 0.54, 0.543])],
            "materials": {"board": {"kind": "dielectric", "relative_permittivity": 3.66, "loss_tangent": 0.0037}, "ground": metal(), "strip": metal()},
            "ports": [{"name": "in", "from_m": [0.0, 0.0, 0.0], "to_m": [0.0, 0.0, 0.000508], "across_m": [0.0, 0.00108, 0.0]},
                {"name": "out", "from_m": [0.03, 0.0, 0.0], "to_m": [0.03, 0.0, 0.000508], "across_m": [0.0, 0.00108, 0.0]}],
            "start_hz": 1.0e9, "stop_hz": 4.0e9, "points": 61, "emission_points": 0}),
    );
    let (s11, s21, s12) = (s(&r, "s11"), s(&r, "s21"), s(&r, "s12"));
    let effective = 0.5 * 4.66 + 0.5 * 2.66 / (1.0 + 12.0 * 0.508f64 / 1.08).sqrt();
    let delay = 0.03 * effective.sqrt() / 299_792_458.0;
    for ((a, b), c) in s11.iter().zip(&s21).zip(&s12) {
        assert!(a.1.hypot(a.2) < 0.06, "S11 {} at {}", a.1.hypot(a.2), a.0);
        assert!(b.1.hypot(b.2) > 0.97, "S21 {} at {}", b.1.hypot(b.2), b.0);
        assert!((b.1 - c.1).hypot(b.2 - c.2) < 0.01, "S21 and S12 differ at {}", b.0);
        // The phase, unwrapped by the expected delay.
        let turned = b.2.atan2(b.1) + std::f64::consts::TAU * b.0 * delay;
        let turned = (turned + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI;
        assert!(turned.abs() < 0.06 * std::f64::consts::TAU * b.0 * delay, "the delay is off by {turned} rad at {}", b.0);
    }
}

#[test]
fn a_case_that_cannot_run_says_why() {
    let case = |ports: Value, materials: Value| {
        json!({"solver": "antenna_fdtd3d", "bodies": [block("a", [0.0; 3], [10.0; 3])], "materials": materials, "ports": ports, "start_hz": 1e9, "stop_hz": 2e9})
    };
    let why = |c: Value| {
        let out = std::env::temp_dir().join(format!("cfd-antenna-refused-{}", std::process::id()));
        let case: Case = serde_json::from_value(c).unwrap();
        let text = case.run(&out).unwrap_err().to_string();
        let _ = std::fs::remove_dir_all(&out);
        text
    };
    let port = json!([{"name": "p", "from_m": [0.0, 0.0, 0.0], "to_m": [0.0, 0.001, 0.001]}]);
    assert!(why(case(port, json!({"a": metal()}))).contains("exactly one axis"));
    assert!(why(case(json!([]), json!({"a": metal()}))).contains("ports"));
    let inside = json!([{"name": "p", "from_m": [0.005, 0.005, 0.002], "to_m": [0.005, 0.005, 0.008]}]);
    assert!(why(case(inside.clone(), json!({"a": metal()}))).contains("bridged"));
    assert!(why(case(inside, json!({}))).contains("no material"));
}
