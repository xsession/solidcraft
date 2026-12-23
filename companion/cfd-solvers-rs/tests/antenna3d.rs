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
    // The copper's thickness makes the patch longer too: Wheeler's t/π · (1 + ln 2h/t).
    let copper: f64 = 0.035;
    let thick = copper / std::f64::consts::PI * (1.0 + (2.0 * h / copper).ln());
    let formula = 299_792_458.0 / (2.0 * (l + thick + 2.0 * longer) * MM * e.sqrt());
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

/// An upright prism over a polygon (mm); with a hole of the same shape, a tube.
fn prism(name: &str, outline: &[[f64; 2]], z: [f64; 2]) -> Value {
    let n = outline.len();
    let vertices: Vec<[f64; 3]> = z.iter().flat_map(|z| outline.iter().map(move |p| [p[0] * MM, p[1] * MM, z * MM])).collect();
    let mut triangles: Vec<[usize; 3]> = (1..n - 1).flat_map(|i| [[0, i + 1, i], [n, n + i, n + i + 1]]).collect();
    for i in 0..n {
        let j = (i + 1) % n;
        triangles.extend([[i, j, n + j], [i, n + j, n + i]]);
    }
    json!({"name": name, "vertices": vertices, "triangles": triangles})
}

fn circle(r: f64, n: usize) -> Vec<[f64; 2]> {
    (0..n).map(|i| (i as f64 + 0.5) / n as f64 * std::f64::consts::TAU).map(|a| [r * a.cos(), r * a.sin()]).collect()
}

fn board(er: f64) -> Value {
    json!({"kind": "dielectric", "relative_permittivity": er, "loss_tangent": 0.002})
}

/// A patch, probe-fed at `feed` (mm) on a 1.524 mm board: where it matches best.
fn patch_resonance(tag: &str, patch: Value, feed: [f64; 2], cells: f64) -> f64 {
    let at = |z: f64| [feed[0] * MM, feed[1] * MM, z];
    let r = report(
        tag,
        json!({"solver": "antenna_fdtd3d", "bodies": [block("board", [-35.0, -35.0, 0.0], [35.0, 35.0, 1.524]), block("ground", [-35.0, -35.0, -0.035], [35.0, 35.0, 0.0]), patch],
            "materials": {"board": board(3.38), "ground": metal(), "patch": metal()},
            "ports": [{"name": "feed", "from_m": at(0.0), "to_m": at(1.524e-3)}],
            "start_hz": 2.0e9, "stop_hz": 3.0e9, "points": 401, "emission_points": 0, "cells_per_wavelength": cells}),
    );
    number(&r["best_match"]["frequency_hz"])
}

/// Metal that lies across the grid is cut, not stepped: the same patch turned by 45 degrees
/// resonates within 1.5 % of the same frequency.
#[test]
fn a_turned_patch_resonates_as_the_straight_one() {
    let half = 16.0;
    let corners = [[-half, -half], [half, -half], [half, half], [-half, half]];
    let straight = patch_resonance("straight", prism("patch", &corners, [1.524, 1.559]), [8.0, 0.0], 18.0);
    for (degrees, cells) in [(45.0f64, 18.0), (20.0, 18.0), (45.0, 24.0)] {
        let (sin, cos) = degrees.to_radians().sin_cos();
        let turn = |c: [f64; 2]| [cos * c[0] - sin * c[1], sin * c[0] + cos * c[1]];
        let turned = patch_resonance(&format!("turned{degrees}-{cells}"), prism("patch", &corners.map(turn), [1.524, 1.559]), turn([8.0, 0.0]), cells);
        println!("{degrees} degrees, {cells} cells: {turned} for {straight}");
        assert!((turned / straight - 1.0).abs() < 0.015, "{turned} turned by {degrees}, {straight} straight");
    }
}

/// A round patch: the TM11 resonance of the cavity model.
#[test]
fn a_round_patch_resonates_where_the_formula_says() {
    let (a, h, er) = (19.0f64, 1.524f64, 3.38f64);
    let best = patch_resonance("round", prism("patch", &circle(a, 64), [1.524, 1.559]), [6.0, 0.0], 18.0);
    let wide = a * (1.0 + 2.0 * h / (std::f64::consts::PI * a * er) * ((std::f64::consts::PI * a / (2.0 * h)).ln() + 1.7726)).sqrt();
    let formula = 1.8412 * 299_792_458.0 / (std::f64::consts::TAU * wide * MM * er.sqrt());
    assert!((best / formula - 1.0).abs() < 0.03, "best at {best}, formula {formula}");
}

/// A closed round can, 80 mm across: the TM010 resonance, at 2.405 c / (2π a).
#[test]
fn a_round_can_rings_at_its_own_frequency() {
    let (a, high) = (40.0, 30.0);
    let mut can = prism("can", &circle(a + 4.0, 72), [-4.0, high + 4.0]);
    let hollow = prism("hollow", &circle(a, 72), [0.0, high]);
    let n = can["vertices"].as_array().unwrap().len() as u64;
    let inner: Vec<Value> = hollow["triangles"].as_array().unwrap().iter().map(|t| json!([t[0].as_u64().unwrap() + n, t[2].as_u64().unwrap() + n, t[1].as_u64().unwrap() + n])).collect();
    can["vertices"].as_array_mut().unwrap().extend(hollow["vertices"].as_array().unwrap().iter().cloned());
    can["triangles"].as_array_mut().unwrap().extend(inner);
    let r = report(
        "can",
        json!({"solver": "antenna_fdtd3d", "bodies": [can, block("post", [9.5, -0.5, 2.0], [10.5, 0.5, 3.0])], "materials": {"can": metal(), "post": metal()},
            "ports": [{"name": "p", "from_m": [0.01, 0.0, 0.0], "to_m": [0.01, 0.0, 0.002], "resistance_ohm": 2000.0}],
            "start_hz": 2.0e9, "stop_hz": 3.4e9, "emission_points": 0, "margin_m": 0.03}),
    );
    let expected = 2.404_825 * 299_792_458.0 / (std::f64::consts::TAU * a * MM);
    let found: Vec<f64> = r["resonances"].as_array().unwrap().iter().map(|x| number(&x["frequency_hz"])).collect();
    assert!(found.iter().any(|f| (f / expected - 1.0).abs() < 0.015), "{found:?} for {expected}");
    assert!(number(&r["grid"]["energy_left_db"][0]) < -40.0, "{}", r["grid"]);
}

/// Parts between a strip and its ground, half-way along: the transmission their impedance leaves.
#[test]
fn parts_soldered_to_a_line_load_it_as_they_should() {
    let line = |tag: &str, part: Value| {
        report(
            tag,
            json!({"solver": "antenna_fdtd3d",
                "bodies": [block("board", [0.0, -5.0, 0.0], [12.0, 5.0, 0.508]), block("ground", [0.0, -5.0, -0.035], [12.0, 5.0, 0.0]), block("strip", [0.0, -0.54, 0.508], [12.0, 0.54, 0.543])],
                "materials": {"board": board(3.66), "ground": metal(), "strip": metal()},
                "ports": [{"name": "in", "from_m": [0.0, 0.0, 0.0], "to_m": [0.0, 0.0, 0.000508], "across_m": [0.0, 0.00108, 0.0]},
                    {"name": "out", "from_m": [0.012, 0.0, 0.0], "to_m": [0.012, 0.0, 0.000508], "across_m": [0.0, 0.00108, 0.0], "excited": false}],
                "lumped": [part], "start_hz": 0.5e9, "stop_hz": 3.0e9, "points": 51, "emission_points": 0}),
        )
    };
    let at = json!({"name": "x", "from_m": [0.006, 0.0, 0.0], "to_m": [0.006, 0.0, 0.000508], "across_m": [0.0, 0.00108, 0.0]});
    let tau = std::f64::consts::TAU;
    type Y = fn(f64) -> (f64, f64);
    let cases: [(&str, Value, Y); 5] = [
        ("r", json!({"resistance_ohm": 50.0}), |_| (0.02, 0.0)),
        ("c", json!({"capacitance_f": 1e-12}), |w| (0.0, w * 1e-12)),
        ("l", json!({"inductance_h": 3e-9}), |w| (0.0, -1.0 / (w * 3e-9))),
        ("trap", json!({"resistance_ohm": 2.0, "inductance_h": 5e-9, "capacitance_f": 2e-12}), |w| { let (r, x) = (2.0, w * 5e-9 - 1.0 / (w * 2e-12)); (r / (r * r + x * x), -x / (r * r + x * x)) }),
        ("tank", json!({"resistance_ohm": 400.0, "inductance_h": 3e-9, "capacitance_f": 2e-12, "parallel": true}), |w| (1.0 / 400.0, w * 2e-12 - 1.0 / (w * 3e-9))),
    ];
    std::thread::scope(|scope| {
        for (tag, values, admittance) in cases {
            let mut part = at.clone();
            part.as_object_mut().unwrap().extend(values.as_object().unwrap().clone());
            scope.spawn(move || {
                let r = line(&format!("part-{tag}"), part);
                for (f, re, im) in s(&r, "s21") {
                    let (g, b) = admittance(tau * f);
                    let expected = 2.0 / (2.0 + 50.0 * g).hypot(50.0 * b);
                    assert!((re.hypot(im) - expected).abs() < 0.05, "{tag}: |S21| {} for {expected} at {f}", re.hypot(im));
                }
                let heat = number(&r["lumped"][0]["at"][0]["heat_w"]);
                assert!(if ["r", "trap", "tank"].contains(&tag) { heat > 0.005 } else { heat.abs() < 0.005 }, "{tag}: {heat} W");
            });
        }
    });
}

/// A resistor across a gap in a strip, with a neighbour's pad reaching into the gap at one side.
#[test]
fn a_neighbour_beside_a_gap_does_not_bridge_it() {
    let case = |right: f64, low: f64| {
        json!({"solver": "antenna_fdtd3d",
            "bodies": [block("board", [0.0, -5.0, 0.0], [12.0, 5.0, 0.508]), block("ground", [0.0, -5.0, -0.035], [12.0, 5.0, 0.0]),
                block("left", [0.0, -0.54, 0.508], [5.8, 0.54, 0.543]), block("right", [6.2, -0.54, 0.508], [12.0, 0.54, 0.543]),
                block("beside", [5.2, low, 0.508], [right, low + 1.2, 0.543])],
            "materials": {"board": board(3.66), "ground": metal(), "left": metal(), "right": metal(), "beside": metal()},
            "ports": [{"name": "in", "from_m": [0.0, 0.0, 0.0], "to_m": [0.0, 0.0, 0.000508], "across_m": [0.0, 0.00108, 0.0]},
                {"name": "out", "from_m": [0.012, 0.0, 0.0], "to_m": [0.012, 0.0, 0.000508], "across_m": [0.0, 0.00108, 0.0], "excited": false}],
            "lumped": [{"name": "R1", "from_m": [0.0058, 0.0, 0.000508], "to_m": [0.0062, 0.0, 0.000508], "across_m": [0.0, 0.00108, 0.0], "resistance_ohm": 50.0}],
            "start_hz": 0.5e9, "stop_hz": 3.0e9, "points": 51, "emission_points": 0})
    };
    // The second one is far away, but its edge makes a cell beside the right pad so thin that
    // the pad's own widening covers it.
    std::thread::scope(|scope| {
        for (right, low) in [(5.9, 0.54), (6.15, 2.5)] {
            scope.spawn(move || {
                let r = report(&format!("gap-beside-{right}"), case(right, low));
                for (f, re, im) in s(&r, "s21") {
                    assert!((re.hypot(im) - 2.0 / 3.0).abs() < 0.05, "{right}: |S21| {} at {f}", re.hypot(im));
                }
            });
        }
    });
    let across = std::panic::catch_unwind(|| report("gap-bridged", case(6.3, -0.54)));
    assert!(across.is_err(), "metal across the gap is refused");
}
