//! `xray_tube_steering`: electrons in an even field against the circle they run on and the
//! closed form while they are still speeding up, a Helmholtz pair's field, the X-ray beam's
//! turn through a fixed aperture, a core that saturates, and refusals.
use cfd_solvers::case::Case;
use serde_json::{json, Value};

fn run(case: Value, tag: &str) -> Value {
    let case: Case = serde_json::from_value(case).unwrap();
    let dir = std::env::temp_dir().join(format!("cfd_steering_{}_{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let m = case.run(&dir).unwrap();
    assert!(m.execution_completed && m.capabilities.iter().any(|c| c == "xray_tube_steering_v1"));
    assert!(dir.join("steering_paths.json").is_file());
    let report = serde_json::from_str(&std::fs::read_to_string(dir.join("steering_report.json")).unwrap()).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    report
}

fn num(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("not a number: {v}"))
}

/// Electrons fall along -z onto a flat anode at z = 0, from `height`.
fn tube(kvp: f64, height: f64, accelerating: f64) -> Value {
    json!({
        "solver": "xray_tube_steering",
        "tube": {"tube_kvp": kvp, "cathode_m": [0.0, 0.0, height], "target_m": [0.0, 0.0, 0.0],
                 "anode_normal": [0.0, 0.0, 1.0], "accelerating_m": accelerating},
        "coils": [],
        "electrons": 20,
    })
}

fn example() -> Value {
    serde_json::from_str(include_str!("../examples/xray-tube-steering.json")).unwrap()
}

#[test]
fn a_coasting_electron_runs_on_its_circle() {
    // 100 kV: pc = sqrt(100² + 2·100·511) = 334.8 keV, so p/e = 1.1167e-3 T·m; in 5 mT R = 0.2233 m.
    let mut case = tube(100.0, 0.1, 1e-5);
    case["background_field_t"] = json!([0.0, 0.005, 0.0]);
    let report = run(case, "circle");
    let r: f64 = num(&report["rigidity_t_m"]) / 0.005;
    assert!((r - 0.2233).abs() < 0.0002, "{r}");
    let expected = r - (r * r - 0.01f64).sqrt();
    let x = num(&report["focal_spot_at_rest_m"][0]);
    // The field along +y pushes an electron that flies along -z towards -x.
    assert!((x / -expected - 1.0).abs() < 2e-3, "{x} for {}", -expected);
}

#[test]
fn an_accelerating_electron_lands_two_thirds_as_far() {
    // Momentum across grows as e B z and along as sqrt(z), so x = (2/3) L² B / (p/e) while it is slow.
    let mut case = tube(1.0, 0.05, 0.05);
    case["background_field_t"] = json!([0.0, 1e-5, 0.0]);
    let report = run(case, "accelerating");
    let expected = 2.0 / 3.0 * 0.05 * 0.05 * 1e-5 / num(&report["rigidity_t_m"]);
    let x = num(&report["focal_spot_at_rest_m"][0]);
    assert!((x / -expected - 1.0).abs() < 5e-3, "{x} for {}", -expected);
}

#[test]
fn a_helmholtz_pair_gives_its_field() {
    // (4/5)^1.5 μ0 N I / R for coils of radius R, R apart: 100 A-turns at 0.1 m give 0.899 mT.
    let mut case = tube(100.0, 0.02, 0.02);
    let coil = |name: &str, y: f64| {
        json!({"name": name, "center_m": [0.0, y, 0.01], "axis": [0.0, 1.0, 0.0], "turns": 100.0,
               "inner_radius_m": 0.0995, "outer_radius_m": 0.1005, "length_m": 0.001, "current_a": 1.0})
    };
    case["coils"] = json!([coil("left", -0.05), coil("right", 0.05)]);
    let report = run(case, "helmholtz");
    let field = num(&report["points"][0]["peak_field_t"]);
    assert!((field / 8.992e-4 - 1.0).abs() < 2e-3, "{field}");
}

#[test]
fn the_current_moves_the_spot_and_turns_the_beam_the_other_way() {
    let report = run(example(), "example");
    let points = report["points"].as_array().unwrap();
    assert_eq!(points.len(), 9);
    let x = |i: usize| num(&points[i]["focal_spot_m"][0]) - num(&report["focal_spot_at_rest_m"][0]);
    // No current, no shift; the other sign goes the other way; more current goes farther.
    assert!(x(4).abs() < 1e-9 && x(8) < x(6) && x(6) < -1e-4, "{} {}", x(6), x(8));
    assert!((x(0) / -x(8) - 1.0).abs() < 1e-3);
    // Through a fixed opening 0.1 m away onto a detector 0.9 m behind it, nine times as far back.
    let landed = num(&points[8]["detector_shift_m"][0]);
    assert!((landed / (-9.0 * x(8)) - 1.0).abs() < 0.01, "{landed} for {}", x(8));
    let turned = num(&points[8]["beam_turn_deg"][0]);
    assert!((turned / (-x(8) / 0.1).atan().to_degrees() - 1.0).abs() < 0.01, "{turned}");
    let magnet = &report["coils"][0];
    assert!(num(&magnet["switch_v"]) > num(&magnet["hold_v"]) && num(&magnet["inductance_h"]) > 0.0);
    eprintln!("shift {} field {} {magnet}\n{}", x(8), points[8]["peak_field_t"], report["notes"]);
}

#[test]
fn a_core_strengthens_the_field_until_it_saturates() {
    let mut air = example();
    air["coils"][0]["core"] = Value::Null;
    let shift = |report: &Value, i: usize| num(&report["points"][i]["focal_spot_m"][0]).abs();
    let (with, without) = (run(example(), "core"), run(air, "air"));
    assert!(shift(&with, 8) > 1.5 * shift(&without, 8));
    let mut strong = example();
    strong["sweep"] = json!({"coil": "Magnet", "from": 10.0, "to": 40.0, "steps": 2});
    strong["coils"][0]["wire_diameter_m"] = Value::Null;
    let report = run(strong, "saturated");
    let flux = |i: usize| num(&report["points"][i]["core_flux_t"][0]);
    assert!(flux(0) < flux(1) && flux(1) < 0.4 && flux(1) > 0.36, "{} {}", flux(0), flux(1));
    assert!(report["notes"].to_string().contains("nears saturation"));
}

#[test]
fn input_it_cannot_run_is_refused() {
    let cases = [
        ("/tube/tube_kvp", json!(0.0), "voltage"),
        ("/tube/anode_normal", json!([0.0, 0.0, -1.0]), "normal"),
        ("/tube/accelerating_m", json!(0.5), "accelerating_m"),
        ("/coils/0/axis", json!([0.0, 0.0, 0.0]), "axis"),
        ("/coils/0/core/radius_m", json!(0.02), "fits inside"),
        ("/coils/0/wire_diameter_m", json!(0.003), "do not fit"),
        ("/sweep/coil", json!("Other"), "no coil"),
        ("/sweep/steps", json!(1), "2 to"),
        ("/aperture/up", json!([0.0, 1.0, 0.0]), "up"),
        ("/aperture", Value::Null, "needs the aperture"),
        ("/electrons", json!(0), "electrons"),
        // A field so strong that no electron gets to the anode.
        ("/background_field_t", json!([0.0, 1.0, 0.0]), "no electron"),
    ];
    for (n, (at, value, wanted)) in cases.into_iter().enumerate() {
        let mut case = example();
        case["electrons"] = json!(20);
        case["background_field_t"] = json!([0.0, 0.0, 0.0]);
        *case.pointer_mut(at).unwrap() = value;
        let case: Case = serde_json::from_value(case).unwrap();
        let dir = std::env::temp_dir().join(format!("cfd_steering_{}_refused_{n}", std::process::id()));
        let said = case.run(&dir).unwrap_err().to_string();
        let _ = std::fs::remove_dir_all(&dir);
        assert!(said.contains(wanted), "{at}: {said}");
    }
}
