//! `xray_anode_heat`: the heat put in against the heat held, a face heated all over against the
//! textbook's rise, a hot disc cooling by radiation against its equation, the spot's passing rise
//! by hand, a fixed anode, the rating chart, limits and refusals.
use cfd_solvers::case::anode_heat::{flash_rise, xray_part, SIGMA};
use cfd_solvers::case::Case;
use serde_json::{json, Value};
use std::f64::consts::PI;

fn try_run(case: Value, tag: &str) -> Result<Value, String> {
    let case: Case = serde_json::from_value(case).map_err(|e| e.to_string())?;
    let dir = std::env::temp_dir().join(format!("cfd_anode_{}_{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let m = case.run(&dir).map_err(|e| e.to_string())?;
    assert!(m.execution_completed && m.capabilities.iter().any(|c| c == "xray_anode_heat_v1"));
    let report = serde_json::from_str(&std::fs::read_to_string(dir.join("anode_report.json")).unwrap()).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    Ok(report)
}

fn run(case: Value, tag: &str) -> Value {
    try_run(case, tag).unwrap()
}

fn num(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("not a number: {v}"))
}

fn last(v: &Value) -> f64 {
    num(v.as_array().unwrap().last().unwrap())
}

fn close(a: f64, b: f64, part: f64) {
    assert!((a - b).abs() <= part * b.abs(), "{a} against {b}");
}

/// A turning tungsten-on-molybdenum disc that neither radiates nor is held.
fn disc() -> Value {
    json!({
        "solver": "xray_anode_heat",
        "anode": {
            "diameter_m": 0.12, "track_diameter_m": 0.09, "rotation_hz": 150.0, "angle_deg": 10.0,
            "layers": [{"material": "tungsten", "thickness_m": 0.001}, {"material": "molybdenum", "thickness_m": 0.01}],
            "emissivity_top": 0.0, "emissivity_bottom": 0.0, "emissivity_rim": 0.0
        },
        "focal_spot_m": [0.001, 0.001],
        "exposures": [{"name": "Shot", "kv": 100.0, "ma": 200.0, "seconds": 2.0, "pause_s": 5.0}],
        "rating_s": []
    })
}

#[test]
fn the_heat_put_in_is_the_heat_held() {
    let r = run(disc(), "energy");
    let heat = 100.0 * 200.0 * (1.0 - xray_part(74.0, 100.0)) * 2.0;
    close(last(&r["stored_j"]), heat, 1e-6);
    // Tungsten 1 mm and molybdenum 10 mm of a 120 mm disc.
    let area = PI * 0.06 * 0.06;
    close(num(&r["heat_capacity_j_per_k"]), area * (0.001 * 19_300.0 * 150.0 + 0.01 * 10_200.0 * 300.0), 1e-9);
    close(last(&r["anode_c"]) - 25.0, heat / num(&r["heat_capacity_j_per_k"]), 1e-6);
    // After the pause the track is nearly as cool as the rest, the spot long gone.
    assert!(last(&r["focal_c"]) < last(&r["anode_c"]) + 60.0 && num(&r["hottest_focal_c"]) > 600.0, "{}", r["hottest_focal_c"]);
}

#[test]
fn a_face_heated_all_over_rises_as_a_half_space_does() {
    // The track spans the face from the bore to the rim: the heat only goes down.
    let mut case = disc();
    case["anode"] = json!({
        "diameter_m": 0.1, "bore_diameter_m": 0.02, "track_diameter_m": 0.06, "rotation_hz": 100.0, "angle_deg": 30.0,
        "layers": [{"material": "tungsten", "thickness_m": 0.05}],
        "emissivity_top": 0.0, "emissivity_bottom": 0.0, "emissivity_rim": 0.0
    });
    case["focal_spot_m"] = json!([0.001, 0.02]);
    case["exposures"] = json!([{"name": "Shot", "kv": 100.0, "ma": 300.0, "seconds": 0.5}]);
    case["cells"] = json!([16, 60]);
    let r = run(case, "halfspace");
    let heat = 100.0 * 300.0 * (1.0 - xray_part(74.0, 100.0));
    let flux = heat / (PI * (0.05 * 0.05 - 0.01 * 0.01));
    let rise = 2.0 * flux * (0.5 / (PI * 118.0 * 19_300.0 * 150.0)).sqrt();
    close(last(&r["track_c"]) - 25.0, rise, 0.02);
}

#[test]
fn a_hot_disc_cools_by_radiation_as_its_equation_says() {
    let mut case = disc();
    case["anode"]["start_c"] = json!(1200.0);
    case["anode"]["emissivity_top"] = json!(0.8);
    case["anode"]["emissivity_bottom"] = json!(0.5);
    case["exposures"] = json!([{"name": "Tick", "kv": 100.0, "ma": 0.001, "seconds": 0.001}]);
    case["cooldown_s"] = json!(600.0);
    let r = run(case, "cooling");
    // dT/dt = -(e1 + e2) sigma A (T^4 - Tr^4) / C, by small steps.
    let (area, capacity) = (PI * 0.06 * 0.06, num(&r["heat_capacity_j_per_k"]));
    let (mut t, room) = (1473.15_f64, 298.15_f64);
    let mut halved = None;
    for step in 0..600_000 {
        t -= 1e-3 * 1.3 * SIGMA * area * (t.powi(4) - room.powi(4)) / capacity;
        if halved.is_none() && t - room <= 0.5 * 1175.0 {
            halved = Some(step as f64 * 1e-3);
        }
    }
    // The disc is not quite one temperature: its faces are cooler than its middle.
    close(last(&r["anode_c"]) + 273.15, t, 0.01);
    close(num(&r["cooldown_half_s"]), halved.unwrap(), 0.03);
}

#[test]
fn the_spots_passing_rise_is_the_textbooks() {
    let (rise, dwell) = flash_rise(50_000.0, 0.001, 0.008, 0.1, 150.0, 118.0, 19_300.0 * 150.0);
    close(dwell, 0.001 / (PI * 0.1 * 150.0), 1e-12);
    let flux = 50_000.0 / (0.001 * 0.008) * (1.0 - 0.001 / (PI * 0.1));
    close(rise, 2.0 * flux * (dwell / (PI * 118.0 * 19_300.0 * 150.0)).sqrt(), 1e-12);
    // In a run: the focal spot is the track and this rise, and a faster anode has less of it.
    let slow = run(disc(), "flash_slow");
    let mut case = disc();
    case["anode"]["rotation_hz"] = json!(300.0);
    let fast = run(case, "flash_fast");
    let flash = |r: &Value| num(&r["exposures"][0]["flash_rise_k"]);
    close(flash(&slow) / flash(&fast), 2.0_f64.sqrt(), 1e-9);
    close(num(&slow["exposures"][0]["focal_peak_c"]) - num(&slow["exposures"][0]["track_peak_c"]), flash(&slow), 1e-9);
    close(num(&slow["exposures"][0]["x_ray_part"]), 1.1e-9 * 74.0 * 1e5, 1e-12);
}

/// A tungsten button in a copper block.
fn fixed() -> Value {
    json!({
        "solver": "xray_anode_heat",
        "anode": {
            "diameter_m": 0.04, "angle_deg": 20.0,
            "layers": [{"material": "tungsten", "thickness_m": 0.002}, {"material": "copper", "thickness_m": 0.04}]
        },
        "focal_spot_m": [0.001, 0.001],
        "exposures": [{"name": "Shot", "kv": 70.0, "ma": 8.0, "seconds": 1.0}]
    })
}

#[test]
fn a_fixed_anode_holds_its_spot_at_the_centre() {
    let r = run(fixed(), "fixed");
    // A round spot on a half-space settles at q a / k; the tungsten here is thin over copper,
    // which conducts better, so the spot stays below that and well above half of it.
    let heat = 70.0 * 8.0 * (1.0 - xray_part(74.0, 70.0));
    let radius = (0.001 * 0.001 / 20.0_f64.to_radians().sin() / PI).sqrt();
    let settled = heat / (PI * radius * radius) * radius / 118.0;
    let rise = num(&r["hottest_focal_c"]) - 25.0;
    assert!(rise < settled && rise > 0.5 * settled, "{rise} against {settled}");
    assert_eq!((num(&r["exposures"][0]["flash_rise_k"]), num(&r["dwell_s"])), (0.0, 0.0));
    // The hottest cell of the cross-section is at the centre of the heated face.
    let section = &r["section"]["temperature_c"];
    let hottest = section.as_array().unwrap().iter().flat_map(|row| row.as_array().unwrap()).map(num).fold(f64::MIN, f64::max);
    assert_eq!(num(&section[0][0]), hottest);
    assert_eq!(section[0].as_array().unwrap().len() + 1, r["section"]["r_m"].as_array().unwrap().len());
}

#[test]
fn the_rating_chart_falls_with_time_and_a_run_at_its_power_just_reaches_the_limit() {
    let mut case = disc();
    case["rating_s"] = json!([0.1, 1.0, 10.0, 100.0]);
    let r = run(case.clone(), "rating");
    let chart = r["rating"].as_array().unwrap();
    let powers: Vec<f64> = chart.iter().map(|p| num(&p["power_w"])).collect();
    assert!(powers.windows(2).all(|w| w[1] < w[0]), "{powers:?}");
    assert_eq!((chart[0]["limited_by"].as_str(), chart[3]["limited_by"].as_str()), (Some("track"), Some("anode")));
    // Ten seconds at the chart's power: the spot ends at its limit (no radiation in this disc).
    case["exposures"] = json!([{"name": "Rated", "kv": 100.0, "ma": powers[2] / 100.0, "seconds": 10.0}]);
    let at = run(case.clone(), "rated");
    close(num(&at["hottest_focal_c"]), 2600.0, 0.01);
    assert!(at["passed"].as_array().unwrap().len() <= 1, "{}", at["passed"]);
    // A tenth more passes it, and the report says where.
    case["exposures"][0]["ma"] = json!(1.1 * powers[2] / 100.0);
    let over = run(case, "over");
    let passed = &over["passed"][0];
    assert_eq!(
        (passed["limit"].as_str(), passed["exposure"].as_str(), num(&passed["repeat"])),
        (Some("track"), Some("Rated"), 1.0),
        "{}",
        over["passed"]
    );
}

#[test]
fn a_housing_warms_by_what_the_anode_gives_it_and_cools_to_the_room() {
    let mut case = disc();
    case["anode"]["emissivity_top"] = json!(0.5);
    case["anode"]["emissivity_bottom"] = json!(0.8);
    case["anode"]["start_c"] = json!(1000.0);
    case["housing"] = json!({"heat_capacity_j_per_k": 20_000.0, "cooling_w_per_k": 50.0, "bearing_w_per_k": 1.0});
    case["exposures"] = json!([{"name": "Tick", "kv": 100.0, "ma": 0.001, "seconds": 0.001}]);
    case["cooldown_s"] = json!(20_000.0);
    let r = run(case, "housing");
    let peak = num(&r["hottest_housing_c"]);
    // All the anode's heat cannot warm the housing by more than their capacities allow.
    let most = 25.0 + 975.0 * num(&r["heat_capacity_j_per_k"]) / 20_000.0;
    assert!(peak > 30.0 && peak < most, "{peak} below {most}");
    assert!(last(&r["housing_c"]) < 26.0 && last(&r["anode_c"]) < 30.0, "{} {}", last(&r["housing_c"]), last(&r["anode_c"]));
}

#[test]
fn the_example_runs_and_impossible_tubes_are_refused() {
    let example: Value = serde_json::from_str(include_str!("../examples/xray-anode-heat.json")).unwrap();
    let r = run(example, "example");
    assert_eq!(r["exposures"].as_array().unwrap().len(), 2);
    assert!(r["times_s"].as_array().unwrap().len() <= 1300 && num(&r["stored_peak_part"]) > 0.05);
    for edit in [
        (|c: &mut Value| c["anode"]["rotation_hz"] = json!(0.0)) as fn(&mut Value),
        |c| c["anode"]["track_diameter_m"] = json!(0.119),
        |c| c["anode"]["layers"] = json!([]),
        |c| c["anode"]["layers"][0]["thickness_m"] = json!(0.00001),
        |c| c["anode"]["emissivity_top"] = json!(1.5),
        |c| c["focal_spot_m"] = json!([0.0, 0.001]),
        |c| c["exposures"] = json!([]),
        |c| c["exposures"][0]["kv"] = json!(f64::NAN),
        |c| c["repeats"] = json!(5000),
        |c| c["cells"] = json!([4, 4]),
        |c| c["limits"] = json!({"track_c": 5000.0}),
        |c| c["anode"]["colour"] = json!("red"),
    ] {
        let mut case = disc();
        edit(&mut case);
        assert!(try_run(case.clone(), "refused").is_err(), "{case}");
    }
    let mut case = fixed();
    case["anode"]["bore_diameter_m"] = json!(0.01);
    assert!(try_run(case, "refused_bore").is_err());
}
