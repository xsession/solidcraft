//! `optics_raytrace3d`: a Lambertian LED's on-axis irradiance against P / (π d²) and its beam and
//! field angles against cos θ, a narrow emitter's beam angle, a mirror's reflectance, a glass
//! slab's transmission against Fresnel's (1 - R) / (1 + R), a two-beam light curtain with one
//! beam broken, the shipped example end to end, and refusals of input it cannot run.
use cfd_solvers::case::Case;
use serde_json::{json, Value};
use std::path::PathBuf;

fn run(case: Value, tag: &str) -> (PathBuf, Value) {
    let case: Case = serde_json::from_value(case).unwrap();
    let dir = std::env::temp_dir().join(format!("cfd_raytrace3d_{}_{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let m = case.run(&dir).unwrap();
    assert!(m.execution_completed && m.capabilities.iter().any(|c| c == "optics_raytrace3d_v1"));
    for f in &m.files {
        assert!(dir.join(f).exists(), "missing {f}");
    }
    let report: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("optics_report.json")).unwrap()).unwrap();
    // Every watt emitted is escaped, absorbed or dropped.
    assert!(report["balance_error"].as_f64().unwrap() < 1e-9, "{}", report["balance_error"]);
    (dir, report)
}

fn refused(case: Value) -> String {
    let case: Case = match serde_json::from_value(case) {
        Ok(case) => case,
        Err(e) => return e.to_string(),
    };
    let dir = std::env::temp_dir().join(format!("cfd_raytrace3d_{}_refused", std::process::id()));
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

fn receiver<'a>(report: &'a Value, name: &str) -> &'a Value {
    report["receivers"].as_array().unwrap().iter().find(|r| r["name"] == name).unwrap()
}

fn num(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("not a number: {v}"))
}

#[test]
fn a_lambertian_led_lights_its_axis_by_the_inverse_square_law() {
    // 1 W Lambertian: I0 = P / π on the axis, so 1 m away E = 1 / π W/m². Its intensity is
    // I0 cos θ: half at 60 degrees, a tenth at 84.26.
    let (dir, report) = run(
        json!({
            "solver": "optics_raytrace3d",
            "sources": [{"name": "led", "position_m": [0, 0, 0], "direction": [0, 0, 1], "power_w": 1.0, "rays": 1_000_000,
                         "luminous_efficacy_lm_per_w": 300.0}],
            "detectors": [{"name": "wall", "center_m": [0, 0, 1], "normal": [0, 0, -1], "up": [0, 1, 0],
                           "width_m": 0.1, "height_m": 0.1, "cells": [1, 1]}],
        }),
        "lambert",
    );
    let wall = &report["detectors"][0];
    let e = num(&wall["mean_w_per_m2"]);
    let expected = 1.0 / std::f64::consts::PI;
    assert!((e / expected - 1.0).abs() < 0.06, "{e} W/m² for {expected}");
    assert!((num(&wall["mean_lux"]) / (300.0 * e) - 1.0).abs() < 1e-9);
    let far = &report["far_field"];
    assert!((num(&far["beam_angle_deg"]) - 120.0).abs() < 4.0, "{}", far["beam_angle_deg"]);
    assert!((num(&far["field_angle_deg"]) - 168.5).abs() < 4.0, "{}", far["field_angle_deg"]);
    // On the axis the intensity is P / π W/sr.
    assert!((num(&far["intensity_w_per_sr"][0]) / expected - 1.0).abs() < 0.06, "{}", far["intensity_w_per_sr"][0]);
    assert!((num(&far["intensity_cd"][0]) / (300.0 * expected) - 1.0).abs() < 0.06);
    assert!((num(&report["escaped_w"]) - 1.0).abs() < 1e-9);
    let maps: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("detectors.json")).unwrap()).unwrap();
    assert_eq!(maps[0]["irradiance_w_per_m2"].as_array().unwrap().len(), 1);
    let paths: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("ray_paths.json")).unwrap()).unwrap();
    assert_eq!(paths.as_array().unwrap().len(), 200);
}

#[test]
fn a_narrow_emitter_has_twice_its_half_angle_as_beam_angle() {
    let (_, report) = run(
        json!({
            "solver": "optics_raytrace3d",
            "sources": [{"name": "ir", "position_m": [0, 0, 0], "direction": [1, 0, 0], "half_angle_deg": 10.0, "power_w": 0.05,
                         "rays": 200_000, "wavelength_nm": 940.0}],
        }),
        "narrow",
    );
    let far = &report["far_field"];
    assert!((num(&far["beam_angle_deg"]) - 20.0).abs() < 2.0, "{}", far["beam_angle_deg"]);
    assert_eq!(far["axis"], json!([1.0, 0.0, 0.0]));
}

#[test]
fn a_mirror_returns_its_reflectance() {
    // A narrow beam along +x meets a 90 % mirror 1 m away and comes back to a receiver facing it.
    let (_, report) = run(
        json!({
            "solver": "optics_raytrace3d",
            "bodies": [cuboid("mirror", [1.0, -0.5, -0.5], [1.02, 0.5, 0.5])],
            "surfaces": {"mirror": {"kind": "mirror", "reflectance": 0.9}},
            "sources": [{"name": "s", "position_m": [0, 0, 0], "direction": [1, 0, 0], "half_angle_deg": 2.0, "power_w": 1.0, "rays": 100_000}],
            "receivers": [{"name": "back", "position_m": [0.2, 0, 0], "normal": [1, 0, 0], "radius_m": 0.3}],
        }),
        "mirror",
    );
    let back = num(&receiver(&report, "back")["power_w"]);
    assert!((back - 0.9).abs() < 0.005, "{back} W");
    assert!((num(&report["absorbed_w"]["mirror"]) - 0.1).abs() < 0.005);
}

#[test]
fn a_glass_slab_transmits_by_fresnel() {
    // n = 1.5 at normal incidence: R = 0.04 a surface, and with the light that bounces between the
    // two faces the slab transmits (1 - R) / (1 + R) = 0.9231.
    let (_, report) = run(
        json!({
            "solver": "optics_raytrace3d",
            "bodies": [cuboid("glass", [0.5, -0.3, -0.3], [0.55, 0.3, 0.3])],
            "surfaces": {"glass": {"kind": "refract", "index": 1.5}},
            "sources": [{"name": "s", "position_m": [0, 0, 0], "direction": [1, 0, 0], "half_angle_deg": 1.0, "power_w": 1.0, "rays": 200_000}],
            "receivers": [{"name": "behind", "position_m": [1.0, 0, 0], "normal": [-1, 0, 0], "radius_m": 0.3}],
        }),
        "slab",
    );
    let t = num(&receiver(&report, "behind")["power_w"]);
    let r: f64 = 0.04;
    assert!((t - (1.0 - r) / (1.0 + r)).abs() < 0.005, "{t}");
}

#[test]
fn light_bends_by_snells_law_and_leaves_a_clear_body_it_starts_in() {
    // At 45 degrees into n = 1.5 the ray inside runs at asin(sin 45° / 1.5) = 28.13° to the
    // normal, and leaves parallel to how it came.
    let (dir, _) = run(
        json!({
            "solver": "optics_raytrace3d",
            "bodies": [cuboid("glass", [0.5, -1.0, -0.3], [0.6, 1.5, 0.3])],
            "surfaces": {"glass": {"kind": "refract", "index": 1.5}},
            "sources": [{"name": "s", "position_m": [0, 0, 0], "direction": [1, 1, 0], "half_angle_deg": 0.5, "power_w": 1.0, "rays": 2000}],
            "path_rays": 500,
        }),
        "snell",
    );
    let paths: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("ray_paths.json")).unwrap()).unwrap();
    let angle = |a: &Value, b: &Value| {
        let d: Vec<f64> = (0..3).map(|k| num(&b[k]) - num(&a[k])).collect();
        (d[1].hypot(d[2]) / d[0]).atan().to_degrees()
    };
    let through: Vec<&Value> = paths.as_array().unwrap().iter().filter(|p| p["points"].as_array().unwrap().len() == 4).collect();
    assert!(through.len() > 400, "{} rays went straight through", through.len());
    let inside: f64 = through.iter().map(|p| angle(&p["points"][1], &p["points"][2])).sum::<f64>() / through.len() as f64;
    let after: f64 = through.iter().map(|p| angle(&p["points"][2], &p["points"][3])).sum::<f64>() / through.len() as f64;
    let expected = (45f64.to_radians().sin() / 1.5).asin().to_degrees();
    assert!((inside - expected).abs() < 0.2, "{inside} inside for {expected}");
    assert!((after - 45.0).abs() < 0.2, "{after} after");

    // An LED in a clear cube. Reflections off a cube's faces only flip the signs of a ray's
    // direction, so a ray whose every component is below cos θc = sqrt(1 - 1/n²) meets every face
    // beyond the critical angle and is trapped for good; the rest leave, and none is absorbed.
    let (_, report) = run(
        json!({
            "solver": "optics_raytrace3d",
            "bodies": [cuboid("dome", [-0.01, -0.01, -0.01], [0.01, 0.01, 0.01])],
            "surfaces": {"dome": {"kind": "refract", "index": 1.5}},
            "sources": [{"name": "s", "position_m": [0, 0, 0], "direction": [0, 0, 1], "power_w": 1.0, "rays": 20000}],
        }),
        "dome",
    );
    let critical = (1.0 - 1.0 / 1.5f64.powi(2)).sqrt();
    let (mut state, mut trapped, samples) = (12345u64, 0usize, 400_000usize);
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    for _ in 0..samples {
        // Lambertian about z: cos θ = sqrt(u).
        let (c, phi) = (next().sqrt(), 2.0 * std::f64::consts::PI * next());
        let s = (1.0 - c * c).sqrt();
        if [s * phi.cos(), s * phi.sin(), c].iter().all(|d| d.abs() < critical) {
            trapped += 1;
        }
    }
    let trapped = trapped as f64 / samples as f64;
    assert!((num(&report["lost_w"]) - trapped).abs() < 0.015, "{} lost for {trapped} trapped", report["lost_w"]);
    assert!((num(&report["escaped_w"]) - (1.0 - trapped)).abs() < 0.015, "{}", report["escaped_w"]);
    assert!(num(&report["absorbed_w"]["dome"]) == 0.0);
    assert!(report["notes"].as_array().unwrap().iter().any(|n| n.as_str().unwrap().contains("max_bounces")));
    assert!(report["notes"].as_array().unwrap().iter().all(|n| !n.as_str().unwrap().contains("opaque")));
}

#[test]
fn a_rod_breaks_one_beam_of_a_light_curtain() {
    // Two infrared beams 0.1 m apart; a rod in the first. Each receiver watches its own emitter.
    let (_, report) = run(
        json!({
            "solver": "optics_raytrace3d",
            "bodies": [cuboid("rod", [0.45, -0.03, -0.05], [0.55, 0.03, 0.05])],
            "test_objects": ["rod"],
            "sources": [
                {"name": "e0", "position_m": [0, 0, 0], "direction": [1, 0, 0], "half_angle_deg": 3.0, "power_w": 0.02, "rays": 100_000},
                {"name": "e1", "position_m": [0, 0.1, 0], "direction": [1, 0, 0], "half_angle_deg": 3.0, "power_w": 0.02, "rays": 100_000}
            ],
            "receivers": [
                {"name": "r0", "position_m": [1, 0, 0], "normal": [-1, 0, 0], "radius_m": 0.02, "half_fov_deg": 20.0, "paired_source": "e0"},
                {"name": "r1", "position_m": [1, 0.1, 0], "normal": [-1, 0, 0], "radius_m": 0.02, "half_fov_deg": 20.0, "paired_source": "e1"}
            ],
        }),
        "curtain",
    );
    let (r0, r1) = (receiver(&report, "r0"), receiver(&report, "r1"));
    assert_eq!(r0["blocked"], json!(true), "{r0}");
    assert_eq!(r1["blocked"], json!(false), "{r1}");
    assert!(num(&r0["fraction_of_clear"]) < 0.01);
    assert!(num(&r1["fraction_of_clear"]) > 0.99);
    assert!(num(&r0["clear_paired_power_w"]) > 0.0);
    // The neighbour's beam reaches r1 a little: the crosstalk is small but counted.
    assert!(num(&r1["crosstalk"]) < 0.2, "{}", r1["crosstalk"]);
    assert_eq!(report["blocked"], json!(["r0"]));
}

#[test]
fn the_light_curtain_example_runs() {
    let case: Value = serde_json::from_str(include_str!("../examples/light-curtain.json")).unwrap();
    let (_, report) = run(case, "example");
    assert_eq!(report["receivers"].as_array().unwrap().len(), 4);
    assert_eq!(report["blocked"], json!(["rx2"]));
}

#[test]
fn input_it_cannot_run_is_refused() {
    let source = json!({"name": "s", "position_m": [0, 0, 0], "direction": [1, 0, 0], "power_w": 1.0, "rays": 10});
    for (case, says) in [
        (json!({"solver": "optics_raytrace3d", "sources": []}), "light sources"),
        (json!({"solver": "optics_raytrace3d", "sources": [source], "surfaces": {"ghost": {"kind": "absorb"}}}), "not a body"),
        (
            json!({"solver": "optics_raytrace3d", "sources": [{"name": "s", "position_m": [0, 0, 0], "direction": [0, 0, 0], "power_w": 1.0, "rays": 10}]}),
            "direction",
        ),
        (
            json!({"solver": "optics_raytrace3d", "sources": [{"name": "s", "position_m": [0, 0, 0], "direction": [1, 0, 0], "half_angle_deg": 95.0, "power_w": 1.0, "rays": 10}]}),
            "half-intensity",
        ),
        (
            json!({"solver": "optics_raytrace3d", "sources": [{"name": "s", "position_m": [0, 0, 0], "direction": [1, 0, 0], "power_w": 1.0, "rays": 9_000_000}]}),
            "rays",
        ),
        (
            json!({"solver": "optics_raytrace3d", "sources": [source], "receivers": [{"name": "r", "position_m": [1, 0, 0], "normal": [-1, 0, 0], "radius_m": 0.01, "paired_source": "nope"}]}),
            "paired source",
        ),
        (
            json!({"solver": "optics_raytrace3d", "sources": [source], "detectors": [{"name": "d", "center_m": [1, 0, 0], "normal": [1, 0, 0], "up": [1, 0, 0], "width_m": 1, "height_m": 1, "cells": [4, 4]}]}),
            "up",
        ),
        (
            json!({"solver": "optics_raytrace3d", "sources": [source], "detectors": [{"name": "d", "center_m": [1, 0, 0], "normal": [1, 0, 0], "up": [0, 1, 0], "width_m": 1, "height_m": 1, "cells": [300, 300]}]}),
            "detector cells",
        ),
        (
            json!({"solver": "optics_raytrace3d", "sources": [source], "bodies": [cuboid("b", [1.0, 0.0, 0.0], [2.0, 1.0, 1.0])], "surfaces": {"b": {"kind": "refract", "index": 0.5}}}),
            "refractive index",
        ),
    ] {
        let error = refused(case);
        assert!(error.contains(says), "{error} should say {says}");
    }
}
