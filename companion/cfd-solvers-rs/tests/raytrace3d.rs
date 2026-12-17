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
    // Tests run side by side: a folder for each refusal.
    static RUN: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let dir = std::env::temp_dir().join(format!("cfd_raytrace3d_{}_{}_refused", std::process::id(), RUN.fetch_add(1, std::sync::atomic::Ordering::Relaxed)));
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

/// A black box, 0.4 m wide and 0.1 m high inside, whose thin lid has a 20 mm square hole in its
/// middle, at z = 0.1 m.
fn box_with_hole() -> Vec<Value> {
    let (w, h, t) = (0.2, 0.1, 0.0001);
    vec![
        cuboid("floor", [-w, -w, -0.01], [w, w, -0.001]),
        cuboid("west", [-w - 0.01, -w, -0.01], [-w, w, h + t]),
        cuboid("east", [w, -w, -0.01], [w + 0.01, w, h + t]),
        cuboid("south", [-w - 0.01, -w - 0.01, -0.01], [w + 0.01, -w, h + t]),
        cuboid("north", [-w - 0.01, w, -0.01], [w + 0.01, w + 0.01, h + t]),
        cuboid("lid west", [-w, -w, h], [-0.01, w, h + t]),
        cuboid("lid east", [0.01, -w, h], [w, w, h + t]),
        cuboid("lid south", [-0.01, -w, h], [0.01, -0.01, h + t]),
        cuboid("lid north", [-0.01, 0.01, h], [0.01, w, h + t]),
    ]
}

fn hole() -> Value {
    json!({"name": "hole", "center_m": [0, 0, 0.1], "normal": [0, 0, 1], "up": [0, 1, 0], "width_m": 0.02, "height_m": 0.02})
}

fn small_detector(z: f64) -> Value {
    json!({"name": "board", "center_m": [0, 0, z], "normal": [0, 0, 1], "up": [0, 1, 0], "width_m": 0.001, "height_m": 0.001, "cells": [1, 1]})
}

#[test]
fn room_light_through_a_hole_follows_the_view_factor() {
    // A point h below a square hole of half-width a sees 4 / π · s · atan(s) of an evenly bright
    // room, with s = a / sqrt(a² + h²) (four corner rectangles of equal sides).
    let s = 0.01 / (0.01f64.powi(2) + 0.1f64.powi(2)).sqrt();
    let expected = 4.0 / std::f64::consts::PI * s * s.atan();
    let mut plain = json!({
        "solver": "optics_raytrace3d",
        "bodies": box_with_hole(),
        "room_light": {"illuminance_lux": 500.0, "rays": 200_000, "openings": [hole()]},
        "detectors": [small_detector(0.0)],
    });
    let (dir, report) = run(plain.clone(), "hole");
    let board = &report["room_light"]["detectors"][0];
    let found = num(&board["fraction_of_room"]);
    let error = num(&board["relative_standard_error"]);
    assert!(error < 0.01, "{error}");
    assert!((found / expected - 1.0).abs() < 0.02, "{found} for {expected}");
    assert!((num(&board["mean_lux"]) - 500.0 * found).abs() < 1e-9);
    assert_eq!(board["by_opening"]["hole"], json!(1.0), "{board}");
    assert!((num(&board["line_of_sight_share"]) - 1.0).abs() < 1e-9, "black walls pass nothing on");
    let maps: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("detectors.json")).unwrap()).unwrap();
    assert!(maps.as_array().unwrap().iter().any(|m| m["name"] == "board (room light)"));
    let paths: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("ray_paths.json")).unwrap()).unwrap();
    assert!(paths.as_array().unwrap().iter().any(|p| p["source"] == "room light" && p["end"] == "detector"));

    // With grey walls light also comes off them: more than before, and the same whether or not
    // the rays are aimed at the hole, which only makes the answer surer.
    plain["default_surface"] = json!({"kind": "diffuse", "reflectance": 0.5});
    plain["room_light"]["rays"] = json!(1_000_000);
    let aimed = run(plain.clone(), "aimed").1["room_light"]["detectors"][0].clone();
    plain["room_light"]["openings"] = json!([]);
    let blind = run(plain, "blind").1["room_light"]["detectors"][0].clone();
    let (a, b) = (num(&aimed["fraction_of_room"]), num(&blind["fraction_of_room"]));
    let (ea, eb) = (a * num(&aimed["relative_standard_error"]), b * num(&blind["relative_standard_error"]));
    assert!(a > 1.05 * expected, "{a} over {expected}");
    assert!((a - b).abs() < 4.0 * ea.hypot(eb), "{a} ± {ea} and {b} ± {eb}");
    assert!(ea < 0.5 * eb, "{ea} against {eb}");
}

#[test]
fn foam_passes_light_as_an_absorbing_and_a_scattering_layer_do() {
    // A wide slab 10 mm thick, the detector right under it. Absorbing only, even light fades as
    // 2 E3(τ). Scattering only, the share that gets through is that of a grey layer in radiative
    // equilibrium between black walls: 0.5532 at τ = 1 and 0.3900 at τ = 2.
    for (scattering, absorption, expected) in [(0.0, 100.0, 0.219_383_9), (0.0, 1000.0, 7.0975e-6), (100.0, 0.0, 0.5532), (200.0, 0.0, 0.3900)] {
        let (_, report) = run(
            json!({
                "solver": "optics_raytrace3d",
                "bodies": [cuboid("sponge", [-1.0, -1.0, 0.0], [1.0, 1.0, 0.01]), cuboid("floor", [-1.0, -1.0, -0.02], [1.0, 1.0, -0.0006])],
                "surfaces": {"sponge": {"kind": "foam", "scattering_per_m": scattering, "absorption_per_m": absorption}},
                "room_light": {"illuminance_lux": 1000.0, "rays": 400_000},
                "detectors": [small_detector(-0.0005)],
            }),
            "foam",
        );
        let board = &report["room_light"]["detectors"][0];
        let (found, error) = (num(&board["fraction_of_room"]), num(&board["relative_standard_error"]));
        assert!((found / expected - 1.0).abs() < (4.0 * error).max(0.005), "{found} for {expected} ± {error}");
        assert_eq!(board["through"]["sponge"], json!(1.0), "{board}");
    }
    // The same layer lit from a lamp: forward and backward agree.
    let (_, report) = run(
        json!({
            "solver": "optics_raytrace3d",
            "bodies": [cuboid("sponge", [-1.0, -1.0, 0.0], [1.0, 1.0, 0.01])],
            "surfaces": {"sponge": {"kind": "foam", "scattering_per_m": 100.0, "absorption_per_m": 0.0}},
            "sources": [{"name": "s", "position_m": [0, 0, -0.0005], "direction": [0, 0, 1], "power_w": 1.0, "rays": 400_000}],
            "receivers": [{"name": "above", "position_m": [0, 0, 0.0101], "normal": [0, 0, 1], "radius_m": 0.9},
                          {"name": "up", "position_m": [0, 0, 0.0101], "normal": [0, 0, -1], "radius_m": 0.9}],
        }),
        "foam_lamp",
    );
    let up = num(&receiver(&report, "up")["power_w"]);
    assert!((up - 0.5532).abs() < 0.005, "{up}");
    assert_eq!(num(&receiver(&report, "above")["power_w"]), 0.0);
}

#[test]
fn a_spinning_blade_passes_the_light_of_its_mean_over_a_turn() {
    // A blade over x > 0, 50 mm above the hole: standing still it hides the room from the cell on
    // the left, which looks up to the right, and not from the one on the right. Turning, it hides
    // it from each half the time.
    let mut bodies = box_with_hole();
    bodies.push(cuboid("blade", [0.0, -0.3, 0.15], [0.3, 0.3, 0.151]));
    let case = |spinning: Value| {
        json!({
            "solver": "optics_raytrace3d",
            "bodies": bodies,
            "room_light": {"illuminance_lux": 500.0, "rays": 400_000, "openings": [hole()], "spinning": spinning},
            "detectors": [{"name": "board", "center_m": [0, 0, 0], "normal": [0, 0, 1], "up": [0, 1, 0], "width_m": 0.1, "height_m": 0.001, "cells": [51, 1]}],
        })
    };
    let ends = |tag: &str, spinning: Value| {
        let (dir, _) = run(case(spinning), tag);
        let maps: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("detectors.json")).unwrap()).unwrap();
        let map = maps.as_array().unwrap().iter().find(|m| m["name"] == "board (room light)").unwrap().clone();
        // The plane's width runs along up × normal = +x.
        let lux = map["illuminance_lux"].as_array().unwrap().clone();
        let mean = |r: std::ops::Range<usize>| r.clone().map(|i| num(&lux[i])).sum::<f64>() / r.len() as f64;
        (mean(0..5), mean(46..51))
    };
    let (left, right) = ends("still", json!([]));
    assert!(left < 1e-9 && right > 1.0, "{left} and {right}");
    let (l, r) = ends("spinning", json!([{"body": "blade", "center_m": [0, 0, 0], "axis": [0, 0, 1]}]));
    for v in [l, r] {
        assert!((v / right - 0.5).abs() < 0.03, "{l} and {r} of {right}");
    }
}

#[test]
fn room_light_it_cannot_follow_is_refused() {
    let case =
        |room: Value, detectors: Value| json!({"solver": "optics_raytrace3d", "bodies": box_with_hole(), "room_light": room, "detectors": detectors});
    let board = json!([small_detector(0.0)]);
    for (case, says) in [
        (case(json!({"illuminance_lux": 500.0}), json!([])), "detector plane"),
        (case(json!({"illuminance_lux": 0.0}), board.clone()), "illuminance"),
        (case(json!({"illuminance_lux": 500.0, "rays": 60_000_000}), board.clone()), "rays"),
        (case(json!({"illuminance_lux": 500.0, "openings": [hole(), hole()]}), board.clone()), "two openings"),
        (
            case(json!({"illuminance_lux": 500.0, "spinning": [{"body": "ghost", "center_m": [0, 0, 0], "axis": [0, 0, 1]}]}), board.clone()),
            "not a body",
        ),
    ] {
        let error = refused(case);
        assert!(error.contains(says), "{error} should say {says}");
    }
    // A detector plane sunk into an opaque body says so.
    let (_, report) = run(case(json!({"illuminance_lux": 500.0, "rays": 10_000}), json!([small_detector(-0.005)])), "sunk");
    assert!(report["notes"].as_array().unwrap().iter().any(|n| n.as_str().unwrap().contains("from inside floor")), "{}", report["notes"]);
}

/// A sheet-metal box with a sponge over its intake, a baffle, and a fan at the other end. All of
/// the light at the crystal came in by the two openings, none through the box's seams. The crystal
/// sees the room between the turning blades, so most of it came straight and by the fan.
#[test]
fn the_light_leak_example_names_where_the_light_came_in() {
    let case: Value = serde_json::from_str(include_str!("../examples/detector-light-leak.json")).unwrap();
    let (_, report) = run(case, "leak_example");
    let d = &report["room_light"]["detectors"][0];
    assert!(num(&d["mean_lux"]) > 0.0 && num(&d["fraction_of_room"]) < 0.1, "{d}");
    let by = &d["by_opening"];
    assert!(num(&by["intake"]) + num(&by["fan"]) > 0.99, "{by}");
    assert!(num(&by["fan"]) > 0.9, "{by}");
    let straight = num(&d["line_of_sight_share"]);
    assert!(straight > 0.5 && straight <= num(&by["fan"]) + 1e-9, "{straight} of {by}");
}

/// Light passing a 60° prism evenly is turned by D with n = sin((D + 60°) / 2) / sin 30°. The index
/// found from D at the F, d and C lines must be the one given at d and differ between F and C as
/// the Abbe number says: V = (n_d - 1) / (n_F - n_C).
#[test]
fn a_prism_spreads_colours_by_its_abbe_number() {
    let (index, abbe) = (1.728, 28.4);
    let (h, z) = (3f64.sqrt() / 2.0, 0.5);
    let corners = [[0.0, 0.0], [1.0, 0.0], [0.5, h]];
    let vertices: Vec<[f64; 3]> = [-z, z].iter().flat_map(|z| corners.map(|c| [c[0], c[1], *z])).collect();
    let mut triangles = vec![[0, 2, 1], [3, 4, 5]];
    for (a, b) in [(0, 1), (1, 2), (2, 0)] {
        triangles.extend([[a, b, b + 3], [a, b + 3, a + 3]]);
    }
    let prism = json!({"name": "prism", "vertices": vertices, "triangles": triangles});
    // Aimed so that the yellow line runs through it parallel to its base.
    let rise = (index * 0.5f64).asin() - 30f64.to_radians();
    let direction = [rise.cos(), rise.sin(), 0.0];
    let position = [0.25 - 0.1 * direction[0], h / 2.0 - 0.1 * direction[1], 0.0];
    let found = |nm: f64| {
        let source = json!({"name": "s", "position_m": position, "direction": direction, "half_angle_deg": 0.5, "power_w": 1.0, "rays": 2000, "wavelength_nm": nm});
        let (dir, _) = run(
            json!({"solver": "optics_raytrace3d", "bodies": [prism], "surfaces": {"prism": {"kind": "refract", "index": index, "abbe_number": abbe}},
                   "sources": [source], "path_rays": 2000}),
            &format!("prism_{nm}"),
        );
        let paths: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("ray_paths.json")).unwrap()).unwrap();
        let turned: Vec<f64> = paths
            .as_array()
            .unwrap()
            .iter()
            .filter(|p| p["points"].as_array().unwrap().len() == 4)
            .map(|p| {
                let at = |i: usize, k: usize| num(&p["points"][i][k]);
                let angle = |i: usize| (at(i + 1, 1) - at(i, 1)).atan2(at(i + 1, 0) - at(i, 0));
                angle(0) - angle(2)
            })
            .collect();
        assert!(turned.len() > 1000, "{} rays went through", turned.len());
        let turn = turned.iter().sum::<f64>() / turned.len() as f64;
        (0.5 * (turn + 60f64.to_radians())).sin() / 0.5
    };
    let (blue, yellow, red) = (found(486.1327), found(587.5618), found(656.2725));
    assert!((yellow - index).abs() < 1e-3, "{yellow}");
    assert!(((yellow - 1.0) / (blue - red) / abbe - 1.0).abs() < 0.02, "{blue} {yellow} {red}");

    // Both colours from one source land apart on a screen a metre behind.
    let away = [rise.cos(), -rise.sin(), 0.0];
    let (dir, _) = run(
        json!({"solver": "optics_raytrace3d", "bodies": [prism], "surfaces": {"prism": {"kind": "refract", "index": index, "abbe_number": abbe}},
               "sources": [{"name": "s", "position_m": position, "direction": direction, "half_angle_deg": 0.5, "power_w": 1.0, "rays": 20000,
                            "spectrum": [[486.1327, 1.0], [656.2725, 1.0]]}],
               "detectors": [{"name": "screen", "center_m": [0.75 + away[0], h / 2.0 + away[1], 0.0], "normal": [-away[0], -away[1], 0.0],
                              "up": [0, 0, 1], "width_m": 0.2, "height_m": 0.1, "cells": [20, 1]}]}),
        "prism_screen",
    );
    let maps: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("detectors.json")).unwrap()).unwrap();
    let colours: Vec<f64> = maps[0]["mean_wavelength_nm"].as_array().unwrap().iter().filter_map(|v| v.as_f64()).collect();
    assert!(colours.iter().any(|nm| *nm < 490.0) && colours.iter().any(|nm| *nm > 650.0), "{colours:?}");
}
