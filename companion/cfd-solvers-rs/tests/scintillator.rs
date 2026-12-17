//! `xray_scintillator`: absorption against Beer and Lambert's law with published coefficients, the
//! dose in air per photon, K fluorescence reaching the neighbours only above the K edge, the light
//! a clear and a lossless pixel collect, a tube's spectrum, stray light against the signal, and
//! refusals of input it cannot run.
use cfd_solvers::case::Case;
use serde_json::{json, Value};

fn run(case: Value, tag: &str) -> Value {
    let case: Case = serde_json::from_value(case).unwrap();
    let dir = std::env::temp_dir().join(format!("cfd_scintillator_{}_{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let m = case.run(&dir).unwrap();
    assert!(m.execution_completed && m.capabilities.iter().any(|c| c == "xray_scintillator_v1"));
    let report: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("scintillator_report.json")).unwrap()).unwrap();
    assert!(num(&report["balance_error"]) < 1e-9, "{}", report["balance_error"]);
    report
}

fn refused(case: Value) -> String {
    let case: Case = match serde_json::from_value(case) {
        Ok(case) => case,
        Err(e) => return e.to_string(),
    };
    let dir = std::env::temp_dir().join(format!("cfd_scintillator_{}_refused", std::process::id()));
    case.run(&dir).unwrap_err().to_string()
}

fn num(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("not a number: {v}"))
}

/// Photons of one energy on GOS pixels of 1 mm pitch, 1.4 mm thick.
fn gos(kev: f64) -> Value {
    json!({
        "solver": "xray_scintillator",
        "beam": {"spectrum": [[kev, 1.0]]},
        "array": {"crystal": "gos", "thickness_mm": 1.4, "pitch_mm": [1.0, 1.0], "septum_mm": 0.1},
        "photons": 200_000,
        "light_photons": 100_000,
    })
}

#[test]
fn a_layer_stops_photons_by_beer_and_lamberts_law() {
    // 0.1 mm of iodine (4.93 g/cm³) at 50 keV, 12.32 cm²/g: 1 - exp(-0.6074) = 0.4552.
    let report = run(
        json!({
            "solver": "xray_scintillator",
            "beam": {"spectrum": [[50.0, 1.0]], "air_kerma_mgy_per_s": 1.0},
            "array": {"crystal": {"atoms": {"I": 1.0}, "density_g_per_cm3": 4.93}, "thickness_mm": 0.1, "pitch_mm": [1.0, 1.0], "septum_mm": 0.0},
            "light": {"yield_per_kev": 10.0, "wavelength_nm": 500.0, "refractive_index": 1.8, "scattering_per_mm": 0.0, "absorption_per_mm": 0.0},
            "photons": 400_000, "light_photons": 1000,
        }),
        "beer",
    );
    let found = num(&report["xray"]["interacting_fraction"]);
    assert!((found - 0.4552).abs() < 0.012, "{found}");
}

#[test]
fn the_dose_in_air_gives_the_number_of_photons() {
    // At 60 keV air takes 0.03041 cm²/g: 1 mGy is 3.42e7 photons per mm².
    let mut case = gos(60.0);
    case["beam"]["air_kerma_mgy_per_s"] = json!(1.0);
    let report = run(case, "dose");
    let signal = &report["signal"];
    let fluence = num(&signal["photons_per_mm2_s_without_object"]);
    assert!((fluence / 3.42e7 - 1.0).abs() < 0.03, "{fluence}");
    let electrons = num(&signal["photons_per_pixel_s"]) * num(&report["detector"]["electrons_per_photon"]);
    assert!((num(&signal["electrons_per_pixel_s"]) / electrons - 1.0).abs() < 1e-9);
    assert!((num(&signal["current_na"]) / (electrons * 1.602176634e-10) - 1.0).abs() < 1e-9);
}

#[test]
fn fluorescence_reaches_the_neighbours_only_above_the_k_edge() {
    // Gadolinium's K edge is at 50.2 keV. Above it 43 keV photons leave the place of absorption.
    let (below, above) = (run(gos(48.0), "below"), run(gos(60.0), "above"));
    assert_eq!(num(&below["xray"]["fluorescence_to_other_pixels"]), 0.0);
    assert!(num(&above["xray"]["fluorescence_to_other_pixels"]) > 0.02, "{}", above["xray"]);
    let (b, a) = (num(&below["xray"]["crosstalk"]), num(&above["xray"]["crosstalk"]));
    assert!(a > 5.0 * b && a < 0.3, "{a} above and {b} below");
    // The map is even-handed: left and right, up and down alike, each to the noise.
    let map = &above["xray"]["energy_by_pixel"];
    let side = [&map[2][1], &map[2][3], &map[1][2], &map[3][2]].map(num);
    let mean = side.iter().sum::<f64>() / 4.0;
    assert!(side.iter().all(|s| (s / mean - 1.0).abs() < 0.1), "{side:?}");
    // Energy falls off with depth, and the detective quantum efficiency is below the part stopped.
    let depth = above["xray"]["energy_by_depth"].as_array().unwrap();
    assert!(num(&depth[0][1]) > 3.0 * num(&depth[19][1]), "{depth:?}");
    let dqe = num(&above["detector"]["detective_quantum_efficiency"]);
    assert!(dqe > 0.3 && dqe <= num(&above["xray"]["interacting_fraction"]), "{dqe}");
}

#[test]
fn a_pixel_collects_the_light_its_walls_leave_it() {
    let light = |more: Value| {
        let mut case = gos(60.0);
        case["photons"] = json!(20_000);
        case["light_photons"] = json!(400_000);
        case["light"] = more;
        case
    };
    // Nothing absorbs: every photon ends in a diode, a fifth of those meeting a septum through it.
    let lossless =
        run(light(json!({"absorption_per_mm": 0.0, "septum_reflectance": 0.8, "septum_transmittance": 0.2, "cover_reflectance": 1.0})), "lossless");
    for row in lossless["light"]["collected_by_depth"].as_array().unwrap() {
        assert!(num(&row[1]) > 0.97, "{row}");
    }
    assert!(num(&lossless["detector"]["crosstalk"]) > num(&lossless["xray"]["crosstalk"]) + 0.1);
    // A wide clear pixel under a black cover, glued with its own index: the half sent down.
    let mut clear = light(json!({"absorption_per_mm": 0.0, "scattering_per_mm": 0.0, "refractive_index": 1.8, "coupling_index": 1.8,
                                 "cover_reflectance": 0.0, "septum_reflectance": 0.0}));
    clear["array"]["pitch_mm"] = json!([100.0, 100.0]);
    clear["array"]["thickness_mm"] = json!(0.1);
    let clear = run(clear, "clear");
    let mean = num(&clear["light"]["collected_mean"]);
    assert!((mean - 0.5).abs() < 0.01, "{mean}");
    // All the electrons come from the light: yield × collection × the diode's efficiency.
    let per_kev = num(&clear["light"]["electrons_per_absorbed_kev"]);
    assert!((per_kev / (35.0 * 0.7 * mean) - 1.0).abs() < 0.02, "{per_kev}");
}

#[test]
fn the_tubes_beam_is_as_hard_as_measured_ones() {
    // Half-value layers measured with an ionisation chamber: Omoumi et al., J. Appl. Clin. Med.
    // Phys. 22(10), 320 (2021), table 1. The anode angle is not given there; at 45 degrees the
    // anode itself takes little, so this checks the bremsstrahlung, the K lines and the dose.
    for (kvp, filter, measured) in [(59.0, 1.3, 1.31), (89.0, 2.9, 2.99), (120.0, 4.0, 5.05)] {
        let mut case = gos(60.0);
        case["photons"] = json!(1000);
        case["light_photons"] = json!(1000);
        case["beam"] = json!({"tube_kvp": kvp, "anode_angle_deg": 45.0, "filters": [{"material": "aluminium", "thickness_mm": filter}]});
        let hvl = num(&run(case, "tube")["beam"]["half_value_layer_mm_al"]);
        assert!((hvl / measured - 1.0).abs() < 0.04, "{hvl} for {measured} mm Al at {kvp} kV");
    }
}

#[test]
fn a_ct_tube_behind_a_patient_gives_a_signal_to_put_stray_light_against() {
    let case = |lux: f64, water: f64| {
        json!({
            "solver": "xray_scintillator",
            "beam": {"tube_kvp": 120.0, "half_value_layer_mm_al": 5.0, "filters": [{"material": "aluminium", "thickness_mm": 3.0}],
                     "object": [{"material": "water", "thickness_mm": water}], "air_kerma_mgy_per_s": 50.0},
            "array": {"crystal": "gos", "thickness_mm": 1.4, "pitch_mm": [1.0, 1.0], "septum_mm": 0.1},
            "stray_light": {"illuminance_lux": lux, "luminous_efficacy_lm_per_w": 683.0, "wavelength_nm": 555.0},
            "photons": 100_000, "light_photons": 100_000,
        })
    };
    let open = run(case(1.0, 0.0), "open");
    let hvl = num(&open["beam"]["half_value_layer_mm_al"]);
    assert!((hvl - 5.0).abs() < 1e-3, "{hvl} mm Al");
    let mean = num(&open["beam"]["mean_kev_at_detector"]);
    assert!((50.0..65.0).contains(&mean), "{mean} keV");
    // 1 lux of 555 nm is 1 / 683 W/m², 4.09e9 photons per mm² and second.
    let photons = num(&open["stray_light"]["photons_per_mm2_s"]);
    assert!((photons / 4.09e9 - 1.0).abs() < 0.01, "{photons}");
    // Behind 300 mm of water the beam is harder and fainter and the same leak weighs more.
    let behind = run(case(1.0, 300.0), "behind");
    assert!(num(&behind["beam"]["mean_kev_at_detector"]) > mean + 5.0);
    let (a, b) = (num(&open["stray_light"]["over_xray_signal"]), num(&behind["stray_light"]["over_xray_signal"]));
    assert!(b > 50.0 * a, "{a} in the open beam, {b} behind the water");
    let brighter = run(case(10.0, 300.0), "brighter");
    assert!((num(&brighter["stray_light"]["over_xray_signal"]) / b - 10.0).abs() < 1e-6);
    let limit = num(&behind["stray_light"]["lux_for_a_thousandth_of_the_signal"]);
    assert!((limit * b / 1e-3 - 1.0).abs() < 1e-9, "{limit}");
}

#[test]
fn input_it_cannot_run_is_refused() {
    let with = |path: &str, value: Value| {
        let mut case = gos(60.0);
        let (parent, key) = path.rsplit_once('/').unwrap();
        if case.pointer(parent).is_none() {
            case[parent.trim_start_matches('/')] = json!({});
        }
        case.pointer_mut(parent).unwrap()[key] = value;
        case
    };
    for (case, says) in [
        (with("/beam/tube_kvp", json!(120.0)), "one of them"),
        (with("/beam/spectrum", json!([[5.0, 1.0]])), "spectrum energies"),
        (
            with("/beam", json!({"tube_kvp": 120.0, "half_value_layer_mm_al": 1.0, "filters": [{"material": "aluminium", "thickness_mm": 3.0}]})),
            "half-value layer is from",
        ),
        (with("/array/crystal", json!("diamond")), "no material"),
        (with("/array/crystal", json!({"atoms": {"U": 1.0}, "density_g_per_cm3": 19.0})), "covers these elements"),
        (with("/array/crystal", json!({"atoms": {"Gd": 1.0}, "density_g_per_cm3": 7.9})), "yield_per_kev"),
        (with("/array/septum_mm", json!(2.0)), "thinner than the pitch"),
        (with("/light/septum_transmittance", json!(0.5)), "more than all"),
        (with("/beam/filters", json!([{"material": "lead", "thickness_mm": 5000.0}])), "no photon"),
    ] {
        let error = refused(case);
        assert!(error.contains(says), "{error} should say {says}");
    }
}

#[test]
fn the_ct_example_gives_a_signal_and_weighs_the_stray_light() {
    let report = run(serde_json::from_str(include_str!("../examples/ct-scintillator.json")).unwrap(), "example");
    assert!(num(&report["signal"]["signal_to_noise"]) > 1.0, "{}", report["signal"]);
    assert!(num(&report["stray_light"]["over_xray_signal"]) > 0.0, "{}", report["stray_light"]);
}
