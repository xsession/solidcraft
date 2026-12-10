//! Sound on a graphics card (`gpu_acoustic_kspace2d_v1`): an `acoustic_kspace2d` case with
//! `gpu` runs on the card in single precision. These tests need a Vulkan card and pass without
//! checking anything where there is none.
#![cfg(feature = "gpu")]

use cfd_solvers::case::Case;
use serde_json::json;

struct Scratch(std::path::PathBuf);
impl Scratch {
    fn new(tag: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("gpu-acoustic-{tag}-{}", std::process::id()));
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

fn card() -> Option<std::sync::MutexGuard<'static, ()>> {
    let turn = CARD.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
    if cfd_solvers::gpu::open(None).is_err() {
        eprintln!("no Vulkan card: the graphics-card sound test checks nothing here");
        return None;
    }
    Some(turn)
}

/// The second column of a CSV file after its heading.
fn column(path: &std::path::Path) -> Vec<f64> {
    let text = std::fs::read_to_string(path).unwrap();
    text.lines().skip(1).map(|line| line.split(',').nth(1).unwrap().trim().parse().unwrap()).collect()
}

/// The numbers of the named array in a VTU file written as text.
fn array(vtu: &str, name: &str) -> Vec<f64> {
    let start = vtu.find(&format!("Name=\"{name}\"")).unwrap();
    let body = &vtu[start..];
    let body = &body[body.find('>').unwrap() + 1..];
    body[..body.find('<').unwrap()].split_whitespace().map(|v| v.parse().unwrap()).collect()
}

/// The largest difference of two series, as a share of the first's largest value.
fn share(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    let most = a.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    assert!(most > 0.0);
    a.iter().zip(b).fold(0.0f64, |m, (x, y)| m.max((x - y).abs())) / most
}

/// Run `case` on the processor and on the card: how far the pressure, the velocity, the sensors
/// and the energy are apart, each as a share of the processor's largest.
fn apart(tag: &str, case: serde_json::Value, sensors: usize) -> [f64; 4] {
    let run = |tag: String, case: serde_json::Value| {
        let scratch = Scratch::new(&tag);
        let case: Case = serde_json::from_value(case).unwrap();
        let manifest = case.run(&scratch.0).unwrap();
        let vtu = std::fs::read_to_string(scratch.0.join("acoustic.vtu")).unwrap();
        let traces: Vec<Vec<f64>> = (0..sensors).map(|i| column(&scratch.0.join(format!("sensor_{i:03}.csv")))).collect();
        (manifest, array(&vtu, "pressure_Pa"), array(&vtu, "velocity_m_per_s"), traces)
    };
    let mut on_card = case.clone();
    on_card["gpu"] = json!({});
    let (manifest, pressure, velocity, traces) = run(format!("{tag}-cpu"), case);
    let (card_manifest, card_pressure, card_velocity, card_traces) = run(format!("{tag}-gpu"), on_card);
    assert_eq!(card_manifest.backend, "native_rust_wgpu_gpu");
    assert!(card_manifest.files.iter().any(|f| f == "gpu_acoustic.json"));
    // Against the loudest of the sensors: one in the absorbing layer hears next to nothing.
    let trace = share(&traces.concat(), &card_traces.concat());
    let energy = (manifest.metrics["energy_per_depth"] - card_manifest.metrics["energy_per_depth"]).abs() / manifest.metrics["energy_per_depth"];
    [share(&pressure, &card_pressure), share(&velocity, &card_velocity), trace, energy]
}

#[test]
fn a_pulse_of_sound_runs_on_the_card_as_on_the_processor() {
    let Some(_turn) = card() else { return };
    // Long enough for the pulse to reach the absorbing layer on the near sides.
    let [pressure, velocity, sensors, energy] = apart(
        "pulse",
        json!({
            "solver": "acoustic_kspace2d",
            "config": {"nx": 64, "ny": 128, "dx": 1e-4, "dy": 1.5e-4, "pml_cells": 10},
            "steps": 300, "center_x_fraction": 0.4, "center_y_fraction": 0.55, "sigma": 4e-4, "amplitude": 2.0,
            "sensor_cells": [2080, 4130, 700]
        }),
        3,
    );
    assert!(pressure < 1e-3 && velocity < 1e-3 && sensors < 1e-3 && energy < 1e-3, "pressure {pressure}, velocity {velocity}, sensors {sensors}, energy {energy}");
}

#[test]
fn sound_without_an_absorbing_layer_keeps_its_energy_on_the_card() {
    let Some(_turn) = card() else { return };
    let scratch = Scratch::new("kept");
    let case: Case = serde_json::from_value(json!({
        "solver": "acoustic_kspace2d",
        "config": {"nx": 512, "ny": 256, "dx": 1e-4, "dy": 1e-4, "pml_cells": 0},
        "steps": 400, "sigma": 5e-4, "gpu": {}
    }))
    .unwrap();
    let manifest = case.run(&scratch.0).unwrap();
    let (start, end) = (manifest.metrics["initial_energy_per_depth"], manifest.metrics["energy_per_depth"]);
    assert!(((end - start) / start).abs() < 5e-3, "energy from {start} to {end}");
}
