//! Electromagnetic waves on a graphics card (`gpu_maxwell3d_v1`): a `maxwell3d` case with `gpu`
//! runs on the card in single precision. These tests need a Vulkan card and pass without
//! checking anything where there is none.
#![cfg(feature = "gpu")]

use cfd_solvers::case::Case;
use serde_json::json;

struct Scratch(std::path::PathBuf);
impl Scratch {
    fn new(tag: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("gpu-maxwell-{tag}-{}", std::process::id()));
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
        eprintln!("no Vulkan card: the graphics-card waves test checks nothing here");
        return None;
    }
    Some(turn)
}

/// The columns of a CSV file after its heading.
fn columns(path: &std::path::Path) -> Vec<Vec<f64>> {
    let text = std::fs::read_to_string(path).unwrap();
    let mut out: Vec<Vec<f64>> = Vec::new();
    for line in text.lines().skip(1) {
        for (i, v) in line.split(',').enumerate() {
            if out.len() <= i {
                out.push(Vec::new());
            }
            out[i].push(v.trim().parse().unwrap());
        }
    }
    out
}

/// The numbers of the named array in a VTU file written as text.
fn array(vtu: &str, name: &str) -> Vec<f64> {
    let start = vtu.find(&format!("Name=\"{name}\"")).unwrap();
    let body = &vtu[start..];
    let body = &body[body.find('>').unwrap() + 1..];
    body[..body.find('<').unwrap()].split_whitespace().map(|v| v.parse().unwrap()).collect()
}

/// Run `case` on the processor and on the card; the largest difference of each energy, probe
/// and field value, as a share of the largest value of its kind on the processor.
fn apart(tag: &str, case: serde_json::Value) -> [f64; 3] {
    let run = |tag: String, case: serde_json::Value| {
        let scratch = Scratch::new(&tag);
        let case: Case = serde_json::from_value(case).unwrap();
        let manifest = case.run(&scratch.0).unwrap();
        let energy = columns(&scratch.0.join("energy.csv"));
        let probes = columns(&scratch.0.join("probes.csv"));
        let vtu = std::fs::read_to_string(scratch.0.join("fields.vtu")).unwrap();
        (manifest, energy, probes, array(&vtu, "E_V_per_m"), array(&vtu, "H_A_per_m"))
    };
    let mut on_card = case.clone();
    on_card["gpu"] = json!({});
    let (_, energy, probes, electric, magnetic) = run(format!("{tag}-cpu"), case);
    let (manifest, card_energy, card_probes, card_electric, card_magnetic) = run(format!("{tag}-gpu"), on_card);
    assert_eq!(manifest.backend, "native_rust_wgpu_gpu");
    assert!(manifest.files.iter().any(|f| f == "gpu_maxwell.json"));
    let share = |a: &[f64], b: &[f64]| {
        assert_eq!(a.len(), b.len());
        let most = a.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        assert!(most > 0.0);
        a.iter().zip(b).fold(0.0f64, |m, (x, y)| m.max((x - y).abs())) / most
    };
    assert_eq!(energy[0], card_energy[0], "the same times");
    let probe = probes[1..].iter().zip(&card_probes[1..]).fold(0.0f64, |m, (a, b)| m.max(share(a, b)));
    [share(&energy[1], &card_energy[1]), probe, share(&electric, &card_electric).max(share(&magnetic, &card_magnetic))]
}

#[test]
fn a_pulse_between_electric_walls_runs_on_the_card_as_on_the_processor() {
    let Some(_turn) = card() else { return };
    // The pulse's wave reaches the walls and comes back within the run.
    let [energy, probe, field] = apart(
        "pulse",
        json!({
            "solver": "maxwell3d", "nx": 24, "ny": 20, "nz": 16, "dx": 1e-3, "dy": 1.2e-3, "dz": 0.9e-3,
            "excitation": {"type": "point_pulse", "cell": [9, 8, 7], "amplitude": 1.0, "delay_s": 3e-11, "width_s": 1e-11},
            "steps": 150, "probes": [[9, 8, 7], [15, 12, 5], [3, 3, 11]]
        }),
    );
    assert!(energy < 1e-4 && probe < 1e-4 && field < 1e-4, "energy {energy}, probes {probe}, fields {field}");
}

#[test]
fn a_starting_field_between_magnetic_walls_runs_on_the_card_as_on_the_processor() {
    let Some(_turn) = card() else { return };
    let [energy, probe, field] = apart(
        "blob",
        json!({
            "solver": "maxwell3d", "nx": 18, "ny": 22, "nz": 20, "dx": 1e-3, "dy": 1e-3, "dz": 1e-3, "epsilon_r": 2.5,
            "boundary": "pmc", "excitation": {"type": "gaussian_ez", "amplitude": 2.0, "width_fraction": 0.12},
            "steps": 120, "probes": [[9, 11, 10], [1, 20, 3]]
        }),
    );
    assert!(energy < 1e-4 && probe < 1e-4 && field < 1e-4, "energy {energy}, probes {probe}, fields {field}");
}

#[test]
fn a_large_grid_on_the_card_keeps_its_energy_without_writing_fields() {
    let Some(_turn) = card() else { return };
    let scratch = Scratch::new("large");
    let case: Case = serde_json::from_value(json!({
        "solver": "maxwell3d", "nx": 160, "ny": 160, "nz": 160, "dx": 1e-3, "dy": 1e-3, "dz": 1e-3,
        "excitation": {"type": "gaussian_ez", "amplitude": 1.0, "width_fraction": 0.12},
        "steps": 200, "gpu": {"fields": false}
    }))
    .unwrap();
    let manifest = case.run(&scratch.0).unwrap();
    assert!(!scratch.0.join("fields.vtu").exists());
    let energy = &columns(&scratch.0.join("energy.csv"))[1];
    assert_eq!(energy.len(), 201);
    // Between perfect walls the scheme keeps the energy near where it began, step after step.
    let (least, most) = energy.iter().fold((f64::MAX, 0.0f64), |(l, m), &e| (l.min(e), m.max(e)));
    assert!(least > 0.0 && (most - least) / most < 0.02, "energy between {least} and {most}");
    assert!(manifest.metrics["gpu_million_cell_steps_per_s"] > 0.0);
}
