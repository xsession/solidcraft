//! Flow on a graphics card (`gpu_lattice_flow_v1`): a `collocated_flow3d` case with `gpu` runs on
//! a lattice on the card. These tests need a Vulkan card and pass without checking anything where
//! there is none.
#![cfg(feature = "gpu")]

use cfd_solvers::case::Case;
use serde_json::json;

struct Scratch(std::path::PathBuf);
impl Scratch {
    fn new(tag: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("gpu-lattice-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        Self(dir)
    }
}
impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// One test on the card at a time: a graphics driver need not take several devices being
/// opened and closed at once from one process.
static CARD: std::sync::Mutex<()> = std::sync::Mutex::new(());

/// The card's turn, or none where there is no Vulkan card.
fn card() -> Option<std::sync::MutexGuard<'static, ()>> {
    let turn = CARD.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
    if cfd_solvers::gpu::open(None).is_err() {
        eprintln!("no Vulkan card: the graphics-card flow test checks nothing here");
        return None;
    }
    Some(turn)
}

/// The numbers of the named cell array in a VTU file written as text.
fn array(vtu: &str, name: &str) -> Vec<f64> {
    let start = vtu.find(&format!("Name=\"{name}\"")).unwrap();
    let body = &vtu[start..];
    let body = &body[body.find('>').unwrap() + 1..];
    body[..body.find('<').unwrap()].split_whitespace().map(|v| v.parse().unwrap()).collect()
}

/// A channel 1.28 × 0.32 × 0.08 m between two walls (slip sides), 0.1 m/s in at the left and an
/// opening at the right.
fn channel() -> serde_json::Value {
    json!({
        "solver": "collocated_flow3d", "method": "piso",
        "mesh": {"dimensions": [64, 16, 4], "lengths": {"x": 1.28, "y": 0.32, "z": 0.08}, "open_sides": ["left", "right"]},
        "config": {"density": 1.2, "dt": 0.01, "kinematic_viscosity": 0.002},
        "initial_velocity": {"x": 0.1, "y": 0.0, "z": 0.0},
        "velocity_boundaries": [
            {"kind": "fixed_value", "patch": "left", "value": {"x": 0.1, "y": 0.0, "z": 0.0}},
            {"kind": "zero_gradient", "patch": "right"},
            {"kind": "fixed_value", "patch": "bottom"}, {"kind": "fixed_value", "patch": "top"},
            {"kind": "slip", "patch": "front"}, {"kind": "slip", "patch": "back"}
        ],
        "pressure_boundaries": [{"kind": "fixed_value", "patch": "right", "value": 0.0}],
        "output": {"steps": 2000, "output_interval": 2000},
        "gpu": {"refine": 1}
    })
}

/// Runs the channel and checks the developed flow against the parabola, 1.5 times the mean speed
/// in the middle, and the pressure that holds it, which falls 12 ν U / H² per metre. At Reynolds
/// number 16 the flow is developed well before three quarters of the way down the channel.
/// `layers` is how many cells the grid has across the channel's depth. Returns the lattice.
fn developed(tag: &str, case: serde_json::Value, layers: usize) -> Vec<u64> {
    let scratch = Scratch::new(tag);
    let case: Case = serde_json::from_value(case).unwrap();
    let manifest = case.run(&scratch.0).unwrap();
    assert!(manifest.execution_completed);
    let report: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(scratch.0.join("gpu_lattice.json")).unwrap()).unwrap();
    let steps = report["steps"].as_u64().unwrap();
    let vtu = std::fs::read_to_string(scratch.0.join(format!("flow_{steps:06}.vtu"))).unwrap();
    let velocity = array(&vtu, "velocity_m_per_s");
    let pressure = array(&vtu, "kinematic_pressure_m2_per_s2");
    assert_eq!(pressure.len(), 64 * 16 * layers);
    let at = |i: usize, j: usize| (64 * 16 + j * 64) + i;
    for j in 0..16 {
        let y = (j as f64 + 0.5) / 16.0;
        let exact = 0.1 * 6.0 * y * (1.0 - y);
        let u = velocity[3 * at(48, j)];
        assert!((u - exact).abs() < 0.03 * 0.15, "row {j}: {u} for {exact}");
        assert!(velocity[3 * at(48, j) + 1].abs() < 1e-3);
    }
    let fall = (pressure[at(56, 8)] - pressure[at(40, 8)]) / (16.0 * 0.02);
    let exact = -12.0 * 0.002 * 0.1 / (0.32 * 0.32);
    assert!((fall - exact).abs() < 0.06 * exact.abs(), "{fall} for {exact}");
    report["lattice"].as_array().unwrap().iter().map(|n| n.as_u64().unwrap()).collect()
}

#[test]
fn channel_flow_develops_the_parabola_and_its_pressure_fall() {
    let Some(_turn) = card() else { return };
    assert_eq!(developed("channel", channel(), 4), [64, 16, 4]);
}

/// The lattice is cubes laid over the domain by position: a grid whose cells are longer along
/// one axis (here 20 × 20 × 50 mm) gets cubes of its smallest side, and the same flow.
#[test]
fn a_grid_of_cells_that_are_not_cubes_gets_a_lattice_of_cubes() {
    let Some(_turn) = card() else { return };
    let mut case = channel();
    case["mesh"]["dimensions"] = json!([64, 16, 2]);
    case["mesh"]["lengths"]["z"] = json!(0.1);
    assert_eq!(developed("oblong", case, 2), [64, 16, 5]);
}

/// What the lattice does not do yet is refused by name, before anything runs.
#[test]
fn heat_on_the_graphics_card_is_refused_by_name() {
    let mut case = channel();
    case["thermal"] = json!({
        "fluid": {"specific_heat_j_per_kg_k": 1005.0, "conductivity_w_per_m_k": 0.026},
        "inflow_temperature_k": 300.0, "solids": []
    });
    let scratch = Scratch::new("refused");
    let case: Case = serde_json::from_value(case).unwrap();
    let why = case.run(&scratch.0).unwrap_err().to_string();
    assert!(why.contains("graphics-card flow solver does not do"), "{why}");
}
