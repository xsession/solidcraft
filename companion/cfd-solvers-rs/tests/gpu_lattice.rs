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

/// The channel on a grid refined towards its two walls: four cells 10 mm high at each, eight
/// 30 mm high between.
fn graded() -> serde_json::Value {
    let mut case = channel();
    let y: Vec<f64> = (0..=16).map(|j: i32| 0.01 * f64::from(j.min(4) + 3 * (j - 4).clamp(0, 8) + (j - 12).max(0))).collect();
    let even = |n: usize, h: f64| (0..=n).map(|i| h * i as f64).collect::<Vec<f64>>();
    case["mesh"]["coordinates"] = json!({"x": even(64, 0.02), "y": y, "z": even(4, 0.02)});
    case
}

/// A grid with node coordinates of its own gets one lattice as fine as its smallest cell: the
/// 30 mm cells in the middle of the channel hold three lattice cells across, the 10 mm cells
/// at the walls one, and the developed flow is the parabola at each cell's own height.
#[test]
fn a_locally_refined_grid_gets_a_lattice_as_fine_as_its_smallest_cell() {
    let Some(_turn) = card() else { return };
    let scratch = Scratch::new("graded");
    let spec = graded();
    let nodes: Vec<f64> = spec["mesh"]["coordinates"]["y"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
    let case: Case = serde_json::from_value(spec).unwrap();
    assert!(case.run(&scratch.0).unwrap().execution_completed);
    let report: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(scratch.0.join("gpu_lattice.json")).unwrap()).unwrap();
    assert_eq!(report["lattice"], json!([128, 32, 8]));
    let steps = report["steps"].as_u64().unwrap();
    let vtu = std::fs::read_to_string(scratch.0.join(format!("flow_{steps:06}.vtu"))).unwrap();
    let velocity = array(&vtu, "velocity_m_per_s");
    let pressure = array(&vtu, "kinematic_pressure_m2_per_s2");
    assert_eq!(pressure.len(), 64 * 16 * 4);
    let at = |i: usize, j: usize| (64 * 16 + j * 64) + i;
    for j in 0..16 {
        // The mean of the parabola over the cell's height, which is what the cell holds.
        let (a, b) = (nodes[j] / 0.32, nodes[j + 1] / 0.32);
        let exact = 0.1 * 6.0 * ((b * b - a * a) / 2.0 - (b * b * b - a * a * a) / 3.0) / (b - a);
        let u = velocity[3 * at(48, j)];
        assert!((u - exact).abs() < 0.03 * 0.15, "row {j}: {u} for {exact}");
    }
    let fall = (pressure[at(56, 8)] - pressure[at(40, 8)]) / (16.0 * 0.02);
    let exact = -12.0 * 0.002 * 0.1 / (0.32 * 0.32);
    assert!((fall - exact).abs() < 0.06 * exact.abs(), "{fall} for {exact}");
}

/// Heat on a locally refined grid: the processor's steady solve on the grid's uneven cells, fed
/// the lattice's flow through each of their faces, with a chip 80 mm long and 40 mm high in
/// the fine cells on the floor. All its heat leaves with the air, and it is as warm as in the
/// processor's run of the same case.
#[test]
fn heat_on_a_locally_refined_grid_on_the_card_matches_the_processors() {
    let Some(_turn) = card() else { return };
    let mut case = graded();
    let heat = heated();
    case["obstacles"] = heat["obstacles"].clone();
    case["thermal"] = heat["thermal"].clone();
    let card = heat_report("graded-heat-card", case.clone());
    case.as_object_mut().unwrap().remove("gpu");
    let processor = heat_report("graded-heat-processor", case);
    let rise = |r: &serde_json::Value| r["components"][0]["mean_temperature_k"].as_f64().unwrap() - 300.0;
    let (a, b) = (rise(&card), rise(&processor));
    eprintln!("graded chip rise: card {a} K, processor {b} K");
    assert!(a > 0.0 && (a - b).abs() < 0.03 * b, "card {a} K, processor {b} K");
    let out = card["advected_heat_out_w"].as_f64().unwrap();
    assert!((out - 2.0).abs() < 0.1, "{out} W");
}

/// The channel with a chip on its floor, 80 mm long and 80 mm high across the whole depth,
/// giving off 2 W, and the heat inputs of both solvers.
fn heated() -> serde_json::Value {
    let mut case = channel();
    case["obstacles"] = json!([{"name": "chip", "min": [28, 0, 0], "max": [32, 4, 4]}]);
    case["thermal"] = json!({
        "fluid": {"specific_heat_j_per_kg_k": 1005.0, "conductivity_w_per_m_k": 0.026},
        "inflow_temperature_k": 300.0,
        "solids": [{"obstacle": "chip", "conductivity_w_per_m_k": [150.0, 150.0, 150.0], "power_w": 2.0}]
    });
    case
}

/// The heat report of a run of `case`.
fn heat_report(tag: &str, case: serde_json::Value) -> serde_json::Value {
    let scratch = Scratch::new(tag);
    let case: Case = serde_json::from_value(case).unwrap();
    assert!(case.run(&scratch.0).unwrap().execution_completed);
    let mut report: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(scratch.0.join("thermal_report.json")).unwrap()).unwrap();
    // The goals' report with it, where the case has goals.
    if let Ok(goals) = std::fs::read_to_string(scratch.0.join("goals.json")) {
        report["goals_report"] = serde_json::from_str(&goals).unwrap();
    }
    report
}

/// A goal's last value in a run's report.
fn goal(report: &serde_json::Value, name: &str) -> f64 {
    let goals = report["goals_report"]["goals"].as_array().unwrap();
    goals.iter().find(|g| g["name"] == name).unwrap()["final_value"].as_f64().unwrap()
}

/// Heat after a flow on the card is the processor's own steady solve, fed the lattice's flow:
/// the chip's heat leaves with the air, and the chip is as warm as in the processor's run of
/// the same case, whose flow is the same flow.
#[test]
fn heat_after_a_flow_on_the_card_matches_the_processors() {
    let Some(_turn) = card() else { return };
    let card = heat_report("heat-card", heated());
    let mut on_processor = heated();
    on_processor.as_object_mut().unwrap().remove("gpu");
    let processor = heat_report("heat-processor", on_processor);
    let rise = |r: &serde_json::Value| r["components"][0]["mean_temperature_k"].as_f64().unwrap() - 300.0;
    let (a, b) = (rise(&card), rise(&processor));
    eprintln!("chip rise: card {a} K, processor {b} K; card report {}", serde_json::json!({
        "out": card["advected_heat_out_w"], "imbalance": card["relative_energy_imbalance"], "bulk": card["bulk_outflow_rise_k"],
        "p_out": processor["advected_heat_out_w"], "p_bulk": processor["bulk_outflow_rise_k"]}));
    assert!(a > 0.0 && (a - b).abs() < 0.05 * b, "card {a} K, processor {b} K");
    // All of the chip's 2 W leaves with the air.
    let out = card["advected_heat_out_w"].as_f64().unwrap();
    assert!((out - 2.0).abs() < 0.1, "{out} W");
}

/// Goals on the card are the processor's goals, read from the lattice's flow on the case's
/// grid: what leaves the channel is what the inlet sends in, and the chip's temperature, the
/// air's speed and the pressure that drives it agree with the processor's run.
#[test]
fn goals_on_the_card_follow_the_flow_and_the_heat_as_the_processors_do() {
    let Some(_turn) = card() else { return };
    let mut case = heated();
    case["goals"] = json!([
        {"name": "out", "kind": "patch_volume_flow", "target": "right"},
        {"name": "inlet_pressure", "kind": "patch_mean_pressure", "target": "left"},
        {"name": "mean_speed", "kind": "global_mean_speed"},
        {"name": "chip", "kind": "solid_max_temperature", "target": "chip"},
        {"name": "rise", "kind": "equation", "expression": "chip - 300"}]);
    case["goal_control"] = json!({"window_steps": 100, "relative_tolerance": 0.01});
    let card = heat_report("goals-card", case.clone());
    case.as_object_mut().unwrap().remove("gpu");
    let processor = heat_report("goals-processor", case);
    for name in ["out", "inlet_pressure", "mean_speed", "chip", "rise"] {
        let change = |r: &serde_json::Value| r["goals_report"]["goals"].as_array().unwrap().iter().find(|g| g["name"] == name).unwrap()["last_relative_change"].clone();
        eprintln!("goal {name}: card {} (change {}), processor {} (change {})", goal(&card, name), change(&card), goal(&processor, name), change(&processor));
    }
    // 0.1 m/s through 0.32 m × 0.08 m.
    assert!((goal(&card, "out") - 0.1 * 0.32 * 0.08).abs() < 0.02 * 0.1 * 0.32 * 0.08);
    for (name, within) in [("inlet_pressure", 0.1), ("mean_speed", 0.03), ("rise", 0.05)] {
        let (a, b) = (goal(&card, name), goal(&processor, name));
        assert!((a - b).abs() < within * b.abs(), "{name}: card {a}, processor {b}");
    }
    assert!((goal(&card, "rise") - (goal(&card, "chip") - 300.0)).abs() < 1e-9);
    // The flow and the chip have settled within the 1% asked for. The pressure has not yet: the
    // lattice's air is slightly compressible, and its sound waves die out slowly in a channel.
    for g in card["goals_report"]["goals"].as_array().unwrap() {
        let settled = g["converged"] == true;
        assert_eq!(settled, g["name"] != "inlet_pressure", "{g}");
    }
    assert_eq!(card["goals_report"]["goals"].as_array().unwrap().len(), 5);
}

/// Heat that drives the flow: de Vahl Davis's square cavity (1983), a warm wall facing a cool
/// one at Rayleigh number 1000 and Prandtl number 0.71, whose warm wall gives off 1.118 times
/// what still air would conduct. The lattice carries the flow, the grid the heat, each lifting
/// or carrying the other every few steps.
#[test]
fn heat_that_drives_the_flow_on_the_card_turns_the_cavity_over() {
    let Some(_turn) = card() else { return };
    let nusselt = cavity("cavity", None);
    assert!((nusselt - 1.118).abs() < 0.05 * 1.118, "Nusselt number {nusselt}");
}

/// The same cavity on a grid refined towards its warm and cool walls (four cells 40 mm wide at
/// each, eight 85 mm wide between): each lattice cell is lifted by the temperature of the grid
/// cell it lies in, which the card looks up, and the warm wall gives off the same heat.
#[test]
fn heat_that_drives_the_flow_on_a_locally_refined_grid_turns_the_cavity_over() {
    let Some(_turn) = card() else { return };
    let x: Vec<f64> = (0..=16).map(|i: i32| 0.04 * f64::from(i.min(4) + (i - 12).max(0)) + 0.085 * f64::from((i - 4).clamp(0, 8))).collect();
    let even = |n: usize, h: f64| (0..=n).map(|i| h * i as f64).collect::<Vec<f64>>();
    let nusselt = cavity("graded-cavity", Some(json!({"x": x, "y": even(16, 0.0625), "z": [0.0, 0.0625]})));
    assert!((nusselt - 1.118).abs() < 0.05 * 1.118, "Nusselt number {nusselt}");
}

/// The cavity's Nusselt number at its warm wall, on an even grid or one with `coordinates`.
fn cavity(tag: &str, coordinates: Option<serde_json::Value>) -> f64 {
    let (alpha, nu) = (0.01, 0.0071);
    let mut case = json!({
        "solver": "collocated_flow3d", "method": "piso",
        "mesh": {"dimensions": [16, 16, 1], "lengths": {"x": 1.0, "y": 1.0, "z": 0.0625}},
        "config": {"dt": 0.04, "density": 1.0, "kinematic_viscosity": nu},
        "output": {"steps": 2000, "output_interval": 2000},
        "velocity_boundaries": [
            {"patch": "left", "kind": "fixed_value"}, {"patch": "right", "kind": "fixed_value"},
            {"patch": "bottom", "kind": "fixed_value"}, {"patch": "top", "kind": "fixed_value"},
            {"patch": "front", "kind": "slip"}, {"patch": "back", "kind": "slip"}],
        "thermal": {"fluid": {"specific_heat_j_per_kg_k": 1.0, "conductivity_w_per_m_k": alpha}, "inflow_temperature_k": 300.0, "solids": [],
            "boundaries": [
                {"patch": "left", "condition": {"kind": "temperature", "temperature_k": 300.5}},
                {"patch": "right", "condition": {"kind": "temperature", "temperature_k": 299.5}}],
            "buoyancy": {"gravity_m_per_s2": [0.0, -1.0, 0.0], "expansion_per_k": 1.0e3 * nu * alpha, "reference_temperature_k": 300.0}},
        "gpu": {"refine": 2, "reference_speed_m_per_s": 0.3}
    });
    if let Some(coordinates) = coordinates {
        case["mesh"]["coordinates"] = coordinates;
    }
    let report = heat_report(tag, case);
    let hot = report["conducted_heat_out_w"].as_array().unwrap().iter().find(|p| p["patch"] == "left").unwrap();
    let nusselt = -hot["w"].as_f64().unwrap() / (alpha * 1.0 * 0.0625);
    eprintln!("{tag}: Nusselt {nusselt}, storage {} W, model {}", report["storage_rate_w"], report["model"]);
    nusselt
}

/// Dust after a flow on the card is the processor's own tracking, through the lattice's mean
/// flow on the case's grid: in a settling chamber with plug flow (Hinds, Aerosol Technology,
/// §3.7), particles entering evenly over the inlet land on the floor in the share
/// v_s·L/(U·H), and what enters is the concentration times the inflow.
#[test]
fn dust_after_a_flow_on_the_card_settles_as_the_plug_flow_formula_says() {
    let Some(_turn) = card() else { return };
    let (length, height, speed, d) = (0.2, 0.02, 0.1, 8e-6f64);
    let case = json!({
        "solver": "collocated_flow3d", "method": "piso",
        "mesh": {"dimensions": [20, 8, 2], "lengths": {"x": length, "y": height, "z": 0.02}},
        "config": {"dt": 0.01, "density": 1.2, "kinematic_viscosity": 1.5e-5},
        "initial_velocity": {"x": speed, "y": 0.0, "z": 0.0},
        "output": {"steps": 400, "output_interval": 400},
        "velocity_boundaries": [
            {"patch": "left", "kind": "fixed_value", "value": {"x": speed, "y": 0.0, "z": 0.0}},
            {"patch": "right", "kind": "zero_gradient"},
            {"patch": "bottom", "kind": "slip"}, {"patch": "top", "kind": "slip"},
            {"patch": "front", "kind": "slip"}, {"patch": "back", "kind": "slip"}],
        "pressure_boundaries": [{"patch": "right", "kind": "fixed_value", "value": 0.0}],
        "dust": {"classes": [{"diameter_m": d, "concentration_kg_per_m3": 1e-7}],
            "gravity_m_per_s2": [0.0, -9.81, 0.0], "brownian": false, "particles_per_class": 4000},
        "gpu": {"refine": 2}
    });
    let scratch = Scratch::new("dust");
    let case: Case = serde_json::from_value(case).unwrap();
    assert!(case.run(&scratch.0).unwrap().execution_completed);
    let report: serde_json::Value = serde_json::from_slice(&std::fs::read(scratch.0.join("dust_deposition.json")).unwrap()).unwrap();
    let class = &report["classes"][0];
    // Stokes's settling speed with Cunningham's correction.
    let kn = 2.0 * 6.8e-8 / d;
    let slip = 1.0 + kn * (1.257 + 0.4 * (-1.1 / kn).exp());
    let settling = 2650.0 * d * d * slip / (18.0 * 1.2 * 1.5e-5) * 9.81 * (1.0 - 1.2 / 2650.0);
    let expected = settling * length / (speed * height);
    let landed = class["targets"]["bottom"]["count"].as_f64().unwrap() / 4000.0;
    let entering = report["entering"].as_f64().unwrap();
    eprintln!("dust: {landed} landed, {expected} expected; entering {entering}");
    assert!((landed - expected).abs() < 0.03, "{landed} landed, {expected} expected");
    assert_eq!(class["deposited"].as_u64().unwrap() + class["escaped"].as_u64().unwrap(), 4000);
    assert!((entering / (1e-7 * speed * height * 0.02) - 1.0).abs() < 0.02, "{entering}");
}

/// The channel with a plate lying on its floor from end to end, 26 mm thick: 1.3 lattice cells,
/// so the staircase puts the plate's top a third of a cell too low. Returns how far the
/// pressure's fall along the channel is from the 12 ν Q / H³ the true height asks for the flow
/// that passes, as a share of it.
fn plate_error(tag: &str, cut: bool) -> f64 {
    let (top, long, deep) = (0.026, 1.28, 0.08);
    let corner = |i: usize| [if i & 1 == 0 { 0.0 } else { long }, if i & 2 == 0 { 0.0 } else { top }, if i & 4 == 0 { 0.0 } else { deep }];
    let mut case = channel();
    case["bodies"] = json!([{"name": "plate", "vertices": (0..8).map(corner).collect::<Vec<_>>(), "triangles": [
        [0, 2, 1], [1, 2, 3], [4, 5, 6], [5, 7, 6], [0, 1, 4], [1, 5, 4],
        [2, 6, 3], [3, 6, 7], [0, 4, 2], [2, 4, 6], [1, 3, 5], [3, 7, 5]]}]);
    case["cut_cells"] = json!(cut);
    let scratch = Scratch::new(tag);
    let case: Case = serde_json::from_value(case).unwrap();
    assert!(case.run(&scratch.0).unwrap().execution_completed);
    let report: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(scratch.0.join("gpu_lattice.json")).unwrap()).unwrap();
    let vtu = std::fs::read_to_string(scratch.0.join(format!("flow_{:06}.vtu", report["steps"].as_u64().unwrap()))).unwrap();
    let (velocity, pressure) = (array(&vtu, "velocity_m_per_s"), array(&vtu, "kinematic_pressure_m2_per_s2"));
    // The cells written are the fluid ones, row by row: every row of this channel loses the
    // same cells to the plate.
    let rows = pressure.len() / (64 * 4);
    let at = |i: usize, j: usize| (64 * rows + j * 64) + i;
    let flow: f64 = (0..rows).map(|j| velocity[3 * at(48, j)] * 0.02).sum();
    let fall = (pressure[at(56, rows / 2)] - pressure[at(40, rows / 2)]) / (16.0 * 0.02);
    let height = 0.32 - top;
    let exact = -12.0 * 0.002 * flow / (height * height * height);
    eprintln!("plate ({}): {rows} rows, flow {flow}, fall {fall} for {exact}", if cut { "cut cells" } else { "staircase" });
    fall / exact - 1.0
}

/// Cut cells on the card put a wall where the body's surface is, not on the nearest edge of a
/// lattice cell: the pressure that drives the flow over a plate whose top lies inside a cell is
/// the one its true height asks for, which the staircase misses.
#[test]
fn cut_cells_on_the_card_put_the_wall_where_the_surface_is() {
    let Some(_turn) = card() else { return };
    let (cut, staircase) = (plate_error("plate-cut", true), plate_error("plate-staircase", false));
    assert!(cut.abs() < 0.03, "cut cells are {cut} off");
    assert!(cut.abs() < 0.5 * staircase.abs(), "cut cells {cut}, staircase {staircase}");
}

/// A block turning about the middle of a closed box, a quarter turn in the run: it is where the
/// turn takes it, moving as a rigid body does, the air where it started is free again, and the
/// frames for playback are kept with the turn made.
#[test]
fn a_part_turning_on_the_card_is_where_the_turn_takes_it() {
    let Some(_turn) = card() else { return };
    let corner = |i: usize| [if i & 1 == 0 { 0.22 } else { 0.28 }, if i & 2 == 0 { 0.13 } else { 0.19 }, if i & 4 == 0 { 0.0 } else { 0.04 }];
    let case = json!({
        "solver": "collocated_flow3d", "method": "piso",
        "mesh": {"dimensions": [32, 32, 4], "lengths": {"x": 0.32, "y": 0.32, "z": 0.04}},
        "config": {"density": 1.2, "dt": 0.005, "kinematic_viscosity": 0.001},
        "velocity_boundaries": [
            {"kind": "fixed_value", "patch": "left"}, {"kind": "fixed_value", "patch": "right"},
            {"kind": "fixed_value", "patch": "bottom"}, {"kind": "fixed_value", "patch": "top"},
            {"kind": "slip", "patch": "front"}, {"kind": "slip", "patch": "back"}
        ],
        "bodies": [{"name": "paddle", "vertices": (0..8).map(corner).collect::<Vec<_>>(), "triangles": [
            [0, 2, 1], [1, 2, 3], [4, 5, 6], [5, 7, 6], [0, 1, 4], [1, 5, 4],
            [2, 6, 3], [3, 6, 7], [0, 4, 2], [2, 4, 6], [1, 3, 5], [3, 7, 5]]}],
        "rotating_regions": [{"name": "rotor", "min": [2, 2, 0], "max": [30, 30, 4],
            "axis_point": {"x": 0.16, "y": 0.16, "z": 0.0}, "axis": {"x": 0.0, "y": 0.0, "z": 1.0}, "rpm": 60.0,
            "motion": "turning", "parts": ["paddle"]}],
        "motion_frames": {"from_step": 10, "every_steps": 20},
        "output": {"steps": 50, "output_interval": 50},
        "gpu": {"refine": 2}
    });
    let scratch = Scratch::new("turning");
    let case: Case = serde_json::from_value(case).unwrap();
    assert!(case.run(&scratch.0).unwrap().execution_completed);
    let report: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(scratch.0.join("gpu_lattice.json")).unwrap()).unwrap();
    let vtu = std::fs::read_to_string(scratch.0.join(format!("flow_{:06}.vtu", report["steps"].as_u64().unwrap()))).unwrap();
    let velocity = array(&vtu, "velocity_m_per_s");
    // The turning part is no solid of the grid: every cell is written.
    assert_eq!(velocity.len(), 3 * 32 * 32 * 4);
    let at = |i: usize, j: usize| {
        let c = (32 * 32 + j * 32) + i;
        [velocity[3 * c], velocity[3 * c + 1]]
    };
    let omega = std::f64::consts::TAU;
    // Inside the block now, a quarter turn on: Ω × r.
    for (i, j) in [(15, 24), (16, 25), (14, 26)] {
        let (x, y) = ((i as f64 + 0.5) * 0.01 - 0.16, (j as f64 + 0.5) * 0.01 - 0.16);
        let (rigid, v) = ([-omega * y, omega * x], at(i, j));
        let off = ((v[0] - rigid[0]).powi(2) + (v[1] - rigid[1]).powi(2)).sqrt();
        eprintln!("turning: cell ({i}, {j}) moves at {v:?}, the block at {rigid:?}");
        assert!(off < 0.1 * omega * 0.09, "cell ({i}, {j}): {v:?} for {rigid:?}");
    }
    // Where it started, the air is no rigid body's: it would move up at 0.57 m/s there.
    let left = at(25, 16);
    eprintln!("turning: where the block started the air moves at {left:?}");
    assert!((left[1] - omega * 0.095).abs() > 0.2 * omega * 0.095, "{left:?}");
    let motion: serde_json::Value = serde_json::from_slice(&std::fs::read(scratch.0.join("flow_motion.json")).unwrap()).unwrap();
    assert_eq!(motion["frames"].as_array().unwrap().len(), 3);
    assert_eq!(motion["cells"].as_u64(), Some(32 * 32 * 4));
    let row = &motion["turning"][0];
    assert_eq!(row["name"].as_str(), Some("rotor"));
    assert!((row["turns"].as_f64().unwrap() - 0.25).abs() < 0.01, "{row}");
}

/// An inlet on a body's face: a block on the floor of a channel closed at the left blows 0.1 m/s
/// up out of its top (0.16 m × 0.08 m). All of it leaves through the opening at the right, and
/// the goals on the face and on the opening read that flow.
#[test]
fn an_inlet_on_a_bodys_face_on_the_card_feeds_the_flow() {
    let Some(_turn) = card() else { return };
    let corner = |i: usize| [if i & 1 == 0 { 0.32 } else { 0.48 }, if i & 2 == 0 { 0.0 } else { 0.08 }, if i & 4 == 0 { 0.0 } else { 0.08 }];
    let mut case = channel();
    case["mesh"]["open_sides"] = json!(["right"]);
    case["initial_velocity"] = json!({"x": 0.0, "y": 0.0, "z": 0.0});
    case["velocity_boundaries"][0] = json!({"kind": "fixed_value", "patch": "left"});
    case["velocity_boundaries"].as_array_mut().unwrap().push(json!({"kind": "fixed_value", "patch": "vent", "value": {"x": 0.0, "y": 0.1, "z": 0.0}}));
    case["bodies"] = json!([{"name": "block", "vertices": (0..8).map(corner).collect::<Vec<_>>(), "triangles": [
        [0, 2, 1], [1, 2, 3], [4, 5, 6], [5, 7, 6], [0, 1, 4], [1, 5, 4],
        [2, 6, 3], [3, 6, 7], [0, 4, 2], [2, 4, 6], [1, 3, 5], [3, 7, 5]]}]);
    case["face_conditions"] = json!([{"name": "vent", "body": "block", "triangles": [6, 7]}]);
    case["goals"] = json!([
        {"name": "in", "kind": "patch_volume_flow", "target": "vent"},
        {"name": "out", "kind": "patch_volume_flow", "target": "right"}]);
    case["goal_control"] = json!({"window_steps": 100, "relative_tolerance": 1e-9});
    let scratch = Scratch::new("face");
    let case: Case = serde_json::from_value(case).unwrap();
    assert!(case.run(&scratch.0).unwrap().execution_completed);
    let goals: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(scratch.0.join("goals.json")).unwrap()).unwrap();
    let report = json!({"goals_report": goals});
    let exact = 0.1 * 0.16 * 0.08;
    let (inflow, outflow) = (goal(&report, "in"), goal(&report, "out"));
    eprintln!("face inlet: in {inflow}, out {outflow}, for {exact}");
    // The face is eight lattice cells wide: at each end a quarter of a cell's flow is lost to
    // the walls beside it.
    assert!((outflow.abs() - exact).abs() < 0.05 * exact, "out {outflow} for {exact}");
    assert!((inflow + outflow).abs() < 0.01 * exact, "in {inflow}, out {outflow}");
}

/// What the lattice does not do yet is refused by name, before anything runs.
#[test]
fn sheared_grids_on_the_graphics_card_are_refused_by_name() {
    let mut case = channel();
    case["mesh"]["xy_shear"] = json!(0.1);
    let scratch = Scratch::new("refused");
    let case: Case = serde_json::from_value(case).unwrap();
    let why = case.run(&scratch.0).unwrap_err().to_string();
    assert!(why.contains("graphics-card flow solver does not do"), "{why}");
}

/// The channel with a block in it, shared between slabs of the same card, writes the very fields
/// and forces of the whole one; a card is named by its number.
#[test]
fn a_run_shared_between_cards_gives_the_same_flow() {
    let Some(_turn) = card() else { return };
    if std::env::var("CFD_SOLVE_GPU").is_ok() {
        return;
    }
    let run = |tag: &str, devices: serde_json::Value| {
        let scratch = Scratch::new(tag);
        let mut case = channel();
        case["obstacles"] = json!([{"name": "block", "min": [20, 4, 1], "max": [24, 8, 3]}]);
        case["output"] = json!({"steps": 100, "output_interval": 100});
        case["gpu"] = json!({"refine": 2, "devices": devices});
        let case: Case = serde_json::from_value(case).unwrap();
        case.run(&scratch.0).unwrap();
        let report: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(scratch.0.join("gpu_lattice.json")).unwrap()).unwrap();
        let steps = report["steps"].as_u64().unwrap();
        (std::fs::read(scratch.0.join(format!("flow_{steps:06}.vtu"))).unwrap(), report)
    };
    let (whole, report) = run("whole", json!(["#0"]));
    assert_eq!(report["devices"].as_array().unwrap().len(), 1);
    let (shared, report) = run("shared", json!(["#0", "#0"]));
    let shares = report["devices"].as_array().unwrap();
    assert_eq!(shares.len(), 2);
    assert_eq!(shares.iter().map(|s| s["layers"].as_u64().unwrap()).sum::<u64>(), 8);
    assert!(whole == shared, "the shared run wrote other fields");
}
