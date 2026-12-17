//! Ionic wind (`ionic_wind_v1`) against closed-form results.
//!
//! A wire along z in the middle of a grounded square pipe is the coaxial corona of the
//! textbooks: a square of side s has the capacitance of a round pipe of radius 1.0787 s/2
//! (checked by Fourier series), so the onset voltage is `E0 a ln(R/a)` and, above it, the current
//! per length follows from `E(r)^2 = (a E0/r)^2 + I'/(2 pi eps0 mu) (1 - a^2/r^2)` and
//! `V = integral of E from a to R`.
//!
//! A wire above a grounded plate: every ion that lands on the plate has dropped by the wire's
//! height d, so the force on the air along the plate's normal is exactly `I d / mu`.

use cfd_solvers::case::ion_wind::{onset_field, Collector, Emitter, IonWind, EPSILON_0};
use cfd_solvers::case::*;
use cfd_solvers::core::Vec3;

fn cuboid(name: &str, lo: [f64; 3], hi: [f64; 3], lumped: bool) -> SurfaceBody {
    let v = |i: usize| [if i & 1 == 0 { lo[0] } else { hi[0] }, if i & 2 == 0 { lo[1] } else { hi[1] }, if i & 4 == 0 { lo[2] } else { hi[2] }];
    let quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
    SurfaceBody {
        name: name.into(),
        vertices: (0..8).map(v).collect(),
        triangles: quads.iter().flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]).collect(),
        lumped,
    }
}

const MM: f64 = 1e-3;
const A: f64 = 5e-5;
const MU: f64 = 2e-4;

fn grid(dimensions: [usize; 3], lengths: [f64; 3]) -> CollocatedFlowCase {
    CollocatedFlowCase {
        mesh: PolyMeshSpec {
            dimensions,
            lengths: Vec3::new(lengths[0], lengths[1], lengths[2]),
            xy_shear: 0.0,
            coordinates: None,
            open_sides: Vec::new(),
        },
        ..Default::default()
    }
}

/// A 0.1 mm wire along z in the middle of a square pipe of inner side 39 mm, 1 mm cells.
fn pipe(volts: f64) -> CollocatedFlowCase {
    let mut case = grid([41, 41, 2], [41.0 * MM, 41.0 * MM, 2.0 * MM]);
    case.bodies = vec![
        cuboid("wire", [20.3 * MM, 20.3 * MM, 0.0], [20.7 * MM, 20.7 * MM, 2.0 * MM], true),
        cuboid("west", [0.0, 0.0, 0.0], [1.0 * MM, 41.0 * MM, 2.0 * MM], false),
        cuboid("east", [40.0 * MM, 0.0, 0.0], [41.0 * MM, 41.0 * MM, 2.0 * MM], false),
        cuboid("south", [1.0 * MM, 0.0, 0.0], [40.0 * MM, 1.0 * MM, 2.0 * MM], false),
        cuboid("north", [1.0 * MM, 40.0 * MM, 0.0], [40.0 * MM, 41.0 * MM, 2.0 * MM], false),
    ];
    case.ion_wind = Some(IonWind {
        emitters: vec![Emitter { body: "wire".into(), voltage_v: volts, wire_diameter_m: 2.0 * A }],
        collectors: ["west", "east", "south", "north"].iter().map(|b| Collector { body: (*b).into(), voltage_v: 0.0 }).collect(),
        mobility_m2_per_vs: MU,
        ..Default::default()
    });
    case
}

fn equivalent_radius() -> f64 {
    1.0787 * 0.5 * 39.0 * MM
}

/// The coaxial corona's current per length at voltage `v` (bisection on I').
fn coaxial_current(v: f64, r: f64) -> f64 {
    let e0 = onset_field(A, 1.0, 1.0);
    let volts = |current: f64| {
        let k = current / (2.0 * std::f64::consts::PI * EPSILON_0 * MU);
        let n = 20_000;
        let (lo, hi) = (A.ln(), r.ln());
        let du = (hi - lo) / n as f64;
        (0..n)
            .map(|i| {
                let rr = (lo + (i as f64 + 0.5) * du).exp();
                ((A * e0).powi(2) + k * (rr * rr - A * A)).sqrt() * du
            })
            .sum::<f64>()
    };
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if volts(mid) < v {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

fn report(case: &CollocatedFlowCase) -> serde_json::Value {
    case.ion_wind.as_ref().unwrap().solve(case).unwrap().report
}

#[test]
fn a_wire_in_a_pipe_starts_its_corona_at_peeks_onset_voltage() {
    let onset = onset_field(A, 1.0, 1.0) * A * (equivalent_radius() / A).ln();
    let below = report(&pipe(0.95 * onset));
    assert_eq!(below["current_a"], 0.0, "{below}");
    assert_eq!(below["emitters"][0]["corona_share"], 0.0, "{below}");
    let above = report(&pipe(1.05 * onset));
    assert!(above["current_a"].as_f64().unwrap() > 0.0, "{above}");
    assert_eq!(above["emitters"][0]["corona_share"], 1.0, "{above}");
}

#[test]
fn a_wire_in_a_pipe_carries_the_coaxial_coronas_current() {
    let onset = onset_field(A, 1.0, 1.0) * A * (equivalent_radius() / A).ln();
    for factor in [1.3, 2.0] {
        let volts = factor * onset;
        let r = report(&pipe(volts));
        assert_eq!(r["converged"], true, "{r}");
        let per_length = r["current_a"].as_f64().unwrap() / (2.0 * MM);
        let expected = coaxial_current(volts, equivalent_radius());
        assert!((per_length / expected - 1.0).abs() < 0.15, "{factor}: {per_length} A/m against {expected} A/m");
        // All of it reaches the pipe, and the pipe's pull on the air balances by symmetry.
        let collected: f64 = r["collectors"].as_array().unwrap().iter().map(|c| c["current_a"].as_f64().unwrap()).sum();
        assert!((collected / r["current_a"].as_f64().unwrap() - 1.0).abs() < 1e-6, "{r}");
        let push = r["force_on_air_n"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap().abs()).fold(0.0, f64::max);
        let scale = r["current_a"].as_f64().unwrap() * 19.5 * MM / MU;
        assert!(push < 0.02 * scale, "{r}");
        // The supply's power is the voltage times the current.
        assert!((r["power_w"].as_f64().unwrap() / (volts * r["current_a"].as_f64().unwrap()) - 1.0).abs() < 1e-9, "{r}");
    }
}

#[test]
fn a_wire_above_a_plate_pushes_the_air_by_current_times_height_over_mobility() {
    // A 0.1 mm wire 20 mm above a grounded plate, in a 61 x 31 mm slice, 1 mm cells; the plate
    // fills the bottom row.
    let mut case = grid([61, 31, 2], [61.0 * MM, 31.0 * MM, 2.0 * MM]);
    case.bodies = vec![
        cuboid("wire", [30.3 * MM, 21.3 * MM, 0.0], [30.7 * MM, 21.7 * MM, 2.0 * MM], true),
        cuboid("plate", [0.0, 0.0, 0.0], [61.0 * MM, 1.0 * MM, 2.0 * MM], false),
    ];
    case.ion_wind = Some(IonWind {
        emitters: vec![Emitter { body: "wire".into(), voltage_v: 15_000.0, wire_diameter_m: 2.0 * A }],
        collectors: vec![Collector { body: "plate".into(), voltage_v: 0.0 }],
        mobility_m2_per_vs: MU,
        ..Default::default()
    });
    let r = report(&case);
    assert_eq!(r["converged"], true, "{r}");
    let current = r["current_a"].as_f64().unwrap();
    assert!(current > 0.0, "{r}");
    let landed = r["collectors"][0]["current_a"].as_f64().unwrap();
    // The ions that reach the plate dropped from the wire's height (21.5 mm) to its top (1 mm).
    let expected = landed * 20.5 * MM / MU;
    let push = r["force_on_air_n"][1].as_f64().unwrap();
    assert!(push < 0.0, "the air is pushed down, toward the plate: {r}");
    assert!((-push / expected - 1.0).abs() < 0.1, "{push} N against {expected} N: {r}");
    // The device is pushed up.
    assert!(r["thrust_n"][1].as_f64().unwrap() > 0.0, "{r}");
    // Current is conserved: emitted = landed + what left elsewhere.
    let lost = ["lost_to_insulators_a", "lost_through_sides_a", "trapped_a"].iter().map(|k| r[k].as_f64().unwrap()).sum::<f64>();
    assert!(((landed + lost) / current - 1.0).abs() < 1e-6, "{r}");
}

#[test]
fn refusals_name_what_is_wrong() {
    let mut case = pipe(10_000.0);
    let wind = case.ion_wind.as_mut().unwrap();
    wind.emitters[0].wire_diameter_m = 1e-3;
    let why = case.ion_wind.as_ref().unwrap().solve(&case).err().unwrap().to_string();
    assert!(why.contains("too thick"), "{why}");
    let mut case = pipe(10_000.0);
    case.ion_wind.as_mut().unwrap().collectors[0].body = "nothing".into();
    let why = case.ion_wind.as_ref().unwrap().solve(&case).err().unwrap().to_string();
    assert!(why.contains("nothing"), "{why}");
    let mut case = pipe(10_000.0);
    case.ion_wind.as_mut().unwrap().emitters.push(Emitter { body: "west".into(), voltage_v: -5000.0, wire_diameter_m: 1e-4 });
    let why = case.ion_wind.as_ref().unwrap().solve(&case).err().unwrap().to_string();
    assert!(why.contains("more than one electrode"), "{why}");
}

#[test]
fn the_ions_blow_the_air_toward_the_plate_in_a_flow_run() {
    use cfd_solvers::fvm::{PressureBoundaryType, VelocityBoundaryType};
    let mut case = grid([31, 21, 1], [31.0 * MM, 21.0 * MM, 1.0 * MM]);
    case.bodies = vec![
        cuboid("wire", [15.3 * MM, 15.3 * MM, 0.0], [15.7 * MM, 15.7 * MM, 1.0 * MM], true),
        cuboid("plate", [0.0, 0.0, 0.0], [31.0 * MM, 1.0 * MM, 1.0 * MM], false),
    ];
    case.ion_wind = Some(IonWind {
        emitters: vec![Emitter { body: "wire".into(), voltage_v: 12_000.0, wire_diameter_m: 2.0 * A }],
        collectors: vec![Collector { body: "plate".into(), voltage_v: 0.0 }],
        ..Default::default()
    });
    case.method = FlowMethod::Piso;
    case.output = PolyOutput { steps: 500, output_interval: 500 };
    case.config.dt = 2e-4;
    case.config.density = 1.2;
    case.config.kinematic_viscosity = 1.5e-5;
    case.config.balanced_body_force = true;
    for (patch, kind) in [
        ("left", VelocityBoundaryType::ZeroGradient),
        ("right", VelocityBoundaryType::ZeroGradient),
        ("top", VelocityBoundaryType::ZeroGradient),
        ("front", VelocityBoundaryType::Slip),
        ("back", VelocityBoundaryType::Slip),
    ] {
        case.velocity_boundaries.push(VelocityPatch { patch: patch.into(), kind, value: Vec3::ZERO });
    }
    for patch in ["left", "right", "top"] {
        case.pressure_boundaries.push(PressurePatch { patch: patch.into(), kind: PressureBoundaryType::FixedValue, value: 0.0 });
    }
    let dir = std::env::temp_dir().join(format!("ion-wind-flow-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let manifest = Case::CollocatedFlow3d(case).run(&dir).unwrap();
    assert!(manifest.capabilities.iter().any(|c| c == "ionic_wind_v1"));
    assert!(manifest.files.iter().any(|f| f == "ion_wind.json") && manifest.files.iter().any(|f| f == "ion_wind.vti"), "{:?}", manifest.files);
    assert!(manifest.metrics["ion_thrust_n"] > 0.0);
    let last = manifest.files.iter().filter(|f| f.starts_with("flow_") && f.ends_with(".vtu")).max().unwrap();
    let text = std::fs::read_to_string(dir.join(last)).unwrap();
    let start = text.find("Name=\"velocity_m_per_s\"").unwrap();
    let body = &text[start..];
    let body = &body[body.find('>').unwrap() + 1..body.find("</DataArray>").unwrap()];
    let v: Vec<f64> = body.split_whitespace().map(|x| x.parse().unwrap()).collect();
    let down = v.chunks(3).map(|c| c[1]).fold(f64::INFINITY, f64::min);
    let up = v.chunks(3).map(|c| c[1]).fold(f64::NEG_INFINITY, f64::max);
    // A jet from the wire down onto the plate, stronger than anything rising.
    assert!(down < -0.1 && -down > up, "down {down} m/s, up {up} m/s");
    // The wire is no solid in the air (the plate's 31 cells are the only ones left out), and the
    // jet is strongest right below it: halfway down, the middle of the row is the fastest.
    assert_eq!(v.len(), 3 * 31 * 20);
    let row: Vec<f64> = (0..31).map(|i| v[3 * (7 * 31 + i) + 1]).collect();
    assert!(row.iter().all(|w| row[15] <= *w + 1e-3) && row[15] < -0.5, "{row:?}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A torus about the z axis: ring radius `big`, tube radius `small`, at height `z`.
fn torus(name: &str, big: f64, small: f64, z: f64, centre: [f64; 2]) -> SurfaceBody {
    let (n, k) = (96, 8);
    let mut vertices = Vec::new();
    for i in 0..n {
        let u = 2.0 * std::f64::consts::PI * i as f64 / n as f64;
        for j in 0..k {
            let v = 2.0 * std::f64::consts::PI * j as f64 / k as f64;
            let r = big + small * v.cos();
            vertices.push([centre[0] + r * u.cos(), centre[1] + r * u.sin(), z + small * v.sin()]);
        }
    }
    let at = |i: usize, j: usize| (i % n) * k + (j % k);
    let mut triangles = Vec::new();
    for i in 0..n {
        for j in 0..k {
            let (a, b, c, d) = (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
            triangles.push([a, b, c]);
            triangles.push([a, c, d]);
        }
    }
    SurfaceBody { name: name.into(), vertices, triangles, lumped: true }
}

#[test]
fn a_ring_levitator_is_pushed_along_its_axis() {
    // A 0.1 mm wire ring of 30 mm radius 10 mm above a collector ring of the same radius (a
    // 3 mm thick torus), in a 90 x 90 x 50 mm box of 1.5 mm cells.
    let h = 1.5 * MM;
    let mut case = grid([60, 60, 34], [60.0 * h, 60.0 * h, 34.0 * h]);
    let centre = [45.0 * MM, 45.0 * MM];
    let mut collector = torus("collector", 30.0 * MM, 3.0 * MM, 15.0 * MM, centre);
    collector.lumped = false;
    case.bodies = vec![torus("emitter", 30.0 * MM, 0.3 * MM, 25.0 * MM, centre), collector];
    case.ion_wind = Some(IonWind {
        emitters: vec![Emitter { body: "emitter".into(), voltage_v: 12_000.0, wire_diameter_m: 2.0 * A }],
        collectors: vec![Collector { body: "collector".into(), voltage_v: 0.0 }],
        grounded_sides: vec!["front".into()],
        ..Default::default()
    });
    let r = report(&case);
    assert_eq!(r["converged"], true, "{r}");
    // The ring's measured length is its circumference.
    let length = r["emitters"][0]["wire_length_m"].as_f64().unwrap();
    assert!((length / (2.0 * std::f64::consts::PI * 30.0 * MM) - 1.0).abs() < 0.1, "{length} m");
    let thrust: Vec<f64> = r["thrust_n"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
    // Up (the ions fall from the wire to the collector below it), and nearly only up.
    assert!(thrust[2] > 0.0, "{r}");
    assert!(thrust[0].abs().max(thrust[1].abs()) < 0.05 * thrust[2], "{r}");
    let current = r["current_a"].as_f64().unwrap();
    let collected = r["collectors"][0]["current_a"].as_f64().unwrap();
    assert!(collected > 0.8 * current, "{r}");
}
