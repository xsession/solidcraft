//! Rotating regions (`rotating_regions_v1`, MRF): a closed box lying wholly in a region
//! settles into exact solid-body rotation with p = ½Ω²r²; a rotor in a partial region stirs
//! the fluid in its direction of turn; a ring region (`rotating_rings_v1`) turns its ring and
//! leaves the still post inside it and the walls around it still; porous blades on a ring
//! stir it as solid ones do; bad regions are refused.
use cfd_solvers::fvm::{PressureBoundaryType, VelocityBoundaryType};
use cfd_solvers::{case::rotating::RotatingRegion, case::*, core::Vec3};
use std::sync::atomic::{AtomicUsize, Ordering};
static NEXT: AtomicUsize = AtomicUsize::new(0);

struct Scratch(std::path::PathBuf);
impl Scratch {
    fn new() -> Self {
        let p = std::env::temp_dir().join(format!("cfd-rotating-{}-{}", std::process::id(), NEXT.fetch_add(1, Ordering::Relaxed)));
        std::fs::create_dir_all(&p).unwrap();
        Self(p)
    }
}
impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// One radian per second.
const RPM_ONE_RAD: f64 = 60.0 / std::f64::consts::TAU;

/// A closed n × n × 1 box of side `side`, no-slip walls, slip front and back.
fn closed_box(n: usize, side: f64, steps: usize, dt: f64) -> CollocatedFlowCase {
    let mut case = CollocatedFlowCase {
        mesh: PolyMeshSpec { dimensions: [n, n, 1], lengths: Vec3::new(side, side, side / n as f64), xy_shear: 0.0, coordinates: None, open_sides: Vec::new() },
        method: FlowMethod::Piso,
        output: PolyOutput { steps, output_interval: steps },
        ..Default::default()
    };
    case.config.dt = dt;
    case.config.density = 1.0;
    case.config.kinematic_viscosity = 1e-3;
    case.config.pressure_tolerance = 1e-10;
    case.config.pressure_iterations = 4000;
    case.config.piso_neighbour_update = true;
    case.config.balanced_body_force = true;
    for (name, kind) in [
        ("left", VelocityBoundaryType::FixedValue),
        ("right", VelocityBoundaryType::FixedValue),
        ("bottom", VelocityBoundaryType::FixedValue),
        ("top", VelocityBoundaryType::FixedValue),
        ("front", VelocityBoundaryType::Slip),
        ("back", VelocityBoundaryType::Slip),
    ] {
        case.velocity_boundaries.push(VelocityPatch { patch: name.into(), kind, value: Vec3::ZERO });
    }
    let _ = PressureBoundaryType::ZeroGradient;
    case
}

fn region(name: &str, min: [usize; 3], max: [usize; 3], centre: Vec3, rpm: f64) -> RotatingRegion {
    RotatingRegion { name: name.into(), min, max, axis_point: centre, axis: Vec3::new(0.0, 0.0, 1.0), rpm, radii: None }
}

/// Cell velocities and pressures of the last VTU frame, in cell order.
fn fields(dir: &std::path::Path) -> (Vec<Vec3>, Vec<f64>) {
    let mut frames: Vec<_> = std::fs::read_dir(dir)
        .unwrap()
        .filter_map(|e| e.ok().map(|e| e.file_name().to_string_lossy().to_string()))
        .filter(|n| n.ends_with(".vtu"))
        .collect();
    frames.sort();
    let text = std::fs::read_to_string(dir.join(frames.last().unwrap())).unwrap();
    let array = |name: &str| -> Vec<f64> {
        let start = text.find(&format!("Name=\"{name}\"")).unwrap();
        let body = &text[start..];
        let body = &body[body.find('>').unwrap() + 1..body.find("</DataArray>").unwrap()];
        body.split_whitespace().map(|v| v.parse().unwrap()).collect()
    };
    let u = array("velocity_m_per_s").chunks(3).map(|c| Vec3::new(c[0], c[1], c[2])).collect();
    (u, array("kinematic_pressure_m2_per_s2"))
}

#[test]
fn a_box_turning_with_its_frame_settles_into_solid_body_rotation() {
    let scratch = Scratch::new();
    let (n, side) = (16, 0.1);
    let centre = Vec3::new(0.05, 0.05, 0.0);
    // Ω = 1 rad/s, dt 0.02 s (diffusion number 0.5), 1500 steps: 30 s, three viscous
    // times L²/ν. With balanced body forces solid-body rotation is reproduced to round-off;
    // with the cell Gauss gradient it was off by 0.49 % of Ω R on this grid.
    let mut case = closed_box(n, side, 1500, 0.02);
    case.rotating_regions.push(region("box", [0, 0, 0], [n, n, 1], centre, RPM_ONE_RAD));
    let manifest = Case::CollocatedFlow3d(case).run(&scratch.0).unwrap();
    assert!(manifest.capabilities.iter().any(|c| c == "rotating_regions_v1"));
    let (u, p) = fields(&scratch.0);
    let h = side / n as f64;
    let centre_of = |c: usize| Vec3::new((c % n) as f64 * h + h / 2.0, (c / n) as f64 * h + h / 2.0, 0.0) - centre;
    let mut worst: f64 = 0.0;
    for (c, v) in u.iter().enumerate() {
        let r = centre_of(c);
        let exact = Vec3::new(-r.y, r.x, 0.0);
        worst = worst.max((*v - exact).norm());
    }
    let tip = 0.05; // Ω R
    eprintln!("solid-body rotation: max velocity error {:.3e} of Ω R", worst / tip);
    assert!(worst < 1e-6 * tip, "{worst}");
    // p = a + ½ Ω² r²: least-squares fit over the cells off the wall, whose
    // zero-gradient pressure boundary is only first order.
    let (mut sx, mut sy, mut sxx, mut sxy, mut k) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for c in 0..n * n {
        let (i, j) = (c % n, c / n);
        if i == 0 || j == 0 || i == n - 1 || j == n - 1 {
            continue;
        }
        let r = centre_of(c);
        let x = r.x * r.x + r.y * r.y;
        sx += x;
        sy += p[c];
        sxx += x * x;
        sxy += x * p[c];
        k += 1.0;
    }
    let slope = (k * sxy - sx * sy) / (k * sxx - sx * sx);
    eprintln!("pressure curvature {slope:.5}, exact 0.5");
    assert!((slope - 0.5).abs() < 1e-6, "{slope}");
    let report: serde_json::Value = serde_json::from_slice(&std::fs::read(scratch.0.join("rotating_regions.json")).unwrap()).unwrap();
    let swirl = report["regions"][0]["swirl_ratio"].as_f64().unwrap();
    assert!((swirl - 1.0).abs() < 0.01, "{report}");
}

#[test]
fn a_rotor_in_a_partial_region_stirs_the_fluid_its_way() {
    let scratch = Scratch::new();
    let (n, side) = (16, 0.16);
    let centre = Vec3::new(0.08, 0.08, 0.0);
    let mut swirls = vec![];
    for (name, rpm) in [("forward", 2.0 * RPM_ONE_RAD), ("reverse", -2.0 * RPM_ONE_RAD)] {
        let mut case = closed_box(n, side, 1500, 0.01);
        // A 6 × 2 bar through the centre, inside an 8 × 8 rotating region.
        case.obstacles.push(GridObstacle { name: "rotor".into(), min: [5, 7, 0], max: [11, 9, 1] });
        case.rotating_regions.push(region("hub", [4, 4, 0], [12, 12, 1], centre, rpm));
        let dir = scratch.0.join(name);
        Case::CollocatedFlow3d(case).run(&dir).unwrap();
        let report: serde_json::Value = serde_json::from_slice(&std::fs::read(dir.join("rotating_regions.json")).unwrap()).unwrap();
        assert_eq!(report["regions"][0]["cells"], 64 - 12);
        let mesh: serde_json::Value = serde_json::from_slice(&std::fs::read(dir.join("mesh_report.json")).unwrap()).unwrap();
        assert!(mesh["relative_boundary_flux_imbalance"].as_f64().unwrap() < 1e-6, "{mesh}");
        swirls.push(report["regions"][0]["swirl_ratio"].as_f64().unwrap());
    }
    eprintln!("swirl ratios {swirls:?}");
    // The fluid turns with the rotor, slower than it, whichever way it spins.
    assert!(swirls.iter().all(|s| *s > 0.05 && *s < 1.0), "{swirls:?}");
    assert!((swirls[0] - swirls[1]).abs() < 0.05, "symmetric: {swirls:?}");
}

/// A rotor ring between a still post (a bore) and still walls (a housing), as in a scanner's
/// gantry. A block region turns the walls of everything in it, the post's too; a ring region
/// turns only the cells between its radii, so the post stays still.
#[test]
fn a_ring_region_turns_its_ring_and_leaves_the_post_inside_it_still() {
    let scratch = Scratch::new();
    let (n, side) = (20, 0.2);
    let h = side / n as f64;
    let centre = Vec3::new(0.1, 0.1, 0.0);
    let blades = [(15, 9), (9, 15), (3, 9), (9, 3)];
    let run = |name: &str, radii: Option<[f64; 2]>, with_blades: bool| {
        let mut case = closed_box(n, side, 400, 0.01);
        // A still 4 × 4 post at the centre, and maybe a rotor: four 2 × 2 blades on a ring.
        case.obstacles.push(GridObstacle { name: "post".into(), min: [8, 8, 0], max: [12, 12, 1] });
        if with_blades {
            for (i, j) in blades {
                case.obstacles.push(GridObstacle { name: format!("blade_{i}_{j}"), min: [i, j, 0], max: [i + 2, j + 2, 1] });
            }
        }
        let mut r = region("rotor", [1, 1, 0], [n - 1, n - 1, 1], centre, 2.0 * RPM_ONE_RAD);
        r.radii = radii;
        case.rotating_regions.push(r);
        let dir = scratch.0.join(name);
        let manifest = Case::CollocatedFlow3d(case).run(&dir).unwrap();
        assert!(manifest.capabilities.iter().any(|c| c == "rotating_rings_v1"));
        let report: serde_json::Value = serde_json::from_slice(&std::fs::read(dir.join("rotating_regions.json")).unwrap()).unwrap();
        let fastest = fields(&dir).0.iter().map(|u| u.norm()).fold(0.0, f64::max);
        (report, fastest)
    };
    let ring = Some([0.045, 0.085]);
    // No blades: a block region spins the post's walls, which stir the fluid; a ring of fluid
    // alone has no walls to turn, and the fluid stays at rest.
    let (_, block) = run("block", None, false);
    let (_, still) = run("still", ring, false);
    eprintln!("fastest fluid without blades: block {block:.3e}, ring {still:.3e} m/s");
    assert!(block > 0.01, "{block}");
    assert!(still < 1e-9, "{still}");
    // With blades on the ring, the ring turns them and they stir the fluid their way.
    let (report, _) = run("blades", ring, true);
    let swirl = report["regions"][0]["swirl_ratio"].as_f64().unwrap();
    assert!(swirl > 0.05 && swirl < 1.0, "{report}");
    assert_eq!(report["regions"][0]["radii_m"], serde_json::json!([0.045, 0.085]));
    // The ring holds the fluid cells whose centres lie 0.045 to 0.085 m from the axis.
    let expected = (0..n * n)
        .filter(|&c| {
            let (i, j) = (c % n, c / n);
            let blade = blades.iter().any(|&(a, b)| (a..a + 2).contains(&i) && (b..b + 2).contains(&j));
            let (x, y) = ((i as f64 + 0.5) * h - 0.1, (j as f64 + 0.5) * h - 0.1);
            !blade && (1..n - 1).contains(&i) && (1..n - 1).contains(&j) && (0.045..=0.085).contains(&(x * x + y * y).sqrt())
        })
        .count();
    assert_eq!(report["regions"][0]["cells"].as_u64(), Some(expected as u64), "{report}");
}

/// Porous blades on the ring (fins finer than the grid, a cooler on a rotor) turn with it: they
/// resist the air's motion relative to them, so they stir it as solid blades do, and the air
/// through them moves nearly with them.
#[test]
fn porous_blades_on_a_ring_drag_its_fluid_round_with_them() {
    let scratch = Scratch::new();
    let (n, side) = (20, 0.2);
    let mut case = closed_box(n, side, 400, 0.01);
    case.obstacles.push(GridObstacle { name: "post".into(), min: [8, 8, 0], max: [12, 12, 1] });
    for (i, j) in [(15, 9), (9, 15), (3, 9), (9, 3)] {
        case.porous_blocks.push(PorousBlock {
            name: format!("blade_{i}_{j}"),
            min: [i, j, 0],
            max: [i + 2, j + 2, 1],
            viscous_resistance_per_m2: 1e6,
            inertial_resistance_per_m: 0.0,
            power_w: None,
        });
    }
    let mut r = region("rotor", [1, 1, 0], [n - 1, n - 1, 1], Vec3::new(0.1, 0.1, 0.0), 2.0 * RPM_ONE_RAD);
    r.radii = Some([0.045, 0.085]);
    case.rotating_regions.push(r);
    Case::CollocatedFlow3d(case).run(&scratch.0).unwrap();
    let read = |name: &str| -> serde_json::Value { serde_json::from_slice(&std::fs::read(scratch.0.join(name)).unwrap()).unwrap() };
    let swirl = read("rotating_regions.json")["regions"][0]["swirl_ratio"].as_f64().unwrap();
    assert!(swirl > 0.3 && swirl < 1.0, "{swirl}");
    // The blades' centres lie 0.06 to 0.07 m from the axis, moving at 2 rad/s: 0.12 to 0.14 m/s.
    // Relative to them, the air in them is nearly still (1.3 % of their speed here; an
    // explicit force β·Ω×r beside the drag, interpolated apart from it, spun the air at 1.8 Ω).
    let zones = read("porous_zones.json");
    assert_eq!(zones["velocity"], "relative to the zone: a zone in a rotating region turns with it");
    for zone in zones["zones"].as_array().unwrap() {
        let relative = zone["mean_superficial_speed_m_per_s"].as_f64().unwrap();
        assert!(relative < 0.03 * 0.12, "{zone}");
    }
}

#[test]
fn bad_rotating_regions_are_refused() {
    let scratch = Scratch::new();
    let centre = Vec3::new(0.05, 0.05, 0.0);
    let run = |r: Vec<RotatingRegion>, dt: f64, name: &str| {
        let mut case = closed_box(10, 0.1, 2, dt);
        case.rotating_regions = r;
        Case::CollocatedFlow3d(case).run(&scratch.0.join(name))
    };
    assert!(run(vec![region("a", [0, 0, 0], [10, 10, 1], centre, RPM_ONE_RAD)], 0.1, "ok").is_ok());
    assert!(run(vec![region("a", [0, 0, 0], [11, 10, 1], centre, 1.0)], 0.1, "outside").is_err());
    assert!(run(vec![region("a", [3, 0, 0], [3, 10, 1], centre, 1.0)], 0.1, "empty").is_err());
    let mut flat = region("a", [0, 0, 0], [5, 5, 1], centre, 1.0);
    flat.axis = Vec3::ZERO;
    assert!(run(vec![flat], 0.1, "axis").is_err());
    assert!(run(vec![region("a", [0, 0, 0], [5, 5, 1], centre, 1.0), region("b", [4, 4, 0], [8, 8, 1], centre, 1.0)], 0.1, "overlap").is_err());
    assert!(run(vec![region("a", [0, 0, 0], [5, 5, 1], centre, 1.0), region("a", [6, 6, 0], [8, 8, 1], centre, 1.0)], 0.1, "names").is_err());
    // Radii out of order, or negative.
    for radii in [[0.03, 0.02], [-0.01, 0.02], [0.02, f64::NAN]] {
        let mut ring = region("a", [0, 0, 0], [5, 5, 1], centre, 1.0);
        ring.radii = Some(radii);
        assert!(run(vec![ring], 0.1, "radii").is_err(), "{radii:?}");
    }
    // 3 rad/s × 0.1 s = 0.3 rad per step: too coarse for the explicit frame term.
    assert!(run(vec![region("a", [0, 0, 0], [5, 5, 1], centre, 3.0 * RPM_ONE_RAD)], 0.1, "fast").is_err());
    // JSON round trip; unknown keys are refused.
    let mut case = closed_box(10, 0.1, 2, 0.1);
    case.rotating_regions.push(region("a", [0, 0, 0], [5, 5, 1], centre, 100.0));
    let json = serde_json::to_value(&case).unwrap();
    assert_eq!(json["rotating_regions"][0]["rpm"], 100.0);
    let mut extra = json.clone();
    extra["rotating_regions"][0]["slip"] = serde_json::json!(true);
    assert!(serde_json::from_value::<CollocatedFlowCase>(extra).is_err());
}
