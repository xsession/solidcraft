//! The strength solvers against closed formulas.
use cfd_solvers::{
    case::Case,
    fem::{mesh_part, FlatPart, Hold, PartForce, PartMesh, PartSupport, Refinement, Region, ThickRing},
    mechanics::{shoulder, LineContact, PlaneSpring, ShaftLoad, ShaftPart, SteppedShaft, StripBending},
};
use std::f64::consts::PI;

const E: f64 = 200e9;

fn close(a: f64, b: f64, by: f64, what: &str) {
    assert!((a - b).abs() <= by * b.abs(), "{what}: {a:.6e} instead of {b:.6e}");
}

fn box_of(w: f64, h: f64) -> Vec<[f64; 2]> {
    vec![[0.0, 0.0], [w, 0.0], [w, h], [0.0, h]]
}

fn circle(r: f64, n: usize) -> Vec<[f64; 2]> {
    (0..n).map(|k| 2.0 * PI * k as f64 / n as f64).map(|a| [r * a.cos(), r * a.sin()]).collect()
}

fn place(x: f64, y: f64, r: f64) -> Region {
    Region { at_m: [x, y], radius_m: r, outside: false }
}

fn part<'a>(mesh: &'a PartMesh, t: f64, supports: &'a [PartSupport], forces: &'a [PartForce]) -> FlatPart<'a> {
    FlatPart { mesh, thickness_m: t, rings: &[], youngs_modulus_pa: E, poisson_ratio: 0.3, density_kg_m3: 0.0, supports, forces, acceleration_m_s2: [0.0; 3], spin_rad_s: 0.0, spin_centre_m: [0.0; 2] }
}

fn area(m: &PartMesh) -> f64 {
    m.triangles.iter().map(|t| t.map(|v| m.points[v])).map(|[a, b, c]| ((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])) / 2.0).sum()
}

#[test]
fn the_mesh_fills_the_part_with_good_triangles() {
    let mut star = vec![];
    for k in 0..24 {
        let (a, r) = (2.0 * PI * k as f64 / 24.0, if k % 2 == 0 { 1e-3 } else { 0.72e-3 });
        star.push([r * a.cos(), r * a.sin()]);
    }
    let hole = circle(0.3e-3, 40);
    let polygon = |p: &[[f64; 2]]| (0..p.len()).map(|k| (p[k], p[(k + 1) % p.len()])).map(|(a, b)| (a[0] * b[1] - b[0] * a[1]) / 2.0).sum::<f64>();
    let fine = Refinement { at_m: [1e-3, 0.0], radius_m: 0.05e-3, size_m: 0.01e-3 };
    let m = mesh_part(&star, std::slice::from_ref(&hole), 0.1e-3, &[fine]).unwrap();
    close(area(&m), polygon(&star) - polygon(&hole), 1e-6, "area");
    let least = m.triangles.iter().map(|t| {
        let q = t.map(|v| m.points[v]);
        let l: [f64; 3] = std::array::from_fn(|k| (q[k][0] - q[(k + 1) % 3][0]).hypot(q[k][1] - q[(k + 1) % 3][1]));
        (0..3).map(|k| ((l[k].powi(2) + l[(k + 1) % 3].powi(2) - l[(k + 2) % 3].powi(2)) / (2.0 * l[k] * l[(k + 1) % 3])).acos().to_degrees()).fold(180.0, f64::min)
    });
    let least = least.fold(180.0, f64::min);
    assert!(least > 18.0, "{least}");
    // Near the fine place the triangles are small, and only there.
    let near = m.points.iter().filter(|p| (p[0] - 1e-3).hypot(p[1]) < 0.05e-3).count();
    assert!(near > 15 && m.points.len() < 3000, "{near} of {}", m.points.len());
}

#[test]
fn a_mesh_says_what_is_wrong_with_an_outline() {
    let bow = [[0.0, 0.0], [1.0, 1.0], [1.0, 0.0], [0.0, 1.0]];
    let _ = mesh_part(&bow, &[], 0.2, &[]); // crossing lines: an error or a mesh, never a hang or a panic
    assert!(mesh_part(&[[0.0, 0.0], [1.0, 0.0]], &[], 0.1, &[]).is_err());
    assert!(mesh_part(&[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]], &[], 0.1, &[]).is_err());
    assert!(mesh_part(&box_of(1.0, 1.0), &[vec![[3.0, 3.0], [4.0, 3.0], [3.0, 4.0]]], 0.1, &[]).is_err());
    assert!(mesh_part(&box_of(1.0, 1.0), &[], f64::NAN, &[]).is_err());
}

#[test]
fn a_cantilever_bends_in_its_plane_and_across_it() {
    let (l, h, t, f) = (10e-3, 1e-3, 0.2e-3, 0.5);
    let mesh = mesh_part(&box_of(l, h), &[], 0.25e-3, &[]).unwrap();
    let hold = [PartSupport { region: place(-100.0, h / 2.0, 100.0 + 1e-8), hold: Hold::Fixed }];
    let end = place(100.0 + l, h / 2.0, 100.0 + 1e-8);
    let made = part(&mesh, t, &hold, &[PartForce { region: end, force_n: [0.0, f, 0.0] }]).solve().unwrap();
    let tip = mesh.points.iter().position(|p| *p == [l, h]).unwrap_or_else(|| mesh.points.iter().enumerate().min_by(|a, b| (a.1[0] - l).hypot(a.1[1] - h).total_cmp(&(b.1[0] - l).hypot(b.1[1] - h))).unwrap().0);
    let i = t * h.powi(3) / 12.0;
    close(made.displacement_m[tip][1], f * l.powi(3) / (3.0 * E * i) * (1.0 + 0.78 * (h / l).powi(2)), 0.01, "in its plane");
    close(made.reaction_n[1], -f, 1e-9, "reaction");
    // Half way out, at the edge: 6 F x / (t h^2).
    let (k, p) = mesh.points.iter().enumerate().filter(|(_, p)| p[1] > h * 0.999_999).min_by(|a, b| (a.1[0] - l / 2.0).abs().total_cmp(&(b.1[0] - l / 2.0).abs())).unwrap();
    close(made.von_mises_pa[k], 6.0 * f * (l - p[0]) / (t * h * h), 0.01, "stress in its plane");

    let f = 0.01;
    let made = part(&mesh, t, &hold, &[PartForce { region: end, force_n: [0.0, 0.0, f] }]).solve().unwrap();
    close(made.displacement_m[tip][2], f * l.powi(3) / (3.0 * E * h * t.powi(3) / 12.0), 0.02, "across it");
    close(made.von_mises_pa[k], 6.0 * f * (l - p[0]) / (h * t * t), 0.02, "stress across it");
}

#[test]
fn a_hole_in_a_wide_strip_raises_the_stress_as_howland_says() {
    // Hole of 0.2 of the width: 2.51 times the stress in the narrow section (3.14 times that of the whole one).
    let (w, l, r) = (10e-3, 40e-3, 1e-3);
    let strip = vec![[-l / 2.0, -w / 2.0], [l / 2.0, -w / 2.0], [l / 2.0, w / 2.0], [-l / 2.0, w / 2.0]];
    let mesh = mesh_part(&strip, &[circle(r, 200)], 1e-3, &[Refinement { at_m: [0.0, 0.0], radius_m: r, size_m: 0.08e-3 }]).unwrap();
    let t = 1e-3;
    let hold = [PartSupport { region: place(-100.0 - l / 2.0, 0.0, 100.0 + 1e-6), hold: Hold::Fixed }];
    let pull = [PartForce { region: place(100.0 + l / 2.0, 0.0, 100.0 + 1e-6), force_n: [1000.0, 0.0, 0.0] }];
    let made = part(&mesh, t, &hold, &pull).solve().unwrap();
    let most = mesh.points.iter().zip(&made.von_mises_pa).filter(|(p, _)| p[0].hypot(p[1]) < 1.01 * r).map(|q| *q.1).fold(0.0, f64::max);
    close(most, 3.14 * 1000.0 / (w * t), 0.02, "at the hole");
}

#[test]
fn a_ring_that_spins_and_a_plate_under_its_weight() {
    // Thin ring at speed: rho w^2 (..) at the bore, Timoshenko.
    let (a, b, spin, rho) = (4e-3, 20e-3, 5000.0, 7850.0);
    let mesh = mesh_part(&circle(b, 160), &[circle(a, 80)], 1.5e-3, &[Refinement { at_m: [0.0; 2], radius_m: a, size_m: 0.3e-3 }]).unwrap();
    // The loads balance, so a short piece of the rim can hold it without changing much at the far side.
    let hold = [PartSupport { region: place(b, 0.0, 0.9e-3), hold: Hold::Fixed }];
    let made = FlatPart { density_kg_m3: rho, spin_rad_s: spin, ..part(&mesh, 1e-3, &hold, &[]) }.solve().unwrap();
    let bore: Vec<f64> = mesh.points.iter().zip(&made.tension_pa).filter(|(p, _)| p[0].hypot(p[1]) < 1.002 * a && p[0] < 0.0).map(|q| *q.1).collect();
    close(bore.iter().sum::<f64>() / bore.len() as f64, (3.0 + 0.3) / 4.0 * rho * spin * spin * (b * b + (1.0 - 0.3) / (3.0 + 0.3) * a * a), 0.02, "hoop stress at the bore");

    // A round plate, held all round, pressed by its own weight times 1000 g.
    let (r, t, g) = (5e-3, 0.1e-3, 9806.65);
    let mesh = mesh_part(&circle(r, 120), &[], 0.5e-3, &[]).unwrap();
    let q = rho * t * g;
    let stiff = E * t.powi(3) / 12.0 / (1.0 - 0.09);
    for (hold, factor) in [(Hold::Fixed, 1.0), (Hold::Pinned, 5.3 / 1.3)] {
        let hold = [PartSupport { region: Region { at_m: [0.0; 2], radius_m: 0.9 * r, outside: true }, hold }];
        let made = FlatPart { density_kg_m3: rho, acceleration_m_s2: [0.0, 0.0, g], ..part(&mesh, t, &hold, &[]) }.solve().unwrap();
        let most = made.displacement_m.iter().map(|d| d[2]).fold(0.0, f64::max);
        close(most, factor * q * r.powi(4) / (64.0 * stiff), 0.02, "middle of the plate");
        close(made.reaction_n[2], -q * PI * r * r, 0.002, "weight");
    }
}

#[test]
fn a_thick_rim_and_a_part_that_is_not_held() {
    let (r, t) = (5e-3, 0.1e-3);
    let mesh = mesh_part(&circle(r, 90), &[circle(0.5e-3, 24)], 0.5e-3, &[]).unwrap();
    let hold = [PartSupport { region: place(0.0, 0.0, 0.51e-3), hold: Hold::Fixed }];
    let ring = [ThickRing { at_m: [0.0; 2], inner_m: 4e-3, outer_m: 6e-3, thickness_m: 3.0 * t }];
    let made = FlatPart { density_kg_m3: 8000.0, rings: &ring, acceleration_m_s2: [0.0, 0.0, 1e4], ..part(&mesh, t, &hold, &[]) }.solve().unwrap();
    close(made.reaction_n[2], -8000.0 * 1e4 * t * PI * (16e-6 - 0.25e-6 + 3.0 * 9e-6), 0.02, "weight with its rim");
    let nowhere = [PartSupport { region: place(0.0, 0.0, 0.1e-3), hold: Hold::Fixed }];
    assert!(part(&mesh, t, &nowhere, &[PartForce { region: place(r, 0.0, 1e-3), force_n: [1.0, 0.0, 0.0] }]).solve().is_err());
    assert!(part(&mesh, t, &hold, &[]).solve().is_err());
    assert!(part(&mesh, t, &hold, &[PartForce { region: place(9.0, 0.0, 1e-3), force_n: [1.0, 0.0, 0.0] }]).solve().is_err());
}

fn spiral(inner: f64, outer: f64, coils: f64, pieces: usize) -> Vec<[f64; 2]> {
    (0..=pieces).map(|k| k as f64 / pieces as f64).map(|s| (2.0 * PI * coils * s, inner + (outer - inner) * s)).map(|(a, r)| [r * a.cos(), r * a.sin()]).collect()
}

#[test]
fn a_straight_spring_rolls_into_a_circle() {
    // A moment alone bends a strip into an arc. Its far end is held, so turn it back: clamp the end, turn the hub by a little.
    let (l, w, t) = (20e-3, 0.1e-3, 0.03e-3);
    let line: Vec<[f64; 2]> = (0..=200).map(|k| [l * k as f64 / 200.0, 0.0]).collect();
    let s = PlaneSpring { line_m: line, width_m: w, thickness_m: t, youngs_modulus_pa: E, poisson_ratio: 0.3, centre_m: [0.0; 2] };
    let ei = E * w * t.powi(3) / 12.0;
    let made = s.turn(&[1e-4]).unwrap();
    // Both ends held in place: 4 EI / L.
    close(made[0].torque_nm, 4.0 * ei / l * 1e-4, 1e-3, "stiffness of a held beam");
    close(made[0].max_stress_pa, 4.0 * ei / l * 1e-4 * 6.0 / (w * t * t), 0.02, "its stress");
}

#[test]
fn a_hairspring_is_as_stiff_as_its_length_says() {
    let (w, t) = (0.13e-3, 0.032e-3);
    let line = spiral(0.6e-3, 2.7e-3, 13.0, 1300);
    let long: f64 = line.windows(2).map(|q| (q[1][0] - q[0][0]).hypot(q[1][1] - q[0][1])).sum();
    let s = PlaneSpring { line_m: line, width_m: w, thickness_m: t, youngs_modulus_pa: E, poisson_ratio: 0.3, centre_m: [0.0; 2] };
    let ei = E * w * t.powi(3) / 12.0;
    let made = s.turn(&[0.0, 0.01, PI, 5.0, -5.0, 0.0]).unwrap();
    assert!(made[0].torque_nm.abs() < 1e-15 && made[5].torque_nm.abs() < 1e-12);
    // EI / L with a few percent on top, since the ends are held on a circle and the coils push sideways.
    for k in [1, 2, 3, 4] {
        let stiff = made[k].torque_nm / made[k].angle_rad;
        assert!((0.99..1.12).contains(&(stiff * long / ei)), "{k}: {}", stiff * long / ei);
    }
    // At least the stress of even bending, t E angle / 2 L.
    let even = E * t / 2.0 * 5.0 / long;
    assert!(made[3].max_stress_pa > even && made[3].max_stress_pa < 2.5 * even, "{}", made[3].max_stress_pa / even);
    assert!(made[3].side_force_n[0].hypot(made[3].side_force_n[1]) > 0.0);
    let gap = made[0].least_gap_m.unwrap();
    close(gap, 2.1e-3 / 13.0 - t, 0.02, "between the coils");
    // The torque is the slope of the energy: work round a closed path is nothing, so the way back gives the same.
    let back = s.turn(&[5.0, 2.0]).unwrap()[1].torque_nm;
    let there = s.turn(&[2.0]).unwrap()[0].torque_nm;
    close(back, there, 1e-6, "no memory");
}

#[test]
fn a_strip_is_wound_beyond_its_strength_and_springs_back() {
    let (w, t, y) = (1.3e-3, 0.11e-3, 2800e6);
    let first = 2.0 * y / (E * t);
    let strip = |c: Vec<f64>| StripBending { width_m: w, thickness_m: t, youngs_modulus_pa: E, yield_stress_pa: y, hardening_pa: 0.0, curvature_per_m: c }.run().unwrap();
    let m = y * w * t * t / 6.0;
    let made = strip(vec![0.5 * first, first, 2.0 * first, 1e4 * first, 0.0]);
    close(made[0].moment_nm, 0.5 * m, 1e-6, "elastic");
    close(made[1].moment_nm, m, 1e-6, "first yield");
    assert!(made[0].rest_curvature_per_m.abs() < 1e-6 * first);
    // 1.5 M (1 - (first/k)^2 / 3)
    close(made[2].moment_nm, 1.5 * m * (1.0 - 0.25 / 3.0), 1e-4, "half plastic");
    close(made[3].moment_nm, 1.5 * m, 1e-4, "all plastic");
    // Let go and bent to the same curvature again, it stays elastic.
    let again = strip(vec![2.0 * first, 1.2 * first, 2.0 * first]);
    close(again[2].moment_nm, again[0].moment_nm, 1e-9, "the second winding");
    close(again[0].moment_nm - again[1].moment_nm, 0.8 * m, 1e-6, "elastic on the way back");
    close(again[0].rest_curvature_per_m, 2.0 * first - 1.375 * first, 1e-3, "rest");
}

#[test]
fn a_shaft_carries_its_load_to_its_bearings() {
    let (d, l, f) = (0.5e-3, 8e-3, 2.0);
    let shaft = SteppedShaft { parts: vec![ShaftPart { length_m: l, diameter_m: d }], bearings_m: [0.0, l], loads: vec![ShaftLoad { at_m: l / 4.0, force_n: [f, 0.0], torque_nm: 1e-4 }, ShaftLoad { at_m: 0.75 * l, force_n: [0.0, 0.0], torque_nm: -1e-4 }], youngs_modulus_pa: E, poisson_ratio: 0.3, fillet_m: 0.0 };
    let made = shaft.run().unwrap();
    close(made.bearing_force_n[0][0], -0.75 * f, 1e-6, "near bearing");
    close(made.bearing_force_n[1][0], -0.25 * f, 1e-6, "far bearing");
    let (m, t) = (f * l * 3.0 / 16.0, 1e-4);
    let most = made.stations.iter().map(|s| s.von_mises_pa).fold(0.0, f64::max);
    close(most, ((32.0 * m / (PI * d.powi(3))).powi(2) + 3.0 * (16.0 * t / (PI * d.powi(3))).powi(2)).sqrt(), 1e-6, "bending and torsion");
    let (i, a, b) = (PI * d.powi(4) / 64.0, l / 4.0, 0.75 * l);
    let under = made.stations.iter().min_by(|p, q| (p.at_m - a).abs().total_cmp(&(q.at_m - a).abs())).unwrap();
    close(under.deflection_m[0], f * (a * b).powi(2) / (3.0 * E * i * l) + f * a * b / l / (E / 2.6 * PI * d * d / 4.0 * 0.9), 1e-3, "deflection with its share from shear");

    // A thin pivot beyond its bearing's middle: the stress at its root.
    let pivot = SteppedShaft { parts: vec![ShaftPart { length_m: 0.3e-3, diameter_m: 0.1e-3 }, ShaftPart { length_m: 4e-3, diameter_m: 0.32e-3 }, ShaftPart { length_m: 0.3e-3, diameter_m: 0.1e-3 }],
        bearings_m: [0.15e-3, 4.45e-3], loads: vec![ShaftLoad { at_m: 2.3e-3, force_n: [0.0, 1.0], torque_nm: 0.0 }], youngs_modulus_pa: E, poisson_ratio: 0.3, fillet_m: 0.0 };
    let sharp = |fillet_m| SteppedShaft { fillet_m, ..pivot.clone() }.run().unwrap().stations.iter().map(|s| s.von_mises_pa).fold(0.0, f64::max);
    close(sharp(0.0), 32.0 * 0.5 * 0.15e-3 / (PI * 1e-12), 1e-6, "root of a pivot");
    close(sharp(0.01e-3) / sharp(0.0), shoulder(0.32e-3, 0.1e-3, 0.01e-3).0, 1e-9, "with its notch");
    // Peterson: D/d = 2, r/d = 0.1 gives about 1.75 in bending, 1.45 in torsion... a round trip through the fit.
    assert!((1.7..1.8).contains(&shoulder(2.0, 1.0, 0.1).0) && (1.45..1.55).contains(&shoulder(2.0, 1.0, 0.1).1));
    assert!(SteppedShaft { loads: vec![ShaftLoad { at_m: 1e-3, force_n: [0.0; 2], torque_nm: 1.0 }], ..shaft }.run().is_err());
}

#[test]
fn two_flanks_press_as_hertz_says() {
    // Two steel rollers, 1 N on 1 mm: p0 = sqrt(F' E* / (pi R)).
    let made = LineContact { force_n: 1.0, length_m: 1e-3, radius_m: [1e-3, 1e-3], youngs_modulus_pa: [E, E], poisson_ratio: [0.3, 0.3] }.run().unwrap();
    close(made.peak_pressure_pa, (1000.0 * (E / 2.0 / 0.91) / (PI * 0.5e-3)).sqrt(), 1e-9, "peak");
    close(PI / 2.0 * made.peak_pressure_pa * made.half_width_m * 1e-3, 1.0, 1e-9, "the pressure carries the force");
    assert!(LineContact { force_n: 1.0, length_m: 1e-3, radius_m: [1e-3, -0.9e-3], youngs_modulus_pa: [E, E], poisson_ratio: [0.3, 0.3] }.run().is_err());
}

#[test]
fn the_examples_run_as_cases() {
    for name in ["flat-part-tooth", "hairspring", "mainspring-strip", "pivot-shaft", "flank-contact"] {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("examples").join(format!("{name}.json"));
        let case: Case = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
        let dir = std::env::temp_dir().join(format!("cfd_strength_{}_{name}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let made = case.run(&dir).unwrap();
        assert!(made.execution_completed && made.capabilities.iter().any(|c| c == "part_strength_v1"));
        assert!(made.files.iter().all(|f| dir.join(f).exists()) && !made.metrics.is_empty());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
