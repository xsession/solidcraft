//! Slender parts of a mechanism: a thin spring bent far in its plane (exact for large turns), a
//! strip wound beyond its yield strength, a stepped shaft between two bearings, and two
//! rounded flanks pressed against each other.
use crate::{core::envelope::Envelope, positive, require, Result, SolverError};
use serde::{Deserialize, Serialize};
use std::{collections::BTreeMap, f64::consts::PI};

// ---------------------------------------------------------------- a spring in its plane

/// A flat spring along a line, stress free as it is given. Its first point sits on a hub that
/// turns about `centre_m`; its last point is held fast. Strain along and across it is allowed
/// for (Reissner's beam in the plane, two-node elements with one inner point).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PlaneSpring {
    pub line_m: Vec<[f64; 2]>,
    /// Across the plane.
    pub width_m: f64,
    pub thickness_m: f64,
    pub youngs_modulus_pa: f64,
    #[serde(default = "poisson")]
    pub poisson_ratio: f64,
    #[serde(default)]
    pub centre_m: [f64; 2],
}

fn poisson() -> f64 {
    0.3
}

/// The spring with its hub turned by `angle_rad`.
#[derive(Clone, Debug, Serialize)]
pub struct SpringState {
    pub angle_rad: f64,
    /// What turns the hub on, about the centre.
    pub torque_nm: f64,
    /// What the hub pushes the spring with, sideways: its bearings carry the opposite.
    pub side_force_n: [f64; 2],
    pub max_stress_pa: f64,
    /// Where that is, as a share of the length from the hub.
    pub max_stress_at: f64,
    /// The least clear space between neighbouring coils; below 0 they touch (the contact itself is not modelled).
    pub least_gap_m: Option<f64>,
    pub iterations: usize,
    #[serde(skip)]
    pub line_m: Vec<[f64; 2]>,
    #[serde(skip)]
    pub stress_pa: Vec<f64>,
}

impl PlaneSpring {
    fn check(&self) -> Result<()> {
        for (v, name) in [(self.width_m, "width"), (self.thickness_m, "thickness"), (self.youngs_modulus_pa, "Young's modulus")] {
            positive(v, name)?;
        }
        require(self.poisson_ratio > -1.0 && self.poisson_ratio < 0.5, "Poisson's ratio must lie in (-1, 0.5)")?;
        require((3..=20_000).contains(&self.line_m.len()), "a spring needs 3 to 20000 points")?;
        require(self.line_m.iter().flatten().chain(&self.centre_m).all(|v| v.is_finite()), "nonfinite point of the spring")?;
        require(self.line_m.windows(2).all(|w| (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1]) > 0.0), "two points of the spring are the same")
    }

    /// The state at each of the angles, in their order, each from the one before.
    pub fn turn(&self, angles: &[f64]) -> Result<Vec<SpringState>> {
        self.check()?;
        require(!angles.is_empty() && angles.len() <= 2000 && angles.iter().all(|a| a.is_finite()), "1 to 2000 angles")?;
        let n = self.line_m.len();
        let area = self.width_m * self.thickness_m;
        let bend = self.youngs_modulus_pa * area * self.thickness_m.powi(2) / 12.0;
        let law = [self.youngs_modulus_pa * area, self.youngs_modulus_pa / (2.0 * (1.0 + self.poisson_ratio)) * area * 5.0 / 6.0];
        // The direction of each piece, without jumps of a whole turn.
        let mut way: Vec<f64> = self.line_m.windows(2).map(|w| (w[1][1] - w[0][1]).atan2(w[1][0] - w[0][0])).collect();
        for k in 1..way.len() {
            way[k] -= ((way[k] - way[k - 1]) / (2.0 * PI)).round() * 2.0 * PI;
        }
        let long: Vec<f64> = self.line_m.windows(2).map(|w| (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1])).collect();
        let whole: f64 = long.iter().sum();
        let mut along = vec![0.0; n];
        for k in 1..n {
            along[k] = along[k - 1] + long[k - 1] / whole;
        }
        let mut q: Vec<[f64; 3]> = self.line_m.iter().map(|p| [p[0], p[1], 0.0]).collect();
        // Piece k: the forces along and across it and its bending moment.
        let inner = |q: &[[f64; 3]], k: usize| {
            let angle = way[k] + (q[k][2] + q[k + 1][2]) / 2.0;
            let (s, c) = angle.sin_cos();
            let d = [q[k + 1][0] - q[k][0], q[k + 1][1] - q[k][1]];
            let strain = [(c * d[0] + s * d[1]) / long[k] - 1.0, (-s * d[0] + c * d[1]) / long[k]];
            (s, c, d, [law[0] * strain[0], law[1] * strain[1], bend * (q[k + 1][2] - q[k][2]) / long[k]])
        };
        let order: Vec<usize> = (0..3 * n).collect();
        let (mut now, mut out) = (0.0, Vec::with_capacity(angles.len()));
        for &goal in angles {
            let steps = ((goal - now).abs() / 0.35).ceil().max(1.0) as usize;
            let from = now;
            let mut iterations = 0;
            for step in 1..=steps {
                let next = from + (goal - from) * step as f64 / steps as f64;
                // Each point goes along with the hub by its share: a good first guess.
                for (k, p) in q.iter_mut().enumerate() {
                    let by = (next - now) * (1.0 - along[k]);
                    let (s, c) = by.sin_cos();
                    let (x, y) = (p[0] - self.centre_m[0], p[1] - self.centre_m[1]);
                    *p = [self.centre_m[0] + c * x - s * y, self.centre_m[1] + s * x + c * y, p[2] + by];
                }
                // Both ends exactly where they belong.
                let (s, c) = next.sin_cos();
                let (x, y) = (self.line_m[0][0] - self.centre_m[0], self.line_m[0][1] - self.centre_m[1]);
                q[0] = [self.centre_m[0] + c * x - s * y, self.centre_m[1] + s * x + c * y, next];
                q[n - 1] = [self.line_m[n - 1][0], self.line_m[n - 1][1], 0.0];
                now = next;
                let mut done = false;
                for _ in 0..60 {
                    iterations += 1;
                    let mut rest = vec![0.0; 3 * n];
                    let mut rows: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); 3 * n];
                    for k in 0..n - 1 {
                        let (s, c, d, [a, v, m]) = inner(&q, k);
                        let l = long[k];
                        // How the three strains follow the six unknowns of the piece.
                        let turned = [(-s * d[0] + c * d[1]) / 2.0, -(c * d[0] + s * d[1]) / 2.0];
                        let b = [[-c, -s, turned[0], c, s, turned[0]], [s, -c, turned[1], -s, c, turned[1]], [0.0, 0.0, -1.0, 0.0, 0.0, 1.0]];
                        for i in 0..6 {
                            rest[3 * k + i] -= b[0][i] * a + b[1][i] * v + b[2][i] * m;
                            for j in 0..6 {
                                let mut t = (b[0][i] * law[0] * b[0][j] + b[1][i] * law[1] * b[1][j] + b[2][i] * bend * b[2][j]) / l;
                                // The forces turn with the piece.
                                let turn = |i: usize, j: usize| {
                                    if j % 3 != 2 {
                                        return 0.0;
                                    }
                                    let sign = if i < 3 { -0.5 } else { 0.5 };
                                    match i % 3 {
                                        0 => sign * (-s * a - c * v),
                                        1 => sign * (c * a - s * v),
                                        _ => 0.0,
                                    }
                                };
                                t += turn(i, j) + turn(j, i);
                                if i % 3 == 2 && j % 3 == 2 {
                                    t += -0.25 * ((c * d[0] + s * d[1]) * a + (-s * d[0] + c * d[1]) * v);
                                }
                                *rows[3 * k + i].entry(3 * k + j).or_insert(0.0) += t;
                            }
                        }
                    }
                    for end in [0, n - 1] {
                        for i in 3 * end..3 * end + 3 {
                            rows[i].clear();
                            rows[i].insert(i, 1.0);
                            rest[i] = 0.0;
                        }
                    }
                    for i in (3..6).chain(3 * n - 6..3 * n - 3) {
                        rows[i].retain(|j, _| (3..3 * n - 3).contains(j));
                    }
                    let dq = Envelope::factor(&rows, &order)?.solve(&rest)?;
                    // Not more than a quarter turn at once.
                    let most = dq.iter().skip(2).step_by(3).fold(0.0f64, |m, v| m.max(v.abs()));
                    let damp = (0.8 / most).min(1.0);
                    for (k, p) in q.iter_mut().enumerate() {
                        for i in 0..3 {
                            p[i] += damp * dq[3 * k + i];
                        }
                    }
                    let moved = dq.iter().enumerate().fold(0.0f64, |m, (i, v)| m.max(if i % 3 == 2 { v.abs() } else { v.abs() / whole }));
                    if moved < 1e-10 {
                        done = true;
                        break;
                    }
                }
                if !done {
                    return Err(SolverError::NumericalFailure(format!("the spring finds no rest at {next:.3} rad")));
                }
            }
            let parts: Vec<[f64; 3]> = (0..n - 1).map(|k| inner(&q, k).3).collect();
            let stress: Vec<f64> = parts.iter().map(|[a, _, m]| a.abs() / area + m.abs() * 6.0 / (self.width_m * self.thickness_m.powi(2))).collect();
            let (at, most) = stress.iter().enumerate().fold((0, 0.0), |m, (k, v)| if *v > m.1 { (k, *v) } else { m });
            let (s, c, d, [a, v, m]) = inner(&q, 0);
            let force = [-(c * a - s * v), -(s * a + c * v)];
            let (x, y) = (q[0][0] - self.centre_m[0], q[0][1] - self.centre_m[1]);
            let bent = -m + ((-s * d[0] + c * d[1]) * a - (c * d[0] + s * d[1]) * v) / 2.0;
            out.push(SpringState {
                angle_rad: goal,
                torque_nm: bent + x * force[1] - y * force[0],
                side_force_n: force,
                max_stress_pa: most,
                max_stress_at: (along[at] + along[at + 1]) / 2.0,
                least_gap_m: gap(&q, &along, whole).map(|g| g - self.thickness_m),
                iterations,
                line_m: q.iter().map(|p| [p[0], p[1]]).collect(),
                stress_pa: stress,
            });
        }
        Ok(out)
    }
}

/// The least distance of a point of the line from a piece of it that is at least half a turn further on.
fn gap(q: &[[f64; 3]], along: &[f64], whole: f64) -> Option<f64> {
    let mut least = f64::INFINITY;
    for (i, p) in q.iter().enumerate() {
        for j in i + 2..q.len() {
            let (a, b) = (q[j - 1], q[j]);
            let d = (b[0] - a[0], b[1] - a[1]);
            let t = (((p[0] - a[0]) * d.0 + (p[1] - a[1]) * d.1) / (d.0 * d.0 + d.1 * d.1)).clamp(0.0, 1.0);
            let far = (a[0] + t * d.0 - p[0]).hypot(a[1] + t * d.1 - p[1]);
            // Round a circle of this size half a turn would be 1.57 times as long.
            if far < least && (along[j - 1] - along[i]) * whole > 3.0 * far {
                least = far;
            }
        }
    }
    least.is_finite().then_some(least)
}

// ---------------------------------------------------------------- a strip wound beyond its strength

/// Bending of a strip, fibre by fibre, through a history of curvatures: elastic up to the yield
/// stress, beyond it with linear (kinematic) hardening. Plane sections stay plane.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StripBending {
    pub width_m: f64,
    pub thickness_m: f64,
    pub youngs_modulus_pa: f64,
    pub yield_stress_pa: f64,
    /// Rise of stress with plastic strain.
    #[serde(default)]
    pub hardening_pa: f64,
    /// The curvatures that it goes through, from straight and stress free.
    pub curvature_per_m: Vec<f64>,
}

#[derive(Clone, Debug, Serialize)]
pub struct StripState {
    pub curvature_per_m: f64,
    pub moment_nm: f64,
    /// At the face that is pulled by a positive curvature.
    pub face_stress_pa: f64,
    pub max_stress_pa: f64,
    /// The curvature at which it would rest if it were let go now (it springs back elastically).
    pub rest_curvature_per_m: f64,
}

const FIBRES: usize = 400;

impl StripBending {
    pub fn run(&self) -> Result<Vec<StripState>> {
        for (v, name) in [(self.width_m, "width"), (self.thickness_m, "thickness"), (self.youngs_modulus_pa, "Young's modulus"), (self.yield_stress_pa, "yield stress")] {
            positive(v, name)?;
        }
        require(self.hardening_pa.is_finite() && self.hardening_pa >= 0.0, "the hardening must not be negative")?;
        require(!self.curvature_per_m.is_empty() && self.curvature_per_m.len() <= 10_000 && self.curvature_per_m.iter().all(|v| v.is_finite()), "1 to 10000 curvatures")?;
        let (e, h, t) = (self.youngs_modulus_pa, self.hardening_pa, self.thickness_m);
        // Plastic strain and back stress of each fibre, and of the two faces.
        let heights: Vec<f64> = (0..FIBRES).map(|k| t * ((k as f64 + 0.5) / FIBRES as f64 - 0.5)).chain([t / 2.0, -t / 2.0]).collect();
        let mut set = vec![0.0f64; heights.len()];
        let stiff = e * self.width_m * t.powi(3) / 12.0;
        let mut out = vec![];
        for &k in &self.curvature_per_m {
            let stress: Vec<f64> = heights
                .iter()
                .zip(&mut set)
                .map(|(z, p)| {
                    let trial = e * (k * z - *p);
                    let over = trial - h * *p;
                    if over.abs() > self.yield_stress_pa {
                        *p += over.signum() * (over.abs() - self.yield_stress_pa) / (e + h);
                    }
                    e * (k * z - *p)
                })
                .collect();
            let slice = self.width_m * t / FIBRES as f64;
            let moment: f64 = heights[..FIBRES].iter().zip(&stress).map(|(z, s)| z * s * slice).sum::<f64>();
            // The fibres' own sum for a straight line is short of b t^3/12 by 1/n^2.
            let exact = 1.0 - 1.0 / (FIBRES * FIBRES) as f64;
            out.push(StripState {
                curvature_per_m: k,
                moment_nm: moment / exact,
                face_stress_pa: stress[FIBRES],
                max_stress_pa: stress.iter().fold(0.0, |m, s| m.max(s.abs())),
                rest_curvature_per_m: k - moment / exact / stiff,
            });
        }
        Ok(out)
    }
}

// ---------------------------------------------------------------- a stepped shaft

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ShaftPart {
    pub length_m: f64,
    pub diameter_m: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ShaftLoad {
    pub at_m: f64,
    /// Across the shaft, along x and y.
    #[serde(default)]
    pub force_n: [f64; 2],
    /// About the shaft.
    #[serde(default)]
    pub torque_nm: f64,
}

/// A round shaft of several diameters in two bearings that hold it sideways and let it tilt.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SteppedShaft {
    pub parts: Vec<ShaftPart>,
    pub bearings_m: [f64; 2],
    pub loads: Vec<ShaftLoad>,
    pub youngs_modulus_pa: f64,
    #[serde(default = "poisson")]
    pub poisson_ratio: f64,
    /// Rounding at each step of the diameter: raises the stress there as Peterson's charts say. 0: not counted.
    #[serde(default)]
    pub fillet_m: f64,
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct ShaftStation {
    pub at_m: f64,
    pub diameter_m: f64,
    pub deflection_m: [f64; 2],
    pub moment_nm: [f64; 2],
    pub torque_nm: f64,
    /// Bending and torsion together, with the notch.
    pub von_mises_pa: f64,
    pub notch: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct ShaftResult {
    pub stations: Vec<ShaftStation>,
    pub bearing_force_n: [[f64; 2]; 2],
}

/// Stress at a shoulder over that of the thin side: (bending, torsion). Fits to Peterson's charts.
pub fn shoulder(thick: f64, thin: f64, fillet: f64) -> (f64, f64) {
    if fillet <= 0.0 || thick <= thin * 1.000_001 {
        return (1.0, 1.0);
    }
    const BEND: [[f64; 3]; 9] = [
        [1.01, 0.919_38, -0.170_32], [1.02, 0.960_48, -0.177_11], [1.05, 0.981_37, -0.196_53], [1.1, 0.951_20, -0.237_57], [1.2, 0.970_98, -0.217_96],
        [1.5, 0.938_36, -0.257_59], [2.0, 0.908_79, -0.285_98], [3.0, 0.893_34, -0.308_60], [6.0, 0.878_68, -0.332_43],
    ];
    const TWIST: [[f64; 3]; 4] = [[1.09, 0.903_37, -0.126_92], [1.2, 0.834_25, -0.216_49], [1.33, 0.848_97, -0.231_61], [2.0, 0.863_31, -0.238_65]];
    let ratio = thick / thin;
    let r = (fillet.min((thick - thin) / 2.0) / thin).clamp(0.002, 0.3);
    let read = |table: &[[f64; 3]]| {
        let value = |q: &[f64; 3]| q[1] * r.powf(q[2]);
        let k = table.iter().position(|q| q[0] >= ratio);
        let v = match k {
            None => table.last().map_or(1.0, value),
            Some(0) => value(&table[0]),
            Some(k) => {
                let (a, b) = (&table[k - 1], &table[k]);
                value(a) + (value(b) - value(a)) * (ratio - a[0]) / (b[0] - a[0])
            }
        };
        v.max(1.0)
    };
    (read(&BEND), read(&TWIST))
}

impl SteppedShaft {
    pub fn run(&self) -> Result<ShaftResult> {
        positive(self.youngs_modulus_pa, "Young's modulus")?;
        require(self.poisson_ratio > -1.0 && self.poisson_ratio < 0.5, "Poisson's ratio must lie in (-1, 0.5)")?;
        require(!self.parts.is_empty() && self.parts.len() <= 200 && self.loads.len() <= 200, "a shaft has 1 to 200 parts and at most 200 loads")?;
        require(self.fillet_m.is_finite() && self.fillet_m >= 0.0, "the fillet must not be negative")?;
        let mut steps = vec![0.0];
        for p in &self.parts {
            positive(p.length_m, "length")?;
            positive(p.diameter_m, "diameter")?;
            steps.push(steps[steps.len() - 1] + p.length_m);
        }
        let long = steps[steps.len() - 1];
        let on = |v: f64| v.is_finite() && (-1e-9 * long..=long * (1.0 + 1e-9)).contains(&v);
        require(self.bearings_m.iter().all(|&b| on(b)) && (self.bearings_m[1] - self.bearings_m[0]).abs() > 1e-6 * long, "the two bearings must stand apart on the shaft")?;
        require(self.loads.iter().all(|l| on(l.at_m) && l.force_n.iter().all(|f| f.is_finite()) && l.torque_nm.is_finite()), "a load lies beside the shaft")?;
        let twist: f64 = self.loads.iter().map(|l| l.torque_nm).sum();
        let most = self.loads.iter().map(|l| l.torque_nm.abs()).fold(0.0, f64::max);
        require(twist.abs() <= 1e-6 * most, "the torques on the shaft must add up to nothing")?;
        // Stations: all steps, bearings and loads, and points between them.
        let mut cuts: Vec<f64> = steps.iter().copied().chain(self.bearings_m).chain(self.loads.iter().map(|l| l.at_m)).map(|v| v.clamp(0.0, long)).collect();
        cuts.sort_by(f64::total_cmp);
        cuts.dedup_by(|a, b| (*a - *b).abs() < 1e-9 * long);
        let mut z = vec![cuts[0]];
        for w in cuts.windows(2) {
            let parts = ((w[1] - w[0]) / long * 60.0).ceil().max(1.0) as usize;
            z.extend((1..=parts).map(|k| w[0] + (w[1] - w[0]) * k as f64 / parts as f64));
        }
        let n = z.len();
        let near = |v: f64| (0..n).min_by(|&a, &b| (z[a] - v).abs().total_cmp(&(z[b] - v).abs())).unwrap_or(0);
        let part = |middle: f64| steps.iter().skip(1).position(|&s| middle <= s).unwrap_or(self.parts.len() - 1);
        let (e, g) = (self.youngs_modulus_pa, self.youngs_modulus_pa / (2.0 * (1.0 + self.poisson_ratio)));
        let mut rows: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); 2 * n];
        let mut pieces = vec![];
        for k in 0..n - 1 {
            let (l, d) = (z[k + 1] - z[k], self.parts[part((z[k] + z[k + 1]) / 2.0)].diameter_m);
            let (ei, shear) = (e * PI * d.powi(4) / 64.0, g * PI * d * d / 4.0 * 0.9);
            let f = 12.0 * ei / (shear * l * l);
            let c = ei / (l.powi(3) * (1.0 + f));
            let m = [
                [12.0 * c, 6.0 * l * c, -12.0 * c, 6.0 * l * c],
                [6.0 * l * c, (4.0 + f) * l * l * c, -6.0 * l * c, (2.0 - f) * l * l * c],
                [-12.0 * c, -6.0 * l * c, 12.0 * c, -6.0 * l * c],
                [6.0 * l * c, (2.0 - f) * l * l * c, -6.0 * l * c, (4.0 + f) * l * l * c],
            ];
            for i in 0..4 {
                for j in 0..4 {
                    *rows[2 * k + i].entry(2 * k + j).or_insert(0.0) += m[i][j];
                }
            }
            pieces.push((m, d));
        }
        let held = self.bearings_m.map(near);
        for h in held {
            for row in &mut rows {
                row.remove(&(2 * h));
            }
            rows[2 * h].clear();
            rows[2 * h].insert(2 * h, 1.0);
        }
        let order: Vec<usize> = (0..2 * n).collect();
        let system = Envelope::factor(&rows, &order)?;
        let (mut deflection, mut moment, mut bearing) = (vec![[0.0; 2]; n], vec![[[0.0; 2]; 2]; n - 1], [[0.0; 2]; 2]);
        for way in 0..2 {
            let mut load = vec![0.0; 2 * n];
            for l in &self.loads {
                load[2 * near(l.at_m)] += l.force_n[way];
            }
            let mut rhs = load.clone();
            for h in held {
                rhs[2 * h] = 0.0;
            }
            let u = system.solve(&rhs)?;
            let mut inner = vec![0.0; 2 * n];
            for (k, (m, _)) in pieces.iter().enumerate() {
                let f: [f64; 4] = std::array::from_fn(|i| (0..4).map(|j| m[i][j] * u[2 * k + j]).sum());
                for i in 0..4 {
                    inner[2 * k + i] += f[i];
                }
                moment[k][0][way] = -f[1];
                moment[k][1][way] = f[3];
            }
            for (b, h) in held.iter().enumerate() {
                bearing[b][way] = inner[2 * h] - load[2 * h];
            }
            for k in 0..n {
                deflection[k][way] = u[2 * k];
            }
        }
        let mut stations = vec![];
        let mut twisted = 0.0;
        for k in 0..n - 1 {
            twisted += self.loads.iter().filter(|l| near(l.at_m) == k).map(|l| l.torque_nm).sum::<f64>();
            let d = pieces[k].1;
            for (side, at) in [(0, k), (1, k + 1)] {
                let other = if side == 0 { k.checked_sub(1).map(|q| pieces[q].1) } else { pieces.get(k + 1).map(|q| q.1) };
                let (kb, kt) = other.map_or((1.0, 1.0), |o| shoulder(o, d, self.fillet_m));
                let m = moment[k][side];
                let (sigma, tau) = (kb * 32.0 * m[0].hypot(m[1]) / (PI * d.powi(3)), kt * 16.0 * twisted.abs() / (PI * d.powi(3)));
                stations.push(ShaftStation { at_m: z[at], diameter_m: d, deflection_m: deflection[at], moment_nm: m, torque_nm: twisted, von_mises_pa: sigma.hypot(3f64.sqrt() * tau), notch: kb });
            }
        }
        Ok(ShaftResult { stations, bearing_force_n: bearing })
    }
}

// ---------------------------------------------------------------- two flanks

/// Two cylinders side by side pressed together (Hertz). A hollow one has a negative radius.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LineContact {
    pub force_n: f64,
    /// Length of the line on which they touch.
    pub length_m: f64,
    pub radius_m: [f64; 2],
    pub youngs_modulus_pa: [f64; 2],
    #[serde(default = "two_poisson")]
    pub poisson_ratio: [f64; 2],
}

fn two_poisson() -> [f64; 2] {
    [0.3; 2]
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct LineContactResult {
    pub peak_pressure_pa: f64,
    /// Half the width of the strip that touches.
    pub half_width_m: f64,
    /// The largest shear stress, which starts a pit, and how deep it lies.
    pub max_shear_pa: f64,
    pub max_shear_depth_m: f64,
}

impl LineContact {
    pub fn run(&self) -> Result<LineContactResult> {
        positive(self.force_n, "force")?;
        positive(self.length_m, "length")?;
        for k in 0..2 {
            positive(self.youngs_modulus_pa[k], "Young's modulus")?;
            require(self.poisson_ratio[k] > -1.0 && self.poisson_ratio[k] <= 0.5, "Poisson's ratio must lie in (-1, 0.5]")?;
            require(self.radius_m[k] != 0.0 && !self.radius_m[k].is_nan(), "a radius must not be 0")?;
        }
        let round = 1.0 / self.radius_m[0] + 1.0 / self.radius_m[1];
        require(round > 0.0, "the hollow flank must be wider than the round one")?;
        let soft: f64 = (0..2).map(|k| (1.0 - self.poisson_ratio[k].powi(2)) / self.youngs_modulus_pa[k]).sum();
        let line = self.force_n / self.length_m;
        let half = (4.0 * line * soft / (PI * round)).sqrt();
        let peak = 2.0 * line / (PI * half);
        // Below the middle the shear is p0 * b * (z - z^2 / sqrt(b^2 + z^2)) / b^2, largest at z = 0.786 b.
        Ok(LineContactResult { peak_pressure_pa: peak, half_width_m: half, max_shear_pa: 0.300_28 * peak, max_shear_depth_m: 0.786_15 * half })
    }
}
