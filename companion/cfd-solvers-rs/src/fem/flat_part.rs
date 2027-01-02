//! Stress in a flat part of any outline. Loads in its plane: quadratic triangles (six nodes) in
//! plane stress. Loads across it: thin-plate triangles (discrete Kirchhoff, nine unknowns,
//! Batoz, Bathe and Ho 1980). Small displacements, linear elastic.
use super::part_mesh::PartMesh;
use crate::{
    core::envelope::{reverse_cuthill_mckee, Envelope},
    require, Result,
};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap};

/// A circle that names a place on the part; with `outside`, everything beyond it.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Region {
    pub at_m: [f64; 2],
    pub radius_m: f64,
    #[serde(default)]
    pub outside: bool,
}

impl Region {
    pub fn holds(&self, p: [f64; 2]) -> bool {
        ((p[0] - self.at_m[0]).hypot(p[1] - self.at_m[1]) <= self.radius_m) != self.outside
    }
    fn check(&self) -> Result<()> {
        require(self.at_m.iter().all(|v| v.is_finite()) && self.radius_m.is_finite() && self.radius_m >= 0.0, "invalid region")
    }
}

/// How a place is held: `fixed` cannot move or tilt; `pinned` cannot move but may tilt, which
/// matters for loads across the part only.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Hold {
    #[default]
    Fixed,
    Pinned,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PartSupport {
    pub region: Region,
    #[serde(default)]
    pub hold: Hold,
}

/// A force spread evenly over the edges of the outline that lie in the region.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PartForce {
    pub region: Region,
    /// Along x and y in the plane, and z across it.
    pub force_n: [f64; 3],
}

/// A ring of another thickness, such as the rim of a wheel.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ThickRing {
    pub at_m: [f64; 2],
    pub inner_m: f64,
    pub outer_m: f64,
    pub thickness_m: f64,
}

#[derive(Clone, Debug)]
pub struct FlatPart<'a> {
    pub mesh: &'a PartMesh,
    pub thickness_m: f64,
    pub rings: &'a [ThickRing],
    pub youngs_modulus_pa: f64,
    pub poisson_ratio: f64,
    pub density_kg_m3: f64,
    pub supports: &'a [PartSupport],
    pub forces: &'a [PartForce],
    /// Every gram of the part is pressed this way (the part held in a frame that is accelerated the other way).
    pub acceleration_m_s2: [f64; 3],
    /// It turns about this point so fast.
    pub spin_rad_s: f64,
    pub spin_centre_m: [f64; 2],
}

/// Values at the corners of the triangles.
#[derive(Clone, Debug, Serialize)]
pub struct FlatPartResult {
    pub displacement_m: Vec<[f64; 3]>,
    pub von_mises_pa: Vec<f64>,
    /// The largest pull (tension), 0 where there is none.
    pub tension_pa: Vec<f64>,
    /// What the supports give back: the sum of all loads, with its sign turned.
    pub reaction_n: [f64; 3],
    pub unknowns: usize,
}

struct Triangle {
    area: f64,
    /// Slopes of the three area coordinates.
    g: [[f64; 2]; 3],
    thick: f64,
}

fn von_mises(s: [f64; 3]) -> f64 {
    (s[0] * s[0] - s[0] * s[1] + s[1] * s[1] + 3.0 * s[2] * s[2]).sqrt()
}

fn tension(s: [f64; 3]) -> f64 {
    ((s[0] + s[1]) / 2.0 + ((s[0] - s[1]) / 2.0).hypot(s[2])).max(0.0)
}

impl FlatPart<'_> {
    fn check(&self) -> Result<()> {
        for (v, name) in [(self.thickness_m, "the thickness"), (self.youngs_modulus_pa, "Young's modulus")] {
            require(v.is_finite() && v > 0.0, format!("{name} must be positive"))?;
        }
        require(self.poisson_ratio > -1.0 && self.poisson_ratio < 0.5, "Poisson's ratio must lie in (-1, 0.5)")?;
        require(self.density_kg_m3.is_finite() && self.density_kg_m3 >= 0.0, "the density must not be negative")?;
        require(self.acceleration_m_s2.iter().chain(&self.spin_centre_m).all(|v| v.is_finite()) && self.spin_rad_s.is_finite(), "nonfinite load")?;
        require(!self.supports.is_empty(), "the part needs a support")?;
        for r in self.supports.iter().map(|s| s.region).chain(self.forces.iter().map(|f| f.region)) {
            r.check()?;
        }
        require(self.forces.iter().all(|f| f.force_n.iter().all(|v| v.is_finite())), "nonfinite force")?;
        require(self.rings.iter().all(|r| r.thickness_m.is_finite() && r.thickness_m > 0.0 && r.inner_m >= 0.0 && r.outer_m > r.inner_m), "invalid ring")
    }

    fn triangles(&self) -> Result<Vec<Triangle>> {
        let p = &self.mesh.points;
        self.mesh
            .triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|v| p[v]);
                let twice = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]);
                require(twice > 0.0, "degenerate triangle")?;
                let g = [[b[1] - c[1], c[0] - b[0]], [c[1] - a[1], a[0] - c[0]], [a[1] - b[1], b[0] - a[0]]].map(|q| q.map(|v| v / twice));
                let m = [(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0];
                let ring = self.rings.iter().rev().find(|r| (r.inner_m..=r.outer_m).contains(&(m[0] - r.at_m[0]).hypot(m[1] - r.at_m[1])));
                Ok(Triangle { area: twice / 2.0, g, thick: ring.map_or(self.thickness_m, |r| r.thickness_m) })
            })
            .collect()
    }

    fn law(&self) -> [[f64; 3]; 3] {
        let (e, nu) = (self.youngs_modulus_pa, self.poisson_ratio);
        let c = e / (1.0 - nu * nu);
        [[c, c * nu, 0.0], [c * nu, c, 0.0], [0.0, 0.0, c * (1.0 - nu) / 2.0]]
    }

    /// The outline's edges in a region, each with its length.
    fn edges(&self, r: &Region) -> Result<(Vec<([usize; 2], f64)>, f64)> {
        let p = &self.mesh.points;
        let found: Vec<_> = self
            .mesh
            .boundary
            .iter()
            .filter(|e| r.holds([(p[e[0]][0] + p[e[1]][0]) / 2.0, (p[e[0]][1] + p[e[1]][1]) / 2.0]))
            .map(|&e| (e, (p[e[0]][0] - p[e[1]][0]).hypot(p[e[0]][1] - p[e[1]][1])))
            .collect();
        require(!found.is_empty(), format!("no edge of the part lies within {:.3e} m of ({:.3e}, {:.3e}) m, where a force acts", r.radius_m, r.at_m[0], r.at_m[1]))?;
        let whole = found.iter().map(|q| q.1).sum();
        Ok((found, whole))
    }

    pub fn solve(&self) -> Result<FlatPartResult> {
        self.check()?;
        let n = self.mesh.points.len();
        let mut made = FlatPartResult { displacement_m: vec![[0.0; 3]; n], von_mises_pa: vec![0.0; n], tension_pa: vec![0.0; n], reaction_n: [0.0; 3], unknowns: 0 };
        let flat = self.forces.iter().any(|f| f.force_n[0] != 0.0 || f.force_n[1] != 0.0) || self.density_kg_m3 > 0.0 && (self.spin_rad_s != 0.0 || self.acceleration_m_s2[0] != 0.0 || self.acceleration_m_s2[1] != 0.0);
        let across = self.forces.iter().any(|f| f.force_n[2] != 0.0) || self.density_kg_m3 > 0.0 && self.acceleration_m_s2[2] != 0.0;
        require(flat || across, "the part needs a load")?;
        let shape = self.triangles()?;
        // The stress from each way of loading: per triangle and corner.
        let mut plane = vec![[[0.0; 3]; 3]; shape.len()];
        let mut bent = plane.clone();
        if flat {
            self.in_plane(&shape, &mut made, &mut plane)?;
        }
        if across {
            self.bend(&shape, &mut made, &mut bent)?;
        }
        // The mean over the triangles round each corner, apart for each thickness; the larger of the two faces.
        let mut sums: HashMap<(usize, u64), (f64, [[f64; 3]; 2])> = HashMap::new();
        for (k, t) in self.mesh.triangles.iter().enumerate() {
            for c in 0..3 {
                let s = sums.entry((t[c], shape[k].thick.to_bits())).or_default();
                s.0 += shape[k].area;
                for i in 0..3 {
                    s.1[0][i] += shape[k].area * (plane[k][c][i] + bent[k][c][i]);
                    s.1[1][i] += shape[k].area * (plane[k][c][i] - bent[k][c][i]);
                }
            }
        }
        for ((v, _), (w, faces)) in sums {
            for f in faces {
                let s = f.map(|q| q / w);
                made.von_mises_pa[v] = made.von_mises_pa[v].max(von_mises(s));
                made.tension_pa[v] = made.tension_pa[v].max(tension(s));
            }
        }
        Ok(made)
    }

    fn in_plane(&self, shape: &[Triangle], made: &mut FlatPartResult, stress: &mut [[[f64; 3]; 3]]) -> Result<()> {
        let n = self.mesh.points.len();
        let mut middles: HashMap<(usize, usize), usize> = HashMap::new();
        let mut nodes = self.mesh.points.clone();
        let mut six = Vec::with_capacity(shape.len());
        for t in &self.mesh.triangles {
            let mut q = [t[0], t[1], t[2], 0, 0, 0];
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                q[3 + k] = *middles.entry((a.min(b), a.max(b))).or_insert_with(|| {
                    nodes.push([(nodes[a][0] + nodes[b][0]) / 2.0, (nodes[a][1] + nodes[b][1]) / 2.0]);
                    nodes.len() - 1
                });
            }
            six.push(q);
        }
        let whole = nodes.len();
        let mut held = vec![false; whole];
        for e in &self.mesh.boundary {
            for v in [e[0], e[1], middles[&(e[0].min(e[1]), e[0].max(e[1]))]] {
                held[v] |= self.supports.iter().any(|s| s.region.holds(nodes[v]));
            }
        }
        require(held.iter().filter(|v| **v).count() >= 2, "a support holds no edge of the part")?;
        let mut load = vec![[0.0; 2]; whole];
        for f in self.forces.iter().filter(|f| f.force_n[0] != 0.0 || f.force_n[1] != 0.0) {
            let (edges, long) = self.edges(&f.region)?;
            for (e, l) in edges {
                for (v, w) in [(e[0], 1.0 / 6.0), (e[1], 1.0 / 6.0), (middles[&(e[0].min(e[1]), e[0].max(e[1]))], 2.0 / 3.0)] {
                    for k in 0..2 {
                        load[v][k] += f.force_n[k] * w * l / long;
                    }
                }
            }
        }
        let law = self.law();
        // B at area coordinates l: strain xx, yy, xy of the 12 unknowns.
        let strain = |t: &Triangle, l: [f64; 3]| {
            let mut b = [[0.0; 12]; 3];
            for k in 0..6 {
                let d: [f64; 2] = std::array::from_fn(|i| {
                    if k < 3 {
                        (4.0 * l[k] - 1.0) * t.g[k][i]
                    } else {
                        let (p, q) = (k - 3, (k - 2) % 3);
                        4.0 * (l[p] * t.g[q][i] + l[q] * t.g[p][i])
                    }
                });
                b[0][2 * k] = d[0];
                b[1][2 * k + 1] = d[1];
                b[2][2 * k] = d[1];
                b[2][2 * k + 1] = d[0];
            }
            b
        };
        const GAUSS: [[f64; 3]; 3] = [[2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0], [1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0], [1.0 / 6.0, 1.0 / 6.0, 2.0 / 3.0]];
        let mut links = vec![vec![]; whole];
        let mut rows = vec![BTreeMap::new(); 2 * whole];
        for (t, q) in shape.iter().zip(&six) {
            for &a in q {
                links[a].extend(q.iter().copied().filter(|&b| b != a));
            }
            let mut k = [[0.0; 12]; 12];
            for l in GAUSS {
                let (b, w) = (strain(t, l), t.area * t.thick / 3.0);
                for i in 0..12 {
                    let s: [f64; 3] = std::array::from_fn(|r| (0..3).map(|c| law[r][c] * b[c][i]).sum());
                    for j in 0..12 {
                        k[i][j] += w * (s[0] * b[0][j] + s[1] * b[1][j] + s[2] * b[2][j]);
                    }
                }
                let (mut x, heavy) = ([0.0; 2], w * self.density_kg_m3);
                let shapes: [f64; 6] = std::array::from_fn(|m| if m < 3 { l[m] * (2.0 * l[m] - 1.0) } else { 4.0 * l[m - 3] * l[(m - 2) % 3] });
                for (m, v) in shapes.iter().enumerate() {
                    x[0] += v * nodes[q[m]][0];
                    x[1] += v * nodes[q[m]][1];
                }
                for (m, v) in shapes.iter().enumerate() {
                    for i in 0..2 {
                        load[q[m]][i] += v * heavy * (self.acceleration_m_s2[i] + self.spin_rad_s.powi(2) * (x[i] - self.spin_centre_m[i]));
                    }
                }
            }
            for i in 0..12 {
                for j in 0..12 {
                    let (a, b) = (q[i / 2], q[j / 2]);
                    if !held[a] && !held[b] {
                        *rows[2 * a + i % 2].entry(2 * b + j % 2).or_insert(0.0) += k[i][j];
                    }
                }
            }
        }
        for v in (0..whole).filter(|v| held[*v]) {
            for i in 0..2 {
                rows[2 * v + i].insert(2 * v + i, 1.0);
            }
        }
        let order: Vec<usize> = reverse_cuthill_mckee(whole, &links).into_iter().flat_map(|v| [2 * v, 2 * v + 1]).collect();
        let rhs: Vec<f64> = load.iter().zip(&held).flat_map(|(f, h)| if *h { [0.0; 2] } else { *f }).collect();
        let u = Envelope::factor(&rows, &order)?.solve(&rhs)?;
        made.unknowns += 2 * held.iter().filter(|h| !**h).count();
        for k in 0..2 {
            made.reaction_n[k] = -load.iter().map(|f| f[k]).sum::<f64>();
        }
        for v in 0..n {
            made.displacement_m[v][0] = u[2 * v];
            made.displacement_m[v][1] = u[2 * v + 1];
        }
        for (k, (t, q)) in shape.iter().zip(&six).enumerate() {
            // The stress is best at the three inner points; from there straight on to the corners.
            let inner = GAUSS.map(|l| {
                let b = strain(t, l);
                let e: [f64; 3] = std::array::from_fn(|r| (0..12).map(|i| b[r][i] * u[2 * q[i / 2] + i % 2]).sum());
                let s: [f64; 3] = std::array::from_fn(|r| (0..3).map(|c| law[r][c] * e[c]).sum());
                s
            });
            for c in 0..3 {
                for i in 0..3 {
                    stress[k][c][i] = (5.0 * inner[c][i] - inner[(c + 1) % 3][i] - inner[(c + 2) % 3][i]) / 3.0;
                }
            }
        }
        Ok(())
    }

    fn bend(&self, shape: &[Triangle], made: &mut FlatPartResult, stress: &mut [[[f64; 3]; 3]]) -> Result<()> {
        let (n, p) = (self.mesh.points.len(), &self.mesh.points);
        // Unknowns of a corner: w, dw/dy, -dw/dx.
        let mut held = vec![[false; 3]; n];
        for &v in self.mesh.boundary.iter().flatten() {
            for s in self.supports.iter().filter(|s| s.region.holds(p[v])) {
                held[v][0] = true;
                if s.hold == Hold::Fixed {
                    held[v] = [true; 3];
                }
            }
        }
        require(held.iter().any(|h| h[0]), "a support holds no edge of the part")?;
        let mut load = vec![0.0; 3 * n];
        for f in self.forces.iter().filter(|f| f.force_n[2] != 0.0) {
            let (edges, long) = self.edges(&f.region)?;
            for (e, l) in edges {
                for v in e {
                    load[3 * v] += f.force_n[2] * l / long / 2.0;
                }
            }
        }
        let law = self.law();
        let mut links = vec![vec![]; n];
        let mut rows = vec![BTreeMap::new(); 3 * n];
        for (t, q) in shape.iter().zip(&self.mesh.triangles) {
            for &a in q {
                links[a].extend(q.iter().copied().filter(|&b| b != a));
                load[3 * a] += self.density_kg_m3 * t.area * t.thick * self.acceleration_m_s2[2] / 3.0;
            }
            let mut k = [[0.0; 9]; 9];
            for l in [[0.5, 0.0], [0.5, 0.5], [0.0, 0.5]] {
                let b = curvature(q.map(|v| p[v]), l);
                let w = t.area / 3.0 * t.thick.powi(3) / 12.0;
                for i in 0..9 {
                    let s: [f64; 3] = std::array::from_fn(|r| (0..3).map(|c| law[r][c] * b[c][i]).sum());
                    for j in 0..9 {
                        k[i][j] += w * (s[0] * b[0][j] + s[1] * b[1][j] + s[2] * b[2][j]);
                    }
                }
            }
            for i in 0..9 {
                for j in 0..9 {
                    let (a, b) = (q[i / 3], q[j / 3]);
                    if !held[a][i % 3] && !held[b][j % 3] {
                        *rows[3 * a + i % 3].entry(3 * b + j % 3).or_insert(0.0) += k[i][j];
                    }
                }
            }
        }
        made.reaction_n[2] = -load.iter().step_by(3).sum::<f64>();
        for v in 0..n {
            for i in 0..3 {
                if held[v][i] {
                    rows[3 * v + i].insert(3 * v + i, 1.0);
                    load[3 * v + i] = 0.0;
                }
            }
        }
        let order: Vec<usize> = reverse_cuthill_mckee(n, &links).into_iter().flat_map(|v| [3 * v, 3 * v + 1, 3 * v + 2]).collect();
        let u = Envelope::factor(&rows, &order)?.solve(&load)?;
        made.unknowns += held.iter().flatten().filter(|h| !**h).count();
        for v in 0..n {
            made.displacement_m[v][2] = u[3 * v];
        }
        for (k, (t, q)) in shape.iter().zip(&self.mesh.triangles).enumerate() {
            for (c, l) in [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]].into_iter().enumerate() {
                let b = curvature(q.map(|v| p[v]), l);
                let e: [f64; 3] = std::array::from_fn(|r| (0..9).map(|i| b[r][i] * u[3 * q[i / 3] + i % 3]).sum());
                stress[k][c] = std::array::from_fn(|r| t.thick / 2.0 * (0..3).map(|i| law[r][i] * e[i]).sum::<f64>());
            }
        }
        Ok(())
    }
}

/// Bending of the discrete Kirchhoff triangle at (xi, eta): how fast the normal's tilts change along x and y, for the nine unknowns.
fn curvature(c: [[f64; 2]; 3], at: [f64; 2]) -> [[f64; 9]; 3] {
    let side = |i: usize, j: usize| {
        let (x, y) = (c[i][0] - c[j][0], c[i][1] - c[j][1]);
        let l = x * x + y * y;
        (-6.0 * x / l, 3.0 * x * y / l, -6.0 * y / l, 3.0 * y * y / l)
    };
    let ((p4, q4, t4, r4), (p5, q5, t5, r5), (p6, q6, t6, r6)) = (side(1, 2), side(2, 0), side(0, 1));
    let (x31, y31, x12, y12) = (c[2][0] - c[0][0], c[2][1] - c[0][1], c[0][0] - c[1][0], c[0][1] - c[1][1]);
    let twice = x31 * y12 - x12 * y31;
    let (k, e) = (at[0], at[1]);
    let (a, b) = (1.0 - 2.0 * k, 1.0 - 2.0 * e);
    let hx_k = [
        p6 * a + (p5 - p6) * e, q6 * a - (q5 + q6) * e, -4.0 + 6.0 * (k + e) + r6 * a - e * (r5 + r6),
        -p6 * a + e * (p4 + p6), q6 * a - e * (q6 - q4), -2.0 + 6.0 * k + r6 * a + e * (r4 - r6),
        -e * (p5 + p4), e * (q4 - q5), -e * (r5 - r4),
    ];
    let hy_k = [
        t6 * a + e * (t5 - t6), 1.0 + r6 * a - e * (r5 + r6), -q6 * a + e * (q5 + q6),
        -t6 * a + e * (t4 + t6), -1.0 + r6 * a + e * (r4 - r6), -q6 * a - e * (q4 - q6),
        -e * (t4 + t5), e * (r4 - r5), -e * (q4 - q5),
    ];
    let hx_e = [
        -p5 * b - k * (p6 - p5), q5 * b - k * (q5 + q6), -4.0 + 6.0 * (k + e) + r5 * b - k * (r5 + r6),
        k * (p4 + p6), k * (q4 - q6), -k * (r6 - r4),
        p5 * b - k * (p4 + p5), q5 * b + k * (q4 - q5), -2.0 + 6.0 * e + r5 * b + k * (r4 - r5),
    ];
    let hy_e = [
        -t5 * b - k * (t6 - t5), 1.0 + r5 * b - k * (r5 + r6), -q5 * b + k * (q5 + q6),
        k * (t4 + t6), k * (r4 - r6), -k * (q4 - q6),
        t5 * b - k * (t4 + t5), -1.0 + r5 * b + k * (r4 - r5), -q5 * b - k * (q4 - q5),
    ];
    let mut out = [[0.0; 9]; 3];
    for i in 0..9 {
        out[0][i] = (y31 * hx_k[i] + y12 * hx_e[i]) / twice;
        out[1][i] = (-x31 * hy_k[i] - x12 * hy_e[i]) / twice;
        out[2][i] = (-x31 * hx_k[i] - x12 * hx_e[i] + y31 * hy_k[i] + y12 * hy_e[i]) / twice;
    }
    out
}
