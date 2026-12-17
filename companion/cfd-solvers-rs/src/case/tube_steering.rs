//! Electromagnets beside an X-ray tube that move the electron beam, and with it the focal spot and
//! the X-ray beam (`xray_tube_steering_v1`).
//!
//! The coils' field is that of their turns (circular loops, by complete elliptic integrals) and of
//! their iron cores, each cut into slices magnetised along the axis by all coils and cores
//! together, up to saturation. Electrons leave the cathode at rest, are pulled to the target by
//! the tube's voltage over `accelerating_m` and coast the rest of the way; the magnetic force
//! bends them, relativistically. Where they strike the anode is the focal spot.
//!
//! X-rays leave the focal spot every way, so a magnet does not turn the X-ray beam itself: the
//! beam that is used runs from the spot through a fixed aperture (the tube's window or a
//! collimator), and moves opposite to the spot behind it. Each current of a sweep gives the spot,
//! that beam's direction and where it lands on a detector; with the wire's size also the coil's
//! resistance, power and the voltage to change the current in a given time.
//!
//! Left out: the focusing cup (the beam is taken as focused to `focal_spot_m` already), the
//! electrons' mutual repulsion, a yoke that closes the magnet's circuit, magnetic parts of the
//! tube, and eddy currents in its metal, which weaken a quickly changing field.
use super::RunManifest;
use crate::{require, Result};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::{f64::consts::PI, path::Path};

type V = [f64; 3];

pub const MAX_COILS: usize = 8;
pub const MAX_STEPS: usize = 201;
pub const MAX_ELECTRONS: usize = 5_000;
const MU0: f64 = 1.256_637_062e-6;
/// Electron rest energy, eV, and m c / e, T·m.
const REST_EV: f64 = 510_998.95;
const MC_OVER_E: f64 = 1.704_509e-3;
/// Copper at 20 °C, Ω·m.
const COPPER: f64 = 1.724e-8;
/// Loops a winding is taken as, across and along.
const ACROSS: usize = 4;
const ALONG: usize = 8;
/// Slices of a core, and loops each is taken as.
const SLICES: usize = 40;
const RINGS: usize = 3;

fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn mul(a: V, s: f64) -> V {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn length(a: V) -> f64 {
    dot(a, a).sqrt()
}
fn unit(a: V) -> Option<V> {
    let l = length(a);
    (l.is_finite() && l > 1e-300).then(|| mul(a, 1.0 / l))
}
fn finite(a: &V) -> bool {
    a.iter().all(|v| v.is_finite() && v.abs() < 1e6)
}
fn above(v: f64, high: f64) -> bool {
    v.is_finite() && v > 0.0 && v <= high
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Tube {
    pub tube_kvp: f64,
    /// The middle of the filament, and where the undeflected beam strikes the anode.
    pub cathode_m: V,
    pub target_m: V,
    /// Out of the anode's face (need not be a unit vector).
    pub anode_normal: V,
    /// The length from the cathode over which the voltage falls, evenly; the electrons coast the
    /// rest. Absent: all the way to the anode.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub accelerating_m: Option<f64>,
    /// The beam's cross-section at the anode without a magnet: width (along the face, square to
    /// the beam) and length.
    #[serde(default = "spot")]
    pub focal_spot_m: [f64; 2],
    /// The tube's current, for the power on the spot.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tube_ma: Option<f64>,
}

fn spot() -> [f64; 2] {
    [0.001, 0.001]
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Core {
    pub radius_m: f64,
    /// Centred in the coil.
    pub length_m: f64,
    #[serde(default = "permeability")]
    pub relative_permeability: f64,
    /// The flux density its material cannot pass, T (ferrite 0.4, electrical steel 2).
    #[serde(default = "saturation")]
    pub saturation_t: f64,
}

fn permeability() -> f64 {
    2000.0
}
fn saturation() -> f64 {
    2.0
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Coil {
    pub name: String,
    pub center_m: V,
    /// The field points this way inside the coil for a current above 0.
    pub axis: V,
    pub turns: f64,
    pub inner_radius_m: f64,
    pub outer_radius_m: f64,
    pub length_m: f64,
    pub current_a: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub core: Option<Core>,
    /// The copper's diameter, for the resistance.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wire_diameter_m: Option<f64>,
}

/// Runs the currents from `from` to `to` in `steps` values.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Sweep {
    /// The coil whose current is swept, A. Absent: all coils' currents are multiplied by the
    /// values instead.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coil: Option<String>,
    pub from: f64,
    pub to: f64,
    pub steps: usize,
}

/// A rectangle: what the X-ray beam passes, or where it lands.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Window {
    pub center_m: V,
    /// Towards the focal spot.
    pub normal: V,
    /// Its height direction; its width runs along `up × normal`.
    pub up: V,
    pub width_m: f64,
    pub height_m: f64,
}

struct Frame {
    center: V,
    normal: V,
    across: V,
    up: V,
}

impl Window {
    fn check(&self, what: &str) -> Result<()> {
        require(finite(&self.center_m) && finite(&self.normal) && finite(&self.up), format!("{what}: finite numbers"))?;
        require(unit(cross(self.up, self.normal)).is_some(), format!("{what}: a normal, and an up that is not along it"))?;
        require(above(self.width_m, 100.0) && above(self.height_m, 100.0), format!("{what}: a size above 0 and at most 100 m"))
    }
    fn frame(&self) -> Frame {
        let normal = unit(self.normal).unwrap_or([0.0, 0.0, 1.0]);
        let up = unit(sub(self.up, mul(normal, dot(self.up, normal)))).unwrap_or([0.0, 1.0, 0.0]);
        Frame { center: self.center_m, normal, across: cross(up, normal), up }
    }
}

impl Frame {
    /// Where the line from `from` through `via` meets the plane, across and up.
    fn meets(&self, from: V, via: V) -> Option<[f64; 2]> {
        let dir = sub(via, from);
        let d = dot(dir, self.normal);
        let t = dot(sub(self.center, from), self.normal) / d;
        (d < 0.0 && t.is_finite() && t > 0.0).then(|| {
            let local = sub(add(from, mul(dir, t)), self.center);
            [dot(local, self.across), dot(local, self.up)]
        })
    }
}

fn electrons() -> usize {
    200
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TubeSteeringCase {
    pub tube: Tube,
    pub coils: Vec<Coil>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sweep: Option<Sweep>,
    /// The opening the used X-rays pass.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aperture: Option<Window>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub detector: Option<Window>,
    /// An even field everywhere, T: the earth's, or another machine's.
    #[serde(default)]
    pub background_field_t: V,
    /// The time to go from one end of the sweep to the other, or from 0 to the given current.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub switch_ms: Option<f64>,
    #[serde(default = "electrons")]
    pub electrons: usize,
}

// ---------------------------------------------------------------- the field of a loop

/// Complete elliptic integrals K and E for the parameter m = k², by the arithmetic-geometric mean.
fn elliptic(m: f64) -> (f64, f64) {
    let (mut a, mut g, mut c2, mut sum, mut power) = (1.0f64, (1.0 - m).max(1e-300).sqrt(), m, 0.5 * m, 0.5);
    while c2.abs() > 1e-17 && power < 1e6 {
        let next = 0.5 * (a + g);
        let c = 0.5 * (a - g);
        g = (a * g).sqrt();
        a = next;
        c2 = c * c;
        power *= 2.0;
        sum += power * c2;
    }
    let k = PI / (2.0 * a);
    (k, k * (1.0 - sum))
}

/// A circular current, A, about a unit axis.
#[derive(Clone, Copy)]
struct Loop {
    center: V,
    axis: V,
    radius: f64,
    current: f64,
}

impl Loop {
    fn field(&self, p: V) -> V {
        let d = sub(p, self.center);
        let z = dot(d, self.axis);
        let radial = sub(d, mul(self.axis, z));
        let (a, rho) = (self.radius, length(radial));
        if rho < 1e-5 * a {
            let r2 = a * a + z * z;
            let bz = MU0 * self.current * a * a / (2.0 * r2 * r2.sqrt());
            return add(mul(self.axis, bz), mul(radial, 1.5 * bz * z / r2));
        }
        let (far, near) = ((a + rho).powi(2) + z * z, (a - rho).powi(2) + z * z);
        // On the wire itself the field has no end; a thousandth of the radius away stands for it.
        let near = near.max(1e-6 * a * a);
        let (k, e) = elliptic(4.0 * a * rho / far);
        let scale = MU0 * self.current / (2.0 * PI * far.sqrt());
        let bz = scale * (k + (a * a - rho * rho - z * z) / near * e);
        let br = scale * z / rho * (-k + (a * a + rho * rho + z * z) / near * e);
        add(mul(self.axis, bz), mul(radial, br / rho))
    }
}

/// Flux through one loop per ampere in another on the same axis, `z` apart, H.
fn mutual(a: f64, b: f64, z: f64) -> f64 {
    let m = 4.0 * a * b / ((a + b).powi(2) + z * z);
    let (k, e) = elliptic(m);
    MU0 * (a * b).sqrt() * ((2.0 / m.sqrt() - m.sqrt()) * k - 2.0 / m.sqrt() * e)
}

impl Coil {
    fn axis(&self) -> V {
        unit(self.axis).unwrap_or([0.0, 0.0, 1.0])
    }
    /// Radius, place along the axis and turns of the winding's loops.
    fn winding(&self, across: usize, along: usize) -> Vec<(f64, f64)> {
        let (dr, dz) = ((self.outer_radius_m - self.inner_radius_m) / across as f64, self.length_m / along as f64);
        (0..across * along)
            .map(|i| (self.inner_radius_m + ((i % across) as f64 + 0.5) * dr, ((i / across) as f64 + 0.5) * dz - 0.5 * self.length_m))
            .collect()
    }
    fn loops(&self, current: f64) -> Vec<Loop> {
        let axis = self.axis();
        let share = self.turns * current / (ACROSS * ALONG) as f64;
        self.winding(ACROSS, ALONG)
            .into_iter()
            .map(|(radius, z)| Loop { center: add(self.center_m, mul(axis, z)), axis, radius, current: share })
            .collect()
    }
    fn mean_radius(&self) -> f64 {
        0.5 * (self.inner_radius_m + self.outer_radius_m)
    }
    /// The inductance of the winding in air, H.
    fn air_inductance(&self) -> f64 {
        let (across, along) = (8, 16);
        let w = self.winding(across, along);
        // A loop's own part: its cross-section acts as a ring of this thickness (Grover).
        let thick = 0.2235 * ((self.outer_radius_m - self.inner_radius_m) / across as f64 + self.length_m / along as f64);
        let mut sum = 0.0;
        for (i, (a, z)) in w.iter().enumerate() {
            for (j, (b, y)) in w.iter().enumerate() {
                sum += if i == j { MU0 * a * ((8.0 * a / thick).ln() - 2.0) } else { mutual(*a, *b, z - y) };
            }
        }
        sum * (self.turns / w.len() as f64).powi(2)
    }
}

// ---------------------------------------------------------------- the cores

/// One slice of a core.
struct Slice {
    coil: usize,
    center: V,
    axis: V,
    radius: f64,
    thick: f64,
    susceptibility: f64,
    /// The magnetisation it cannot pass, A/m.
    most: f64,
}

impl Slice {
    /// Its field for a magnetisation, A/m: that of a current around its side.
    fn loops(&self, magnetisation: f64) -> impl Iterator<Item = Loop> + '_ {
        let step = self.thick / RINGS as f64;
        (0..RINGS).map(move |i| Loop {
            center: add(self.center, mul(self.axis, (i as f64 + 0.5) * step - 0.5 * self.thick)),
            axis: self.axis,
            radius: self.radius,
            current: magnetisation * step,
        })
    }
}

/// Solves `a x = b` by elimination with pivoting.
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for i in 0..n {
        let p = (i..n).max_by(|x, y| a[*x][i].abs().total_cmp(&a[*y][i].abs()))?;
        if a[p][i].abs() < 1e-300 {
            return None;
        }
        a.swap(i, p);
        b.swap(i, p);
        let pivot = a[i].clone();
        for r in i + 1..n {
            let f = a[r][i] / pivot[i];
            if f != 0.0 {
                a[r].iter_mut().zip(&pivot).skip(i).for_each(|(x, y)| *x -= f * y);
                b[r] -= f * b[i];
            }
        }
    }
    for i in (0..n).rev() {
        let sum: f64 = (i + 1..n).map(|j| a[i][j] * b[j]).sum();
        b[i] = (b[i] - sum) / a[i][i];
    }
    b.iter().all(|v| v.is_finite()).then_some(b)
}

struct Magnets<'a> {
    coils: &'a [Coil],
    background: V,
    slices: Vec<Slice>,
    /// The field along slice i's axis per unit magnetisation of slice j, as H.
    coupling: Vec<Vec<f64>>,
}

impl<'a> Magnets<'a> {
    fn new(coils: &'a [Coil], background: V) -> Self {
        let mut slices = Vec::new();
        for (n, coil) in coils.iter().enumerate() {
            let Some(core) = &coil.core else { continue };
            let (axis, thick) = (coil.axis(), core.length_m / SLICES as f64);
            for i in 0..SLICES {
                slices.push(Slice {
                    coil: n,
                    center: add(coil.center_m, mul(axis, (i as f64 + 0.5) * thick - 0.5 * core.length_m)),
                    axis,
                    radius: core.radius_m,
                    thick,
                    susceptibility: core.relative_permeability - 1.0,
                    most: core.saturation_t / MU0,
                });
            }
        }
        let coupling = slices
            .iter()
            .enumerate()
            .map(|(i, at)| {
                slices
                    .iter()
                    .enumerate()
                    .map(|(j, of)| {
                        if at.coil == of.coil {
                            // On the axis of an even magnet: the poles on its two ends.
                            let z = dot(sub(at.center, of.center), of.axis);
                            let end = |z: f64| z / (z * z + of.radius * of.radius).sqrt();
                            0.5 * (end(z + 0.5 * of.thick) - end(z - 0.5 * of.thick)) - if i == j { 1.0 } else { 0.0 }
                        } else {
                            of.loops(1.0).map(|l| dot(l.field(at.center), at.axis)).sum::<f64>() / MU0
                        }
                    })
                    .collect()
            })
            .collect();
        Magnets { coils, background, slices, coupling }
    }

    /// The slices' magnetisation in the coils' field, A/m; `saturating` or in proportion to it.
    fn magnetise(&self, loops: &[Loop], background: V, saturating: bool) -> Result<Vec<f64>> {
        let n = self.slices.len();
        if n == 0 {
            return Ok(Vec::new());
        }
        let outer: Vec<f64> =
            self.slices.iter().map(|s| dot(loops.iter().fold(background, |b, l| add(b, l.field(s.center))), s.axis) / MU0).collect();
        let chi = |s: &Slice| s.susceptibility.max(1e-12);
        let unsettled = || crate::SolverError::InvalidInput("the cores' magnetisation did not settle: lower the current or the permeability".into());
        // H = M / (χ (1 - |M| / most)) is the same saturation curve as M = χ H / (1 + χ |H| / most),
        // and against H from outside and from all slices it has one solution, which Newton's steps
        // reach when none takes a slice past its saturation.
        let held = |s: &Slice, m: f64| m / (chi(s) * (1.0 - m.abs() / s.most));
        let left = |m: &[f64]| -> Vec<f64> {
            let from_slices = |i: usize| self.coupling[i].iter().zip(m).map(|(c, m)| c * m).sum::<f64>();
            self.slices.iter().enumerate().map(|(i, s)| outer[i] + from_slices(i) - held(s, m[i])).collect()
        };
        let step = |m: &[f64], b: Vec<f64>| {
            let own = |i: usize| 1.0 / (chi(&self.slices[i]) * (1.0 - m[i].abs() / self.slices[i].most).powi(2));
            let a = (0..n).map(|i| (0..n).map(|j| if i == j { own(i) } else { 0.0 } - self.coupling[i][j]).collect()).collect();
            solve(a, b).ok_or_else(unsettled)
        };
        let mut m = vec![0.0; n];
        if !saturating {
            return step(&m, outer);
        }
        let size = |r: &[f64]| r.iter().map(|v| v * v).sum::<f64>();
        let mut rest = left(&m);
        for _ in 0..200 {
            let d = step(&m, rest.clone())?;
            let part = |s: &Slice, m: f64, d: f64| (s.most - m.abs()) * 0.9 / d.abs().max(1e-300);
            let mut t = self.slices.iter().enumerate().map(|(i, s)| part(s, m[i], d[i])).fold(1.0, f64::min);
            let moved = self.slices.iter().zip(&d).map(|(s, d)| d.abs() / s.most).fold(0.0, f64::max);
            if moved < 1e-9 {
                return Ok(m);
            }
            let before = size(&rest);
            for _ in 0..40 {
                let next: Vec<f64> = m.iter().zip(&d).map(|(m, d)| m + t * d).collect();
                let now = left(&next);
                let better = size(&now) < before;
                if better || moved * t < 1e-9 {
                    (m, rest) = (next, now);
                    break;
                }
                t *= 0.5;
            }
        }
        Err(unsettled())
    }

    /// Every loop that makes the field at these currents, and the most flux density in each core.
    fn field(&self, currents: &[f64]) -> Result<(Vec<Loop>, Vec<Option<f64>>)> {
        let mut loops: Vec<Loop> = self.coils.iter().zip(currents).filter(|(_, i)| **i != 0.0).flat_map(|(c, i)| c.loops(*i)).collect();
        let m = self.magnetise(&loops, self.background, true)?;
        let mut most: Vec<Option<f64>> = self.coils.iter().map(|c| c.core.as_ref().map(|_| 0.0)).collect();
        for (s, m) in self.slices.iter().zip(&m) {
            if let Some(b) = most[s.coil].as_mut() {
                *b = f64::max(*b, MU0 * m.abs());
            }
            if *m != 0.0 {
                loops.extend(s.loops(*m));
            }
        }
        Ok((loops, most))
    }

    /// A coil's inductance with all cores in place and none saturated, H.
    fn inductance(&self, coil: usize) -> Result<f64> {
        let c = &self.coils[coil];
        let mut l = c.air_inductance();
        let m = self.magnetise(&c.loops(1.0), [0.0; 3], false)?;
        let w = c.winding(ACROSS, ALONG);
        let per_loop = c.turns / w.len() as f64;
        for (s, m) in self.slices.iter().zip(&m) {
            if s.coil == coil {
                let at = dot(sub(s.center, c.center_m), s.axis);
                for (radius, z) in &w {
                    l += per_loop * m * s.thick * mutual(*radius, s.radius, z - at);
                }
            }
        }
        // A core in another coil adds its flux too, along a path this winding's own loops see.
        for (s, m) in self.slices.iter().zip(&m) {
            if s.coil != coil {
                let axis = c.axis();
                for (radius, z) in &w {
                    let center = add(c.center_m, mul(axis, *z));
                    let b: f64 = s.loops(*m).map(|l| dot(l.field(center), axis)).sum();
                    l += per_loop * b * PI * radius * radius;
                }
            }
        }
        Ok(l)
    }
}

// ---------------------------------------------------------------- the electrons

struct Flight<'a> {
    loops: &'a [Loop],
    background: V,
    cathode: V,
    target: V,
    anode: V,
    /// Along the beam, its length, the part with the voltage, and kV / rest energy.
    along: V,
    path: f64,
    accelerating: f64,
    energy: f64,
}

struct Strike {
    at: V,
    /// The cosine between the electron and the anode's normal.
    cos: f64,
}

impl Flight<'_> {
    fn magnetic(&self, p: V) -> V {
        self.loops.iter().fold(self.background, |b, l| add(b, l.field(p)))
    }
    /// The kinetic energy an electron from rest has at `p`, over its rest energy.
    fn gained(&self, p: V) -> f64 {
        self.energy * (dot(sub(p, self.cathode), self.along) / self.accelerating).clamp(0.0, 1.0)
    }
    /// The rates of place and momentum (m c) per length of c t.
    fn rates(&self, p: V, u: V) -> (V, V) {
        let beta = mul(u, 1.0 / (1.0 + dot(u, u)).sqrt());
        let s = dot(sub(p, self.cathode), self.along);
        let push = if s < self.accelerating { self.energy / self.accelerating } else { 0.0 };
        let turn = cross(beta, self.magnetic(p));
        (beta, sub(mul(self.along, push), mul(turn, 1.0 / MC_OVER_E)))
    }
    /// Follows an electron from rest at `start` to the anode's plane.
    fn follow(&self, start: V, mut points: Option<&mut Vec<V>>) -> Option<Strike> {
        let (mut p, mut u) = (start, [0.0; 3]);
        let height = |p: V| dot(sub(p, self.target), self.anode);
        let mut gone = 0.0;
        for _ in 0..20_000 {
            if let Some(points) = points.as_mut() {
                points.push(p);
            }
            let speed = length(u) / (1.0 + dot(u, u)).sqrt();
            // Two hundred steps over the voltage and two hundred over the way; from rest the speed
            // reached within the step counts.
            let (d, push) = if dot(sub(p, self.cathode), self.along) < self.accelerating {
                (self.accelerating / 200.0, self.energy / self.accelerating)
            } else {
                (self.path / 200.0, 0.0)
            };
            let h = d / speed.max((2.0 * push * d).sqrt().min(1.0)).max(1e-3);
            let (p1, u1) = self.rates(p, u);
            let (p2, u2) = self.rates(add(p, mul(p1, 0.5 * h)), add(u, mul(u1, 0.5 * h)));
            let (p3, u3) = self.rates(add(p, mul(p2, 0.5 * h)), add(u, mul(u2, 0.5 * h)));
            let (p4, u4) = self.rates(add(p, mul(p3, h)), add(u, mul(u3, h)));
            let mean = |a: V, b: V, c: V, d: V| mul(add(add(a, d), mul(add(b, c), 2.0)), h / 6.0);
            let next = add(p, mean(p1, p2, p3, p4));
            let mut v = add(u, mean(u1, u2, u3, u4));
            // A magnetic field does no work: the energy is what the voltage gave by now.
            let gamma = 1.0 + self.gained(next);
            let momentum = (gamma * gamma - 1.0).max(0.0).sqrt();
            if let (Some(way), true) = (unit(v), momentum > 0.0) {
                v = mul(way, momentum);
            }
            let (before, after) = (height(p), height(next));
            if before > 0.0 && after <= 0.0 {
                let at = add(p, mul(sub(next, p), before / (before - after)));
                if let Some(points) = points.as_mut() {
                    points.push(at);
                }
                let way = unit(sub(next, p))?;
                return Some(Strike { at, cos: -dot(way, self.anode) });
            }
            gone += length(sub(next, p));
            if !finite(&next) || gone > 4.0 * self.path {
                return None;
            }
            (p, u) = (next, v);
        }
        None
    }
}

impl TubeSteeringCase {
    fn check(&self) -> Result<()> {
        let t = &self.tube;
        require(t.tube_kvp.is_finite() && (1.0..=500.0).contains(&t.tube_kvp), "tube: the voltage is 1 to 500 kV")?;
        require(finite(&t.cathode_m) && finite(&t.target_m) && finite(&t.anode_normal), "tube: finite numbers")?;
        let path = sub(t.target_m, t.cathode_m);
        let (Some(along), Some(anode)) = (unit(path), unit(t.anode_normal)) else {
            return require(false, "tube: the cathode and the target apart, and the anode's normal");
        };
        require(above(length(path), 10.0), "tube: the cathode is at most 10 m from the target")?;
        require(dot(along, anode) < -0.01, "tube: the anode's normal points out of its face, towards the cathode's side")?;
        if let Some(a) = t.accelerating_m {
            require(above(a, length(path) * (1.0 + 1e-9)), "tube: accelerating_m is above 0 and at most the way to the target")?;
        }
        require(t.focal_spot_m.iter().all(|w| w.is_finite() && *w >= 0.0 && *w <= 0.1), "tube: the focal spot is 0 to 0.1 m")?;
        require(t.tube_ma.map_or(true, |i| above(i, 1e5)), "tube: the tube's current is above 0")?;
        require(self.coils.len() <= MAX_COILS, format!("at most {MAX_COILS} coils"))?;
        let mut names = std::collections::BTreeSet::new();
        for c in &self.coils {
            let n = &c.name;
            require(!n.trim().is_empty() && names.insert(n.as_str()), "coils need different names")?;
            require(finite(&c.center_m) && finite(&c.axis) && unit(c.axis).is_some(), format!("{n}: a finite centre and an axis"))?;
            require(above(c.turns, 1e6), format!("{n}: 1 to 1e6 turns"))?;
            require(
                above(c.inner_radius_m, 10.0) && above(c.outer_radius_m, 10.0) && c.inner_radius_m < c.outer_radius_m,
                format!("{n}: an inner radius above 0 and a larger outer one"),
            )?;
            require(above(c.length_m, 10.0), format!("{n}: a length above 0"))?;
            require(c.current_a.is_finite() && c.current_a.abs() <= 1e5, format!("{n}: a current of at most 1e5 A"))?;
            if let Some(core) = &c.core {
                require(above(core.radius_m, c.inner_radius_m * (1.0 + 1e-9)), format!("{n}: the core fits inside the winding"))?;
                require(above(core.length_m, 10.0), format!("{n}: the core's length is above 0"))?;
                require(
                    core.relative_permeability.is_finite() && (1.0..=1e6).contains(&core.relative_permeability),
                    format!("{n}: the core's relative permeability is 1 to 1e6"),
                )?;
                require(above(core.saturation_t, 10.0), format!("{n}: the core saturates above 0 and at most at 10 T"))?;
            }
            if let Some(d) = c.wire_diameter_m {
                require(above(d, 0.1), format!("{n}: the wire's diameter is above 0"))?;
                require(
                    c.turns * d * d <= (c.outer_radius_m - c.inner_radius_m) * c.length_m * 1.16,
                    format!("{n}: {} turns of this wire do not fit the winding", c.turns),
                )?;
            }
        }
        if let Some(s) = &self.sweep {
            require((2..=MAX_STEPS).contains(&s.steps), format!("sweep: 2 to {MAX_STEPS} values"))?;
            require([s.from, s.to].iter().all(|v| v.is_finite() && v.abs() <= 1e5), "sweep: values of at most 1e5")?;
            require(s.from != s.to, "sweep: from and to differ")?;
            if let Some(name) = &s.coil {
                require(names.contains(name.as_str()), format!("sweep: no coil is called {name}"))?;
            }
        }
        for (window, what) in [(&self.aperture, "aperture"), (&self.detector, "detector")] {
            if let Some(w) = window {
                w.check(what)?;
            }
        }
        require(self.detector.is_none() || self.aperture.is_some(), "a detector needs the aperture the X-rays pass")?;
        require(self.background_field_t.iter().all(|b| b.is_finite() && b.abs() <= 10.0), "the background field is at most 10 T")?;
        require(self.switch_ms.map_or(true, |t| above(t, 1e6)), "switch_ms is above 0")?;
        require((1..=MAX_ELECTRONS).contains(&self.electrons), format!("1 to {MAX_ELECTRONS} electrons"))
    }

    /// Follows the beam at these currents: the report's entry and the middle electron's path.
    fn point(&self, magnets: &Magnets, currents: &[f64], frame: &AnodeFrame) -> Result<Point> {
        let (loops, core) = magnets.field(currents)?;
        let t = &self.tube;
        let path = sub(t.target_m, t.cathode_m);
        let flight = Flight {
            loops: &loops,
            background: self.background_field_t,
            cathode: t.cathode_m,
            target: t.target_m,
            anode: frame.normal,
            along: frame.along,
            path: length(path),
            accelerating: t.accelerating_m.unwrap_or(length(path)),
            energy: t.tube_kvp * 1e3 / REST_EV,
        };
        // Electrons spread evenly over the beam's ellipse (a sunflower's pattern).
        let spread: Vec<[f64; 2]> = (0..self.electrons)
            .map(|i| {
                let r = ((i as f64 + 0.5) / self.electrons as f64).sqrt();
                let a = i as f64 * PI * (3.0 - 5f64.sqrt());
                [0.5 * t.focal_spot_m[0] * r * a.cos(), 0.5 * t.focal_spot_m[1] * r * a.sin()]
            })
            .collect();
        // A few electrons do not balance quite: their middle is put on the beam's.
        let middle = [0, 1].map(|k| spread.iter().map(|s| s[k]).sum::<f64>() / self.electrons as f64);
        let start = |s: &[f64; 2]| add(t.cathode_m, add(mul(frame.width, s[0] - middle[0]), mul(frame.beam_up, s[1] - middle[1])));
        let starts: Vec<V> = spread.iter().map(start).collect();
        let strike = |p: &V| flight.follow(*p, None);
        #[cfg(feature = "parallel")]
        let strikes: Vec<Option<Strike>> = {
            use rayon::prelude::*;
            starts.par_iter().map(strike).collect()
        };
        #[cfg(not(feature = "parallel"))]
        let strikes: Vec<Option<Strike>> = starts.iter().map(strike).collect();
        let mut middle = Vec::new();
        let centre = flight.follow(t.cathode_m, Some(&mut middle));
        let hits: Vec<&Strike> = strikes.iter().flatten().collect();
        let n = hits.len().max(1) as f64;
        let mean = mul(hits.iter().fold([0.0; 3], |s, h| add(s, h.at)), 1.0 / n);
        let local = |p: V| [dot(sub(p, t.target_m), frame.width), dot(sub(p, t.target_m), frame.slope)];
        // Four times the standard deviation along an evenly filled ellipse's axis is its size.
        let size = [0, 1].map(|k| 4.0 * (hits.iter().map(|h| (local(h.at)[k] - local(mean)[k]).powi(2)).sum::<f64>() / n).sqrt());
        Ok(Point {
            currents: currents.to_vec(),
            spot: (!hits.is_empty()).then_some(mean),
            shift: local(mean),
            size,
            missed: 1.0 - hits.len() as f64 / self.electrons as f64,
            cos: centre.map(|s| s.cos),
            field: middle.iter().map(|p| flight.magnetic(*p)).collect(),
            path: middle,
            core,
        })
    }

    pub(crate) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        self.check()?;
        let t = &self.tube;
        let mut notes: Vec<String> = Vec::new();
        let frame = AnodeFrame::new(t);
        let magnets = Magnets::new(&self.coils, self.background_field_t);
        let given: Vec<f64> = self.coils.iter().map(|c| c.current_a).collect();
        let values: Vec<f64> = match &self.sweep {
            Some(s) => (0..s.steps).map(|i| s.from + (s.to - s.from) * i as f64 / (s.steps - 1) as f64).collect(),
            None => vec![1.0],
        };
        let currents_at = |value: f64| -> Vec<f64> {
            match self.sweep.as_ref().and_then(|s| s.coil.as_ref()) {
                Some(name) => self.coils.iter().map(|c| if &c.name == name { value } else { c.current_a }).collect(),
                None => given.iter().map(|i| i * value).collect(),
            }
        };
        // Without any current: what every shift is told from.
        let rest = self.point(&magnets, &vec![0.0; given.len()], &frame)?;
        let Some(home) = rest.spot else {
            return Err(crate::SolverError::InvalidInput("no electron reaches the anode even without the coils: check the background field".into()));
        };
        let points: Vec<Point> = values.iter().map(|v| self.point(&magnets, &currents_at(*v), &frame)).collect::<Result<_>>()?;

        let beam = |spot: V| self.beam(spot);
        let rest_beam = beam(home);
        let mut rows = Vec::new();
        let mut paths = vec![json!({"value": Value::Null, "points_m": rest.path, "field_t": rest.field})];
        for (value, p) in values.iter().zip(&points) {
            let moved = p.spot.map(|_| [p.shift[0] - rest.shift[0], p.shift[1] - rest.shift[1]]);
            let now = p.spot.and_then(beam);
            let turned = now.as_ref().zip(rest_beam.as_ref()).map(|(a, b)| [a.angles[0] - b.angles[0], a.angles[1] - b.angles[1]]);
            let landed = now.as_ref().and_then(|b| b.landing).zip(rest_beam.as_ref().and_then(|b| b.landing));
            let mut row = json!({
                "value": value,
                "currents_a": p.currents,
                "focal_spot_m": p.spot,
                // Along the anode's width and up its slope, from where the beam strikes with no current.
                "shift_m": moved,
                "spot_size_m": p.spot.map(|_| p.size),
                "missed_fraction": p.missed,
                "strike_angle_deg": p.cos.map(|c| c.clamp(-1.0, 1.0).asin().to_degrees()),
                "peak_field_t": p.field.iter().map(|b| length(*b)).fold(0.0, f64::max),
                "core_flux_t": p.core,
                "beam_direction": now.as_ref().map(|b| b.direction),
                // Across and up the aperture.
                "beam_turn_deg": turned,
                "detector_center_m": now.as_ref().and_then(|b| b.landing),
                "detector_shift_m": landed.map(|(a, b)| [a[0] - b[0], a[1] - b[1]]),
                "detector_corners_m": now.as_ref().map(|b| b.corners.clone()),
            });
            if let Some(ma) = t.tube_ma.filter(|_| p.spot.is_some()) {
                let power = t.tube_kvp * ma;
                let area = PI * 0.25 * p.size[0] * p.size[1] * 1e6;
                row["spot_power_w"] = json!(power);
                row["spot_w_per_mm2"] = json!((area > 0.0).then(|| power / area));
            }
            rows.push(row);
            paths.push(json!({"value": value, "points_m": p.path, "field_t": p.field}));
            if p.missed > 0.0 {
                notes.push(format!("at {value}, {:.0}% of the electrons do not reach the anode", 100.0 * p.missed));
            }
            for (coil, b) in self.coils.iter().zip(&p.core) {
                if let (Some(b), Some(core)) = (b, &coil.core) {
                    if *b > 0.8 * core.saturation_t {
                        notes.push(format!("at {value}, the core of {} nears saturation: {b:.2} T of {} T", coil.name, core.saturation_t));
                    }
                }
            }
        }
        // The slope of a straight line through the swept points: how far one unit moves the spot.
        let slope = |k: usize| -> Option<f64> {
            let pairs: Vec<(f64, f64)> = values.iter().zip(&points).filter(|(_, p)| p.spot.is_some()).map(|(v, p)| (*v, p.shift[k])).collect();
            let n = pairs.len() as f64;
            let (x, y) = (pairs.iter().map(|p| p.0).sum::<f64>() / n, pairs.iter().map(|p| p.1).sum::<f64>() / n);
            let spread: f64 = pairs.iter().map(|p| (p.0 - x).powi(2)).sum();
            (pairs.len() > 1 && spread > 0.0).then(|| pairs.iter().map(|p| (p.0 - x) * (p.1 - y)).sum::<f64>() / spread)
        };
        let sensitivity = slope(0).zip(slope(1));
        let mut coils = Vec::new();
        for (n, c) in self.coils.iter().enumerate() {
            let inductance = magnets.inductance(n)?;
            let all: Vec<f64> = points.iter().map(|p| p.currents[n]).collect();
            let most = all.iter().fold(0.0f64, |a, b| a.max(b.abs()));
            let wire = c.wire_diameter_m.map(|d| PI * 0.25 * d * d);
            let resistance = wire.map(|a| COPPER * c.turns * 2.0 * PI * c.mean_radius() / a);
            let change = if points.len() > 1 { (all[all.len() - 1] - all[0]).abs() } else { most };
            let steep = self.switch_ms.map(|ms| inductance * change / (ms * 1e-3));
            let density = wire.map(|a| most / a * 1e-6);
            if density.is_some_and(|j| j > 10.0) {
                notes.push(format!("{}: {:.0} A/mm² in the wire; without cooling a winding takes about 3 to 5", c.name, density.unwrap_or(0.0)));
            }
            coils.push(json!({
                "name": c.name,
                "inductance_h": inductance,
                "largest_current_a": most,
                "ampere_turns": most * c.turns,
                "resistance_ohm": resistance,
                "heat_w": resistance.map(|r| r * most * most),
                "current_density_a_per_mm2": density,
                // To hold the largest current, and on top of it to change it within switch_ms.
                "hold_v": resistance.map(|r| r * most),
                "switch_v": steep.map(|v| v + resistance.unwrap_or(0.0) * most),
            }));
        }
        if self.coils.iter().any(|c| c.core.is_some()) {
            notes.push(
                "each core is magnetised along its own axis only; a yoke that joins two poles is not modelled and would strengthen the field".into(),
            );
        }
        if self.switch_ms.is_some() {
            notes.push("eddy currents in the tube's metal weaken and delay a quickly changing field; they are left out".into());
        }
        if self.aperture.is_none() {
            notes.push("give the aperture the X-rays pass to see how their direction changes".into());
        }
        let report = json!({
            "tube_kvp": t.tube_kvp,
            "electron_speed_over_c": (1.0 - 1.0 / (1.0 + t.tube_kvp * 1e3 / REST_EV).powi(2)).sqrt(),
            // The field times the radius an electron at full energy turns with in it.
            "rigidity_t_m": MC_OVER_E * ((1.0 + t.tube_kvp * 1e3 / REST_EV).powi(2) - 1.0).sqrt(),
            "swept": self.sweep.as_ref().map(|s| json!({"coil": s.coil, "unit": if s.coil.is_some() { "A" } else { "times the given currents" }})),
            "anode_width_axis": frame.width,
            "anode_slope_axis": frame.slope,
            "focal_spot_at_rest_m": home,
            "spot_size_at_rest_m": rest.size,
            "beam_direction_at_rest": rest_beam.as_ref().map(|b| b.direction),
            // How far the spot goes along both for one more unit of the swept value.
            "shift_per_unit_m": sensitivity.map(|(a, b)| [a, b]),
            "points": rows,
            "coils": coils,
            "notes": notes,
        });
        super::domains::json(out, m, "steering_report.json", &report)?;
        super::domains::json(out, m, "steering_paths.json", &json!(paths))?;
        let far = points.iter().filter(|p| p.spot.is_some()).map(|p| (p.shift[0] - rest.shift[0]).hypot(p.shift[1] - rest.shift[1]));
        super::domains::metric(m, "largest_shift_mm", far.fold(0.0, f64::max) * 1e3);
        super::domains::metric(m, "peak_field_mt", points.iter().flat_map(|p| &p.field).map(|b| length(*b)).fold(0.0, f64::max) * 1e3);
        Ok(())
    }

    /// The X-rays used: from the spot through the aperture, and where they land.
    fn beam(&self, spot: V) -> Option<Beam> {
        let w = self.aperture.as_ref()?;
        let f = w.frame();
        let direction = unit(sub(f.center, spot))?;
        let ahead = -dot(direction, f.normal);
        if ahead <= 0.0 {
            return None;
        }
        let angles = [dot(direction, f.across).atan2(ahead).to_degrees(), dot(direction, f.up).atan2(ahead).to_degrees()];
        let screen = self.detector.as_ref().map(|d| d.frame());
        let landing = screen.as_ref().and_then(|s| s.meets(spot, f.center));
        let corners = screen.as_ref().map_or_else(Vec::new, |s| {
            [(-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)]
                .iter()
                .filter_map(|(x, y)| s.meets(spot, add(f.center, add(mul(f.across, x * w.width_m), mul(f.up, y * w.height_m)))))
                .collect()
        });
        Some(Beam { direction, angles, landing, corners })
    }
}

struct Beam {
    direction: V,
    angles: [f64; 2],
    landing: Option<[f64; 2]>,
    corners: Vec<[f64; 2]>,
}

/// The anode's face and the beam that comes to it.
struct AnodeFrame {
    along: V,
    normal: V,
    /// In the face and square to the beam; up the face's slope; and the beam's own second axis.
    width: V,
    slope: V,
    beam_up: V,
}

impl AnodeFrame {
    fn new(t: &Tube) -> Self {
        let along = unit(sub(t.target_m, t.cathode_m)).unwrap_or([0.0, 0.0, -1.0]);
        let normal = unit(t.anode_normal).unwrap_or([0.0, 0.0, 1.0]);
        let square = cross(normal, along);
        // Beam straight onto the face: any direction in it will do.
        let helper = if normal[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let width = if length(square) > 1e-6 { unit(square) } else { unit(cross(helper, normal)) }.unwrap_or([1.0, 0.0, 0.0]);
        AnodeFrame { along, normal, width, slope: cross(normal, width), beam_up: cross(width, along) }
    }
}

struct Point {
    currents: Vec<f64>,
    spot: Option<V>,
    shift: [f64; 2],
    size: [f64; 2],
    missed: f64,
    cos: Option<f64>,
    path: Vec<V>,
    field: Vec<V>,
    core: Vec<Option<f64>>,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn coil(inner: f64, outer: f64, length: f64, turns: f64) -> Coil {
        Coil {
            name: "c".into(),
            center_m: [0.0; 3],
            axis: [0.0, 0.0, 1.0],
            turns,
            inner_radius_m: inner,
            outer_radius_m: outer,
            length_m: length,
            current_a: 1.0,
            core: None,
            wire_diameter_m: None,
        }
    }

    /// A Brooks coil (square winding of side c, inner radius c) has 1.6994e-6 a N² henry with a
    /// its mean radius in metres (Grover, Inductance Calculations, p. 98).
    #[test]
    fn a_brooks_coil_has_grovers_inductance() {
        let found = coil(0.01, 0.02, 0.01, 100.0).air_inductance();
        let grover = 1.6994e-6 * 0.015 * 1e4;
        assert!((found / grover - 1.0).abs() < 0.005, "{found} for {grover}");
    }

    /// Off its axis a loop's field has no divergence and no curl, and far away it is a dipole's.
    #[test]
    fn a_loops_field_obeys_maxwells_equations() {
        let l = Loop { center: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 1.0, current: 1.0 };
        let (p, h) = ([0.4, 0.3, 0.35], 1e-4);
        let d = |k: usize, c: usize| {
            let (mut a, mut b) = (p, p);
            a[k] += h;
            b[k] -= h;
            (l.field(a)[c] - l.field(b)[c]) / (2.0 * h)
        };
        let size = d(2, 2).abs();
        assert!((d(0, 0) + d(1, 1) + d(2, 2)).abs() < 1e-5 * size);
        assert!((d(1, 2) - d(2, 1)).abs() < 1e-5 * size && (d(2, 0) - d(0, 2)).abs() < 1e-5 * size);
        let far = l.field([60.0, 0.0, 0.0]);
        let dipole = -MU0 * PI / (4.0 * PI * 60f64.powi(3));
        assert!((far[2] / dipole - 1.0).abs() < 1e-3, "{far:?} for {dipole}");
    }

    /// A rod in an even field along it. Weakly magnetic, it takes M = χ H. Of very high
    /// permeability and ten times as long as thick, its middle carries more flux than an ellipsoid
    /// of that shape, 1 / 0.0203 = 49 times the field, and less than an endless rod.
    #[test]
    fn a_core_gathers_flux_between_the_ellipsoid_and_the_endless_rod() {
        let rod = |permeability: f64| {
            let mut c = coil(0.006, 0.007, 0.1, 1.0);
            c.core = Some(Core { radius_m: 0.005, length_m: 0.1, relative_permeability: permeability, saturation_t: 2.0 });
            let coils = [c];
            let field = [0.0, 0.0, 1e-4];
            let m = Magnets::new(&coils, field).magnetise(&[], field, true).unwrap();
            MU0 * m[SLICES / 2] / 1e-4
        };
        assert!((rod(1.001) / 1e-3 - 1.0).abs() < 1e-3);
        let gathered = rod(1e5);
        assert!((49.0..80.0).contains(&gathered), "{gathered}");
    }
}
