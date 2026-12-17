//! A surface with fine grooves, which sends each colour its own way: a DVD, a CD, a ruled
//! grating (`optics_colour_v1`).
//!
//! Along the surface, light gains `m λ / d` square to the grooves in order `m` (the grating
//! equation in three dimensions, for any angle to the grooves); orders that would have to leave
//! faster than light are not there. How the light shares itself over the orders is that of a
//! thin rectangular groove of given depth and width (scalar diffraction); it is made up to one
//! over the orders that do leave. It is good for grooves several wavelengths apart and a fair
//! guide for a DVD's, whose directions are exact either way. Polarisation is left out.
use super::{add, cross, dot, finite, mul, sub, unit, Random, V};
use crate::{require, Result};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

const MAX_ORDER: i32 = 60;

/// Which way the grooves run.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "shape", rename_all = "snake_case", deny_unknown_fields)]
pub enum Grooves {
    /// All one way.
    Straight { along: V },
    /// Around an axis, like a disc's tracks.
    Circular { center_m: V, axis: V },
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Grating {
    /// From one groove to the next: DVD 740 nm, CD 1600 nm, Blu-ray 320 nm.
    pub period_nm: f64,
    pub grooves: Grooves,
    /// The part of the light that leaves again.
    pub reflectance: f64,
    /// How deep the grooves are for the light: their depth times the index of what fills them
    /// (a DVD's 120 nm under polycarbonate: 190).
    pub depth_nm: f64,
    /// The groove's width over the period.
    #[serde(default = "half")]
    pub groove_part: f64,
    /// Light passes the surface instead of being reflected (a grating film); `depth_nm` is then
    /// the depth times (index - 1).
    #[serde(default)]
    pub transmits: bool,
}

fn half() -> f64 {
    0.5
}

impl Grating {
    pub(super) fn check(&self, body: &str) -> Result<()> {
        require(self.period_nm.is_finite() && (50.0..=1e6).contains(&self.period_nm), format!("{body}: the grooves are 50 nm to 1 mm apart"))?;
        require(self.reflectance.is_finite() && (0.0..=1.0).contains(&self.reflectance), format!("{body}: reflectance is from 0 to 1"))?;
        require(self.depth_nm.is_finite() && (0.0..=1e6).contains(&self.depth_nm), format!("{body}: the grooves are 0 to 1 mm deep"))?;
        require(
            self.groove_part.is_finite() && self.groove_part > 0.0 && self.groove_part < 1.0,
            format!("{body}: a groove's width over the period is between 0 and 1"),
        )?;
        match &self.grooves {
            Grooves::Straight { along } => require(unit(*along).is_some(), format!("{body}: the grooves need a direction")),
            Grooves::Circular { center_m, axis } => {
                require(finite(center_m) && unit(*axis).is_some(), format!("{body}: circular grooves need a centre and an axis"))
            }
        }
    }

    /// In the surface and square to the grooves, at `at`.
    fn across(&self, at: V, facing: V) -> Option<V> {
        let along = match &self.grooves {
            Grooves::Straight { along } => *along,
            Grooves::Circular { center_m, axis } => cross(unit(*axis)?, sub(at, *center_m)),
        };
        unit(cross(along, facing))
    }

    /// The share of order `m` for light of `nm` that meets the surface at cosine `cos`.
    fn share(&self, m: i32, nm: f64, cos: f64) -> f64 {
        let path = if self.transmits { self.depth_nm } else { 2.0 * self.depth_nm * cos };
        let contrast = 1.0 - (2.0 * PI * path / nm).cos();
        let part = self.groove_part;
        if m == 0 {
            return 1.0 - 2.0 * part * (1.0 - part) * contrast;
        }
        let m = PI * f64::from(m);
        2.0 * contrast * (m * part).sin().powi(2) / (m * m)
    }

    /// The orders that leave: their number, direction and share of the light, all shares together 1.
    pub(super) fn orders(&self, dir: V, facing: V, at: V, nm: f64) -> Vec<(i32, V, f64)> {
        let cos = -dot(dir, facing);
        let along = add(dir, mul(facing, cos));
        let side = if self.transmits { mul(facing, -1.0) } else { facing };
        let step = nm / self.period_nm;
        let across = self.across(at, facing);
        let most = if across.is_some() { ((2.0 / step).ceil() as i32).clamp(1, MAX_ORDER) } else { 0 };
        let across = across.unwrap_or([0.0; 3]);
        let mut out = Vec::new();
        for m in -most..=most {
            let tangent = add(along, mul(across, f64::from(m) * step));
            let rest = 1.0 - dot(tangent, tangent);
            let share = self.share(m, nm, cos);
            if rest > 1e-12 && share > 1e-9 {
                out.push((m, add(tangent, mul(side, rest.sqrt())), share));
            }
        }
        let total: f64 = out.iter().map(|o| o.2).sum();
        out.iter_mut().for_each(|o| o.2 /= total);
        out
    }

    /// Where one ray goes, drawn by the orders' shares; nothing when no order leaves.
    pub(super) fn turn(&self, dir: V, facing: V, at: V, nm: f64, random: &mut Random) -> Option<V> {
        let orders = self.orders(dir, facing, at, nm);
        let mut left = random.next();
        for (_, out, share) in &orders {
            left -= share;
            if left < 0.0 {
                return unit(*out);
            }
        }
        orders.last().and_then(|o| unit(o.1))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn grating(period_nm: f64, depth_nm: f64) -> Grating {
        let grooves = Grooves::Straight { along: [0.0, 1.0, 0.0] };
        Grating { period_nm, grooves, reflectance: 1.0, depth_nm, groove_part: 0.5, transmits: false }
    }

    #[test]
    fn orders_leave_by_the_grating_equation_at_any_angle_to_the_grooves() {
        let up = [0.0, 0.0, 1.0];
        // A DVD with green light straight on: 532 / 740 is the sine of 45.97 degrees, and no second order.
        let out = grating(740.0, 100.0).orders([0.0, 0.0, -1.0], up, [0.0; 3], 532.0);
        assert_eq!(out.iter().map(|o| o.0).collect::<Vec<_>>(), [-1, 0, 1]);
        assert!((out[2].1[0].abs().asin().to_degrees() - 45.97).abs() < 0.01, "{out:?}");
        // Askew: what runs along the grooves stays, the rest gains the order's step, all stay unit long.
        let dir = unit([0.3, 0.5, -0.8]).unwrap();
        for (m, d, _) in grating(1600.0, 100.0).orders(dir, up, [0.0; 3], 650.0) {
            assert!((d[1] - dir[1]).abs() < 1e-12 && (super::super::length(d) - 1.0).abs() < 1e-12 && d[2] > 0.0);
            assert!(((d[0] - dir[0]).abs() - f64::from(m.abs()) * 650.0 / 1600.0).abs() < 1e-12);
        }
        // A film passes the light on.
        let film = Grating { transmits: true, ..grating(1600.0, 300.0) };
        assert!(film.orders(dir, up, [0.0; 3], 650.0).iter().all(|o| o.1[2] < 0.0));
    }

    #[test]
    fn a_groove_a_quarter_wave_deep_sends_nothing_straight_back() {
        let down = [0.0, 0.0, -1.0];
        let g = grating(20_000.0, 125.0);
        let share = |nm: f64, order: i32| g.orders(down, [0.0, 0.0, 1.0], [0.0; 3], nm).iter().find(|o| o.0 == order).map_or(0.0, |o| o.2);
        // 4 * 125 nm: none in order 0, 4 / pi^2 = 40.5 % in each first order.
        assert!(share(500.0, 0) < 1e-9 && (share(500.0, 1) - 0.405).abs() < 0.01, "{}", share(500.0, 1));
        assert!((share(500.0, 1) - share(500.0, -1)).abs() < 1e-12 && share(500.0, 2) < 1e-9);
        assert!(share(700.0, 0) > 0.1);
        let total: f64 = g.orders(down, [0.0, 0.0, 1.0], [0.0; 3], 600.0).iter().map(|o| o.2).sum();
        assert!((total - 1.0).abs() < 1e-12);
    }

    #[test]
    fn a_discs_tracks_run_around_its_middle() {
        let grooves = Grooves::Circular { center_m: [0.0; 3], axis: [0.0, 0.0, 2.0] };
        let disc = Grating { grooves, ..grating(740.0, 100.0) };
        let out = disc.orders([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [0.0, 0.04, 0.0], 532.0);
        // Over the y axis the tracks run along x: the colours spread along y, the radius.
        assert!(out[2].1[0].abs() < 1e-12 && out[2].1[1].abs() > 0.7);
    }
}
