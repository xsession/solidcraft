//! The engineering database's fans: each with its size, the speed its curve was taken at and
//! its pressure–flow curve, and the curve at any other speed by the fan laws.
//!
//! The curves are SolidCraft's own representative curves for fans of their kind and size, for
//! early studies: the shape such fans have (a steep fall from shut-off, a flatter middle, then
//! the fall to free air), not any maker's data. Use the curve of the fan you will fit once it is
//! chosen. A solver needs flow that rises and pressure that falls, so a curve never has the dip
//! some axial fans show near stall.

/// One fan of the database.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fan {
    /// Stable id: letters, digits and underscores.
    pub id: &'static str,
    /// The name shown in the database.
    pub name: &'static str,
    /// What kind of fan: axial, radial, …
    pub kind: &'static str,
    /// Outer diameter of the blades, mm.
    pub diameter_mm: f64,
    /// Diameter of the hub, mm.
    pub hub_mm: f64,
    /// The speed the curve was taken at, rpm.
    pub rated_rpm: f64,
    /// `[volume flow m³/s, static pressure rise Pa]` at `rated_rpm`: flow rising, pressure
    /// falling, from shut-off to free air.
    pub curve: &'static [[f64; 2]],
}

/// The database's fans.
pub const FANS: &[Fan] = &[
    Fan {
        id: "axial_300_industrial",
        name: "Axial fan 300 mm, industrial",
        kind: "axial",
        diameter_mm: 300.0,
        hub_mm: 100.0,
        rated_rpm: 2800.0,
        curve: &[[0.0, 210.0], [0.10, 186.0], [0.20, 162.0], [0.28, 141.0], [0.36, 113.0], [0.44, 72.0], [0.50, 36.0], [0.55, 0.0]],
    },
    Fan {
        id: "axial_172_compact",
        name: "Axial fan 172 mm, compact",
        kind: "axial",
        diameter_mm: 172.0,
        hub_mm: 72.0,
        rated_rpm: 3200.0,
        curve: &[[0.0, 120.0], [0.03, 104.0], [0.06, 88.0], [0.09, 72.0], [0.12, 50.0], [0.15, 24.0], [0.17, 0.0]],
    },
];

/// The fan with this id.
pub fn fan(id: &str) -> Option<&'static Fan> {
    FANS.iter().find(|fan| fan.id == id)
}

/// The slowest and fastest speeds a curve is scaled to, rpm: the fan laws hold near the rated
/// speed, not at a crawl or far past it.
pub const SPEED_RANGE: (f64, f64) = (100.0, 20_000.0);

impl Fan {
    /// The curve at `rpm` by the fan laws: flow in proportion to the speed, pressure to its
    /// square. `None` for a speed outside [`SPEED_RANGE`].
    pub fn curve_at(&self, rpm: f64) -> Option<Vec<[f64; 2]>> {
        if !rpm.is_finite() || rpm < SPEED_RANGE.0 || rpm > SPEED_RANGE.1 || self.rated_rpm <= 0.0 {
            return None;
        }
        let ratio = rpm / self.rated_rpm;
        Some(self.curve.iter().map(|[q, p]| [q * ratio, p * ratio * ratio]).collect())
    }

    /// The largest flow (free air) and pressure (shut-off) at `rpm`.
    pub fn limits_at(&self, rpm: f64) -> Option<(f64, f64)> {
        let curve = self.curve_at(rpm)?;
        Some((curve.last()?[0], curve.first()?[1]))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every curve is one a solver takes: 2 to 64 points from no flow, flow rising, pressure
    /// falling to none, and the ids unique.
    #[test]
    fn the_database_curves_are_solver_curves() {
        for fan in FANS {
            assert!((2..=64).contains(&fan.curve.len()), "{}", fan.id);
            assert_eq!(fan.curve[0][0], 0.0, "{}", fan.id);
            assert_eq!(fan.curve.last().unwrap()[1], 0.0, "{}", fan.id);
            assert!(fan.curve.windows(2).all(|w| w[1][0] > w[0][0] && w[1][1] < w[0][1]), "{}", fan.id);
            assert!(fan.hub_mm > 0.0 && fan.hub_mm < fan.diameter_mm, "{}", fan.id);
            assert!(fan.id.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_'));
            assert_eq!(FANS.iter().filter(|other| other.id == fan.id).count(), 1);
        }
    }

    /// The fan laws: at 2200 of 2800 rpm the 300 mm fan moves 11/14 of its flow at 121/196 of
    /// its pressure; a speed out of range has no curve.
    #[test]
    fn curves_scale_by_the_fan_laws() {
        let fan = fan("axial_300_industrial").unwrap();
        let (flow, pressure) = fan.limits_at(2200.0).unwrap();
        assert!((flow - 0.55 * 11.0 / 14.0).abs() < 1e-12);
        assert!((pressure - 210.0 * 121.0 / 196.0).abs() < 1e-9);
        assert_eq!(fan.curve_at(2800.0).unwrap(), fan.curve.to_vec());
        assert!(fan.curve_at(f64::NAN).is_none() && fan.curve_at(50.0).is_none() && fan.curve_at(1e9).is_none());
        assert!(super::fan("no_such_fan").is_none());
    }
}
