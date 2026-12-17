//! Photon cross sections of the elements in CT detectors and their filters, 16 to 200 keV.
//!
//! Fitted by SolidCraft contributors to EPICS2025 (EPDL and EADL; D. E. Cullen, Lawrence
//! Livermore National Laboratory, https://nuclear.llnl.gov/EPICS/), used under the Creative
//! Commons Attribution 4.0 International licence. Each cross section, in barns an atom, is
//! `exp(Σ c[i] u^i)` with `u = ln(E / 50 keV)`. Absorption and Compton scattering follow the
//! library within 0.5 %; coherent scattering within 1 % for the light elements and 14 % for the
//! heavy ones, whose dip at the K edge is left out (it is a small part of their total).

/// Lowest energy the fits hold at; photons below it are absorbed where they are.
pub const LOWEST_KEV: f64 = 16.0;
pub const HIGHEST_KEV: f64 = 200.0;

pub struct Element {
    pub symbol: &'static str,
    pub z: f64,
    /// g/mol.
    pub weight: f64,
    coherent: [f64; 5],
    incoherent: [f64; 5],
    /// Absorption above the K edge (or everywhere, when the edge is below the range).
    above: [f64; 4],
    pub k: Option<KShell>,
}

pub struct KShell {
    pub edge_kev: f64,
    /// Absorption below the edge.
    below: [f64; 4],
    /// The part of the absorption above the edge that empties the K shell.
    pub share: f64,
    /// Kα1, Kα2 and Kβ: energy in keV and photons per emptied shell.
    pub lines: [(f64, f64); 3],
}

fn exp_poly(c: &[f64], kev: f64) -> f64 {
    let u = (kev / 50.0).ln();
    c.iter().rev().fold(0.0, |s, a| s * u + a).exp()
}

impl Element {
    pub fn coherent(&self, kev: f64) -> f64 {
        exp_poly(&self.coherent, kev)
    }
    pub fn incoherent(&self, kev: f64) -> f64 {
        exp_poly(&self.incoherent, kev)
    }
    pub fn absorption(&self, kev: f64) -> f64 {
        match &self.k {
            Some(k) if kev < k.edge_kev => exp_poly(&k.below, kev),
            _ => exp_poly(&self.above, kev),
        }
    }
}

macro_rules! light {
    ($s:literal, $z:literal, $a:literal, $co:expr, $inc:expr, $ab:expr) => {
        Element { symbol: $s, z: $z, weight: $a, coherent: $co, incoherent: $inc, above: $ab, k: None }
    };
}
macro_rules! heavy {
    ($s:literal, $z:literal, $a:literal, $co:expr, $inc:expr, $ab:expr, $edge:literal, $below:expr, $share:literal, $lines:expr) => {
        Element {
            symbol: $s,
            z: $z,
            weight: $a,
            coherent: $co,
            incoherent: $inc,
            above: $ab,
            k: Some(KShell { edge_kev: $edge, below: $below, share: $share, lines: $lines }),
        }
    };
}

pub static ELEMENTS: [Element; 18] = [
    light!(
        "H",
        1.0,
        1.0079,
        [-6.2974, -1.9896, -0.0112, 0.0087, -0.0031],
        [-0.5814, -0.142, -0.061, -0.0023, -0.0001],
        [-10.942, -3.4476, 0.0182, 0.0155]
    ),
    light!(
        "C",
        6.0,
        12.011,
        [-1.2937, -1.826, -0.1034, 0.0314, -0.006],
        [1.178, -0.0882, -0.1026, 0.0148, -0.003],
        [-1.572, -3.3385, -0.0053, 0.0191]
    ),
    light!(
        "N",
        7.0,
        14.0067,
        [-0.9062, -1.8118, -0.1036, 0.0341, -0.0092],
        [1.3257, -0.0784, -0.1081, 0.0135, -0.0012],
        [-0.8364, -3.3191, -0.0105, 0.0204]
    ),
    light!(
        "O",
        8.0,
        15.9994,
        [-0.5508, -1.8006, -0.1052, 0.0347, -0.0094],
        [1.4525, -0.0689, -0.113, 0.0123, 0.0004],
        [-0.2053, -3.2991, -0.0157, 0.02]
    ),
    light!(
        "Al",
        13.0,
        26.9816,
        [0.752, -1.7507, -0.1264, 0.0112, 0.0121],
        [1.9035, -0.0283, -0.1263, 0.0102, 0.0015],
        [2.0391, -3.2067, -0.0336, 0.0211]
    ),
    light!(
        "Si",
        14.0,
        28.086,
        [0.9371, -1.7411, -0.1286, 0.0064, 0.0151],
        [1.9719, -0.0229, -0.1269, 0.0103, 0.0009],
        [2.3739, -3.1907, -0.0363, 0.0217]
    ),
    light!(
        "S",
        16.0,
        32.06,
        [1.2691, -1.7235, -0.1278, -0.001, 0.0173],
        [2.094, -0.0127, -0.1288, 0.0102, 0.0006],
        [2.9707, -3.1589, -0.0417, 0.0219]
    ),
    light!(
        "Ar",
        18.0,
        39.948,
        [1.5659, -1.7142, -0.1189, -0.0041, 0.014],
        [2.2017, -0.004, -0.1308, 0.0107, 0.0002],
        [3.4888, -3.1287, -0.0466, 0.0224]
    ),
    light!(
        "Ti",
        22.0,
        47.9,
        [2.0697, -1.7169, -0.0943, 0.008, -0.0046],
        [2.3849, 0.0102, -0.1349, 0.0099, 0.0016],
        [4.3559, -3.0726, -0.0566, 0.0238]
    ),
    light!(
        "Cu",
        29.0,
        63.546,
        [2.7966, -1.7218, -0.0887, 0.0476, -0.0299],
        [2.6303, 0.04, -0.1514, 0.0163, 0.001],
        [5.5057, -2.9813, -0.0718, 0.0247]
    ),
    heavy!(
        "Y",
        39.0,
        88.9059,
        [3.6065, -1.6741, -0.2372, 0.096, 0.0],
        [2.8848, 0.0808, -0.1634, 0.0109, 0.0044],
        [6.6832, -2.8644, -0.0941, 0.0285],
        17.041,
        [4.6511, -2.8293, 0.0, 0.0],
        0.8543,
        [(14.9185, 0.3963), (14.8403, 0.2068), (16.731, 0.1041)]
    ),
    heavy!(
        "Cd",
        48.0,
        112.4006,
        [4.0841, -1.5508, -0.1962, 0.0142, 0.0],
        [3.0589, 0.1032, -0.158, 0.0074, 0.002],
        [7.4656, -2.7642, -0.1211, 0.0367],
        26.715,
        [5.4958, -2.9175, -0.0706, -0.0072],
        0.8412,
        [(23.1526, 0.4568), (22.9571, 0.243), (26.157, 0.1435)]
    ),
    heavy!(
        "I",
        53.0,
        126.9042,
        [4.3018, -1.4831, -0.1476, -0.0446, 0.0],
        [3.1452, 0.111, -0.1599, 0.005, 0.0043],
        [7.8237, -2.7062, -0.1384, 0.0415],
        33.176,
        [5.9393, -2.8672, -0.0372, 0.0074],
        0.8345,
        [(28.6095, 0.4721), (28.3065, 0.2543), (32.416, 0.1594)]
    ),
    heavy!(
        "Cs",
        55.0,
        132.9057,
        [4.38, -1.4644, -0.1278, -0.0622, 0.0],
        [3.1769, 0.1127, -0.1576, 0.0049, 0.0034],
        [7.9546, -2.6824, -0.1471, 0.0443],
        35.987,
        [6.1031, -2.8539, -0.0308, 0.0112],
        0.8314,
        [(30.9789, 0.4757), (30.6218, 0.2576), (35.137, 0.1651)]
    ),
    heavy!(
        "Gd",
        64.0,
        157.2499,
        [4.7369, -1.4476, -0.0598, -0.0855, 0.0],
        [3.3021, 0.1326, -0.1647, 0.0104, 0.0007],
        [8.4676, -2.5657, -0.1906, 0.0565],
        50.243,
        [6.7617, -2.8132, -0.0339, 0.0136],
        0.8186,
        [(43.0603, 0.4822), (42.356, 0.2682), (49.0, 0.1845)]
    ),
    heavy!(
        "Lu",
        71.0,
        174.9701,
        [5.0033, -1.5278, -0.0629, -0.0219, 0.0],
        [3.3808, 0.1554, -0.1719, 0.0138, -0.0015],
        [8.7943, -2.4689, -0.224, 0.064],
        63.32,
        [7.2079, -2.7799, -0.0367, 0.0165],
        0.8079,
        [(54.1988, 0.4817), (53.069, 0.2743), (61.736, 0.1939)]
    ),
    heavy!(
        "W",
        74.0,
        183.8504,
        [5.1107, -1.5572, -0.074, 0.0081, 0.0],
        [3.4147, 0.1643, -0.1801, 0.0114, 0.003],
        [8.9157, -2.4158, -0.2501, 0.0711],
        69.529,
        [7.3863, -2.7651, -0.0397, 0.0168],
        0.8033,
        [(59.483, 0.4801), (58.116, 0.2765), (67.764, 0.1972)]
    ),
    heavy!(
        "Pb",
        82.0,
        207.1999,
        [5.3839, -1.6419, -0.1535, 0.1235, 0.0],
        [3.4947, 0.182, -0.182, 0.0042, 0.0071],
        [9.1897, -2.2529, -0.3321, 0.0927],
        88.011,
        [7.827, -2.7226, -0.0452, 0.0211],
        0.7876,
        [(75.25, 0.4739), (73.039, 0.2822), (85.688, 0.2053)]
    ),
];

/// A material as atoms of each element per cubic millimetre times a barn, so that a cross section
/// in barns gives an attenuation per millimetre.
#[derive(Clone)]
pub struct Material {
    pub parts: Vec<(&'static Element, f64)>,
}

/// Interaction coefficients per millimetre.
#[derive(Clone, Copy, Default)]
pub struct Coefficients {
    pub absorption: f64,
    pub incoherent: f64,
    pub coherent: f64,
}

impl Coefficients {
    pub fn total(&self) -> f64 {
        self.absorption + self.incoherent + self.coherent
    }
}

impl Material {
    /// From atoms per formula unit and the density in g/cm³. None: an element it has no data for.
    pub fn new(atoms: &[(&str, f64)], density: f64) -> Option<Self> {
        let found: Option<Vec<(&'static Element, f64)>> =
            atoms.iter().map(|(s, n)| ELEMENTS.iter().find(|e| e.symbol == *s).map(|e| (e, *n))).collect();
        let found = found?;
        let weight: f64 = found.iter().map(|(e, n)| e.weight * n).sum();
        // Avogadro's number × 1e-24 cm² a barn, per cm, over 10 mm.
        let units = 0.602_214_076 * density / weight / 10.0;
        Some(Material { parts: found.into_iter().map(|(e, n)| (e, n * units)).collect() })
    }

    pub fn at(&self, kev: f64) -> Coefficients {
        let kev = kev.clamp(LOWEST_KEV, HIGHEST_KEV);
        self.parts.iter().fold(Coefficients::default(), |c, (e, n)| Coefficients {
            absorption: c.absorption + n * e.absorption(kev),
            incoherent: c.incoherent + n * e.incoherent(kev),
            coherent: c.coherent + n * e.coherent(kev),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Mass attenuation coefficients with coherent scattering, cm²/g, against the published
    /// values every radiology text tabulates.
    #[test]
    fn mass_attenuation_matches_the_published_tables() {
        let cases: [(&[(&str, f64)], f64, f64); 8] = [
            (&[("H", 2.0), ("O", 1.0)], 60.0, 0.2059),
            (&[("H", 2.0), ("O", 1.0)], 100.0, 0.1707),
            (&[("Al", 1.0)], 60.0, 0.2778),
            (&[("Cu", 1.0)], 60.0, 1.593),
            (&[("I", 1.0)], 50.0, 12.32),
            (&[("W", 1.0)], 100.0, 4.438),
            (&[("Pb", 1.0)], 100.0, 5.549),
            (&[("Gd", 1.0)], 60.0, 11.75),
        ];
        for (atoms, kev, expected) in cases {
            let found = Material::new(atoms, 1.0).unwrap().at(kev).total() * 10.0;
            assert!((found / expected - 1.0).abs() < 0.03, "{atoms:?} at {kev} keV: {found} for {expected}");
        }
    }
}
