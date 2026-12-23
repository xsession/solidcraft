//! What is left of a pulse after its source has ended is a sum of decaying sines, the same ones
//! everywhere. Found from the ports' voltages, they give the transform of the whole signal, to
//! infinite time, out of a short stretch of it: each sample of the last stretch gets a weight,
//! chosen so that for every one of these sines the weighted samples add up to its endless sum.
//! A closed metal box, which rings for tens of thousands of steps, then needs only a few.
use crate::Complex64;
use nalgebra::{DMatrix, DVector};

/// The most sines that are looked for.
const MOST: usize = 60;
/// Singular values under this share of the largest are rounding.
const FLOOR: f64 = 2.0e-5;

/// The sines in samples taken every `step` seconds: complex rates s, e^(s t), decaying.
pub fn rates(signals: &[&[f64]], step: f64) -> Option<Vec<Complex64>> {
    let n = signals.first()?.len();
    let l = n / 3;
    if l < 8 || signals.iter().any(|s| s.len() != n) {
        return None;
    }
    let mut square = DMatrix::<f64>::zeros(l + 1, l + 1);
    for s in signals {
        let top = s.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        if top <= 0.0 || !top.is_finite() {
            continue;
        }
        let rows = DMatrix::from_fn(n - l, l + 1, |i, j| s[i + j] / top);
        square += rows.tr_mul(&rows);
    }
    let eigen = square.symmetric_eigen();
    let mut order: Vec<usize> = (0..=l).collect();
    order.sort_by(|a, b| eigen.eigenvalues[*b].total_cmp(&eigen.eigenvalues[*a]));
    let top = eigen.eigenvalues[order[0]];
    if top.is_nan() || top <= 0.0 {
        return None;
    }
    let kept: Vec<usize> = order.into_iter().take(MOST).filter(|i| eigen.eigenvalues[*i] > top * FLOOR * FLOOR).collect();
    let v1 = DMatrix::from_fn(l, kept.len(), |i, j| eigen.eigenvectors[(i, kept[j])]);
    let v2 = DMatrix::from_fn(l, kept.len(), |i, j| eigen.eigenvectors[(i + 1, kept[j])]);
    let pencil = v1.svd(true, true).solve(&v2, 1e-10).ok()?;
    let found = pencil.complex_eigenvalues();
    // One that has not decayed at all over the stretch is held at a very slow decay.
    let slowest = 1.0 - 1e-3 / n as f64;
    Some(
        found
            .iter()
            .filter(|z| z.norm() > 1e-3 && z.norm() < 1.02)
            .map(|z| (if z.norm() > slowest { Complex64::from_polar(slowest, z.arg()) } else { *z }).ln() / step)
            .collect(),
    )
}

/// The sines' amplitudes in samples taken every `step`, by least squares.
pub fn amplitudes(samples: &[f64], step: f64, rates: &[Complex64]) -> Option<Vec<Complex64>> {
    let table = DMatrix::from_fn(samples.len(), rates.len(), |i, j| (rates[j] * (i as f64 * step)).exp());
    let right = DVector::from_iterator(samples.len(), samples.iter().map(|v| Complex64::new(*v, 0.0)));
    let found = table.svd(true, true).solve(&right, 1e-9).ok()?;
    Some(found.iter().copied().collect())
}

/// The share of the later half of the samples' amplitude the earlier half does not foretell.
pub fn surprise(samples: &[f64], step: f64) -> f64 {
    let half = samples.len() / 2;
    let foretold = || {
        let rates = rates(&[&samples[..half]], step)?;
        let a = amplitudes(&samples[..half], step, &rates)?;
        Some(unexplained(&samples[half..], half as f64 * step, step, &rates, &a))
    };
    foretold().unwrap_or(1.0)
}

/// The share of `samples`, the first of them `from` seconds in, that the sines do not explain.
pub fn unexplained(samples: &[f64], from: f64, step: f64, rates: &[Complex64], a: &[Complex64]) -> f64 {
    let (mut off, mut all) = (0.0, 0.0);
    for (i, v) in samples.iter().enumerate() {
        let t = from + i as f64 * step;
        let sum: f64 = rates.iter().zip(a).map(|(s, a)| (a * (s * t).exp()).re).sum();
        off += (v - sum).powi(2);
        all += v * v;
    }
    (off / all.max(1e-300)).sqrt()
}

/// The weights of `count` samples, `step` apart, for the transform at `hz`: ones that fade out,
/// and the smallest change to them that makes every sine's sum that of its endless signal.
pub fn weights(rates: &[Complex64], step: f64, count: usize, hz: f64) -> Vec<Complex64> {
    let turn = Complex64::new(0.0, -std::f64::consts::TAU * hz);
    let q: Vec<Complex64> = rates.iter().map(|s| ((s + turn) * step).exp()).collect();
    let fade: Vec<f64> = (0..count).map(|i| 0.5 + 0.5 * (std::f64::consts::PI * (i as f64 + 0.5) / count as f64).cos()).collect();
    let k = q.len();
    let mut table = DMatrix::<Complex64>::zeros(k, count);
    let mut miss = DVector::<Complex64>::zeros(k);
    for (m, q) in q.iter().enumerate() {
        let mut power = Complex64::new(1.0, 0.0);
        let mut sum = Complex64::new(0.0, 0.0);
        for (i, w) in fade.iter().enumerate() {
            table[(m, i)] = power;
            sum += power * w;
            power *= q;
        }
        miss[m] = (Complex64::new(1.0, 0.0) - q).inv() - sum;
    }
    // The rows' own products, with a little added: sines hardly told apart share their weight.
    let mut square = &table * table.adjoint();
    let trace: f64 = (0..k).map(|i| square[(i, i)].re).fold(0.0, f64::max);
    for i in 0..k {
        square[(i, i)] += Complex64::new(1e-11 * trace, 0.0);
    }
    let change = square.lu().solve(&miss).map(|x| table.adjoint() * x);
    fade.iter().enumerate().map(|(i, w)| Complex64::new(*w, 0.0) + change.as_ref().map_or(Complex64::new(0.0, 0.0), |c| c[i])).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_short_stretch_gives_the_endless_transform() {
        let tau = std::f64::consts::TAU;
        let step = 1.0 / 24.0e9;
        let sines = [(1.0, 1.10e9, 900.0), (0.6, 1.42e9, 3000.0), (0.3, 1.81e9, 200.0)];
        let parts: Vec<(Complex64, Complex64)> = sines
            .iter()
            .flat_map(|(a, f, q)| [1.0, -1.0].map(|s| (Complex64::new(a / 2.0, 0.3 * s), Complex64::new(-tau * f / (2.0 * q), s * tau * f))))
            .collect();
        let signal: Vec<f64> = (0..1400).map(|i| parts.iter().map(|(a, s)| (a * (s * (i as f64 * step)).exp()).re).sum()).collect();
        assert!(surprise(&signal[..700], step) < 1e-4);
        let found = rates(&[&signal[..700]], step).unwrap();
        for hz in [0.7e9, 1.1e9, 1.3e9, 1.8e9] {
            let turn = Complex64::new(0.0, -tau * hz);
            let exact: Complex64 = parts.iter().map(|(a, s)| a / (Complex64::new(1.0, 0.0) - ((s + turn) * step).exp())).sum();
            let mut sum: Complex64 = (0..700).map(|i| signal[i] * (turn * (i as f64 * step)).exp()).sum();
            let w = weights(&found, step, 700, hz);
            sum += (0..700).map(|i| signal[700 + i] * w[i] * (turn * ((700 + i) as f64 * step)).exp()).sum::<Complex64>();
            assert!((sum - exact).norm() < 2e-3 * exact.norm(), "{hz}: {sum} for {exact}");
        }
    }
}
