//! Direct solution of symmetric systems from plane meshes and chains: LDL^T within the matrix's
//! envelope (each row from its first entry to the diagonal), after a reverse Cuthill-McKee
//! ordering. No pivoting: for positive definite matrices, and for the mildly indefinite ones of
//! bent rods, where a vanishing pivot is reported.
use crate::{require, Result, SolverError};
use std::collections::BTreeMap;

pub struct Envelope {
    /// New place of each unknown.
    place: Vec<usize>,
    first: Vec<usize>,
    begin: Vec<usize>,
    value: Vec<f64>,
}

/// An order of `n` nodes in which neighbours stand near each other.
pub fn reverse_cuthill_mckee(n: usize, links: &[Vec<usize>]) -> Vec<usize> {
    let mut order = Vec::with_capacity(n);
    let mut seen = vec![false; n];
    let layer = |from: usize, seen: &mut Vec<bool>, order: &mut Vec<usize>| {
        let begin = order.len();
        seen[from] = true;
        order.push(from);
        let mut k = begin;
        while k < order.len() {
            let mut next: Vec<usize> = links[order[k]].iter().copied().filter(|&v| !seen[v]).collect();
            next.sort_unstable_by_key(|&v| (links[v].len(), v));
            next.dedup();
            for v in next {
                seen[v] = true;
                order.push(v);
            }
            k += 1;
        }
    };
    for start in 0..n {
        if seen[start] {
            continue;
        }
        // Begin at an end of the part: the last node found from anywhere, twice.
        let mut from = start;
        for _ in 0..2 {
            let (mut s, mut o) = (seen.clone(), vec![]);
            layer(from, &mut s, &mut o);
            from = o.last().copied().unwrap_or(from);
        }
        layer(from, &mut seen, &mut order);
    }
    order.reverse();
    order
}

impl Envelope {
    /// `rows[i]`: the entries of row i (both halves, or the lower one). `order`: the unknowns in the order of elimination.
    pub fn factor(rows: &[BTreeMap<usize, f64>], order: &[usize]) -> Result<Self> {
        let n = rows.len();
        require(order.len() == n, "envelope order")?;
        let mut place = vec![usize::MAX; n];
        for (k, &v) in order.iter().enumerate() {
            require(v < n && place[v] == usize::MAX, "envelope order")?;
            place[v] = k;
        }
        let mut first: Vec<usize> = (0..n).collect();
        for (i, row) in rows.iter().enumerate() {
            for &j in row.keys() {
                require(j < n, "envelope column")?;
                let (a, b) = (place[i].max(place[j]), place[i].min(place[j]));
                first[a] = first[a].min(b);
            }
        }
        let mut begin = vec![0; n + 1];
        for k in 0..n {
            begin[k + 1] = begin[k] + k + 1 - first[k];
        }
        require(begin[n] <= 60_000_000, "this system is too large for the direct solver: use larger elements")?;
        let mut value = vec![0.0; begin[n]];
        for (i, row) in rows.iter().enumerate() {
            for (&j, &v) in row {
                if place[j] <= place[i] {
                    value[begin[place[i]] + place[j] - first[place[i]]] = v;
                }
            }
        }
        let mut pivot = vec![0.0; n];
        for i in 0..n {
            let (fi, bi) = (first[i], begin[i]);
            let whole = value[bi + i - fi];
            let (done, rest) = value.split_at_mut(bi);
            let row = &mut rest[..=i - fi];
            for j in fi..i {
                let (fj, bj) = (first[j], begin[j]);
                let from = fi.max(fj);
                if from < j {
                    let s: f64 = row[from - fi..j - fi].iter().zip(&done[bj + from - fj..bj + j - fj]).map(|(a, b)| a * b).sum();
                    row[j - fi] -= s;
                }
            }
            let mut d = whole;
            for j in fi..i {
                let l = row[j - fi] / pivot[j];
                d -= l * row[j - fi];
                row[j - fi] = l;
            }
            if !(d.is_finite() && d.abs() > 1e-13 * whole.abs()) || d == 0.0 {
                return Err(SolverError::Singular("the part is not held firmly: it can move without resistance".into()));
            }
            pivot[i] = d;
            row[i - fi] = d;
        }
        Ok(Self { place, first, begin, value })
    }

    pub fn solve(&self, rhs: &[f64]) -> Result<Vec<f64>> {
        let n = self.place.len();
        require(rhs.len() == n, "envelope right-hand side")?;
        let mut x = vec![0.0; n];
        for (i, &p) in self.place.iter().enumerate() {
            x[p] = rhs[i];
        }
        let row = |i: usize| &self.value[self.begin[i]..self.begin[i + 1] - 1];
        for i in 0..n {
            let s: f64 = row(i).iter().zip(&x[self.first[i]..i]).map(|(l, v)| l * v).sum();
            x[i] -= s;
        }
        for i in 0..n {
            x[i] /= self.value[self.begin[i + 1] - 1];
        }
        for i in (0..n).rev() {
            let v = x[i];
            for (l, y) in row(i).iter().zip(&mut x[self.first[i]..i]) {
                *y -= l * v;
            }
        }
        let out: Vec<f64> = self.place.iter().map(|&p| x[p]).collect();
        require(out.iter().all(|v| v.is_finite()), "the direct solution is not finite")?;
        Ok(out)
    }
}
