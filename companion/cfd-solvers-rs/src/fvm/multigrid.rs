//! Aggregation multigrid preconditioner for the pressure equation of the collocated flow
//! solver.
//!
//! The pressure operator is a weighted graph Laplacian plus a non-negative diagonal: cells
//! joined by faces with positive coefficients, and faces with a fixed boundary pressure adding
//! to their cell's diagonal. Cells are grouped into small aggregates of strongly coupled
//! neighbours and each aggregate becomes one unknown of the next coarser level. With
//! piecewise-constant transfer the Galerkin coarse operator has the same form (couplings
//! between aggregates summed, couplings inside one dropped), so levels are built the same way
//! down to a few dozen unknowns.
//!
//! One application is a V-cycle with a forward Gauss-Seidel sweep before and a backward sweep
//! after the coarse correction, and symmetric sweeps on the coarsest level: a symmetric,
//! positive definite operator, as conjugate gradients needs. The number of iterations then
//! hardly grows with the grid, where with a diagonal preconditioner it grows with the number
//! of cells along the domain.
//!
//! The sweeps run in order on one thread (ordered Gauss-Seidel needs fewer iterations than a
//! colour-by-colour sweep, and at the grids the studies use a parallel sweep gains nothing);
//! the residual and the operator itself run on several threads and give the same result on
//! any number of threads.
use super::PolyMesh;
use crate::{core::parallel_fill, require, Result};

/// A neighbour is strongly coupled when its weight is at least this share of the row's largest.
const STRONG: f64 = 0.25;
/// Stop coarsening at this many unknowns.
const COARSEST: usize = 48;
/// Stop when a level keeps more than this share of the finer level's unknowns.
const STALL: f64 = 0.8;
const MAX_LEVELS: usize = 24;
/// Symmetric Gauss-Seidel sweeps that stand in for an exact solve on the coarsest level.
const COARSEST_SWEEPS: usize = 24;
/// Unsmoothed aggregation undershoots the smooth error: scale the coarse correction up.
const COARSE_SCALE: f64 = 1.6;

/// Couplings by row, as built: row `i` couples to `columns[offsets[i]..offsets[i + 1]]` with
/// the same range of `weights` (the matrix entry is minus the weight). Listed both ways.
struct Graph {
    offsets: Vec<usize>,
    columns: Vec<usize>,
    weights: Vec<f64>,
    extra: Vec<f64>,
}

struct Level {
    offsets: Vec<usize>,
    columns: Vec<usize>,
    weights: Vec<f64>,
    /// The part of the diagonal that is not the row's couplings (fixed-pressure faces).
    extra: Vec<f64>,
    diagonal: Vec<f64>,
    /// Each unknown's unknown on the next coarser level; empty on the coarsest.
    aggregate: Vec<usize>,
}

impl Level {
    fn new(g: Graph) -> Result<Self> {
        let n = g.extra.len();
        require(
            g.offsets.len() == n + 1
                && g.offsets.first() == Some(&0)
                && g.offsets.last() == Some(&g.columns.len())
                && g.offsets.windows(2).all(|w| w[0] <= w[1])
                && g.columns.len() == g.weights.len()
                && g.columns.iter().all(|&j| j < n)
                && g.weights.iter().all(|w| w.is_finite() && *w >= 0.0)
                && g.extra.iter().all(|w| w.is_finite() && *w >= 0.0),
            "multigrid coupling",
        )?;
        let diagonal = (0..n).map(|i| g.extra[i] + g.weights[g.offsets[i]..g.offsets[i + 1]].iter().sum::<f64>()).collect();
        Ok(Self { offsets: g.offsets, columns: g.columns, weights: g.weights, extra: g.extra, diagonal, aggregate: Vec::new() })
    }

    fn len(&self) -> usize {
        self.diagonal.len()
    }

    fn row(&self, i: usize) -> std::ops::Range<usize> {
        self.offsets[i]..self.offsets[i + 1]
    }

    /// Groups the unknowns into aggregates: each unknown's aggregate, and how many.
    fn coarsen(&self) -> (Vec<usize>, usize) {
        const NONE: usize = usize::MAX;
        let n = self.len();
        let threshold: Vec<f64> = (0..n).map(|i| STRONG * self.weights[self.row(i)].iter().fold(0.0, |a: f64, &w| a.max(w))).collect();
        let strong = |i: usize, k: usize| self.weights[k] > 0.0 && self.weights[k] >= threshold[i];
        let mut aggregate = vec![NONE; n];
        let mut count = 0;
        // A free unknown whose strong neighbours are all free starts an aggregate with them.
        for i in 0..n {
            if aggregate[i] != NONE || self.row(i).any(|k| strong(i, k) && aggregate[self.columns[k]] != NONE) {
                continue;
            }
            aggregate[i] = count;
            for k in self.row(i) {
                if strong(i, k) {
                    aggregate[self.columns[k]] = count;
                }
            }
            count += 1;
        }
        // The rest join the aggregate they are most strongly coupled to.
        let first = aggregate.clone();
        for i in 0..n {
            if aggregate[i] != NONE {
                continue;
            }
            let mut best = (0.0, NONE);
            for k in self.row(i) {
                let a = first[self.columns[k]];
                if strong(i, k) && a != NONE && self.weights[k] > best.0 {
                    best = (self.weights[k], a);
                }
            }
            aggregate[i] = best.1;
        }
        // Whatever is still free forms aggregates of its own.
        for i in 0..n {
            if aggregate[i] != NONE {
                continue;
            }
            aggregate[i] = count;
            for k in self.row(i) {
                let j = self.columns[k];
                if strong(i, k) && aggregate[j] == NONE {
                    aggregate[j] = count;
                }
            }
            count += 1;
        }
        (aggregate, count)
    }

    /// The Galerkin coarse graph of `aggregate` (`count` aggregates).
    fn coarse(&self, aggregate: &[usize], count: usize) -> Graph {
        let mut start = vec![0usize; count + 1];
        for &a in aggregate {
            start[a + 1] += 1;
        }
        for a in 0..count {
            start[a + 1] += start[a];
        }
        let mut fill = start.clone();
        let mut members = vec![0usize; aggregate.len()];
        for (i, &a) in aggregate.iter().enumerate() {
            members[fill[a]] = i;
            fill[a] += 1;
        }
        const NONE: usize = usize::MAX;
        let mut slot = vec![NONE; count];
        let mut offsets = Vec::with_capacity(count + 1);
        let mut columns = Vec::new();
        let mut weights: Vec<f64> = Vec::new();
        let mut extra = vec![0.0; count];
        offsets.push(0);
        for a in 0..count {
            let row_start = columns.len();
            for &i in &members[start[a]..start[a + 1]] {
                extra[a] += self.extra[i];
                for k in self.row(i) {
                    let b = aggregate[self.columns[k]];
                    if b == a {
                        continue;
                    }
                    if slot[b] == NONE || slot[b] < row_start {
                        slot[b] = columns.len();
                        columns.push(b);
                        weights.push(self.weights[k]);
                    } else {
                        weights[slot[b]] += self.weights[k];
                    }
                }
            }
            offsets.push(columns.len());
        }
        Graph { offsets, columns, weights, extra }
    }

    fn forward_sweep(&self, b: &[f64], x: &mut [f64]) {
        for i in 0..self.len() {
            self.relax(i, b, x);
        }
    }

    fn backward_sweep(&self, b: &[f64], x: &mut [f64]) {
        for i in (0..self.len()).rev() {
            self.relax(i, b, x);
        }
    }

    fn relax(&self, i: usize, b: &[f64], x: &mut [f64]) {
        let d = self.diagonal[i];
        if d <= 0.0 {
            return;
        }
        let mut sum = b[i];
        for k in self.row(i) {
            sum += self.weights[k] * x[self.columns[k]];
        }
        x[i] = sum / d;
    }

    /// Row `i` of `A x`.
    fn product_row(&self, i: usize, x: &[f64]) -> f64 {
        let mut ax = self.diagonal[i] * x[i];
        for k in self.row(i) {
            ax -= self.weights[k] * x[self.columns[k]];
        }
        ax
    }

    fn residual(&self, b: &[f64], x: &[f64], r: &mut [f64]) {
        parallel_fill(r, |i, v| *v = b[i] - self.product_row(i, x));
    }
}

/// The multigrid hierarchy of one pressure operator.
pub struct PressureMultigrid {
    levels: Vec<Level>,
}

impl PressureMultigrid {
    /// The hierarchy of the operator whose face coefficients are `coefficients` (one per face;
    /// a face with a coefficient ≤ 0 couples nothing, a boundary face adds to its cell's
    /// diagonal), as the collocated solver applies it.
    pub fn new(mesh: &PolyMesh, coefficients: &[f64]) -> Result<Self> {
        require(coefficients.len() == mesh.face_count(), "multigrid coefficient size")?;
        require(coefficients.iter().all(|c| c.is_finite()), "nonfinite pressure coefficient")?;
        let n = mesh.cell_count();
        let faces = mesh.faces();
        let mut offsets = Vec::with_capacity(n + 1);
        let mut columns = Vec::with_capacity(6 * n);
        let mut weights = Vec::with_capacity(6 * n);
        let mut extra = vec![0.0; n];
        offsets.push(0);
        for (c, cell_faces) in mesh.cell_faces().iter().enumerate() {
            for &fi in cell_faces {
                let (Some(f), Some(&w)) = (faces.get(fi), coefficients.get(fi)) else {
                    continue;
                };
                if w <= 0.0 {
                    continue;
                }
                match f.neighbour {
                    Some(nb) => {
                        columns.push(if f.owner == c { nb } else { f.owner });
                        weights.push(w);
                    }
                    None => extra[c] += w,
                }
            }
            offsets.push(columns.len());
        }
        Self::from_rows(offsets, columns, weights, extra)
    }

    /// The hierarchy of a symmetric operator given by rows: row `i` couples to
    /// `columns[offsets[i]..offsets[i + 1]]` with those `weights` (the matrix entry is minus the
    /// weight; each coupling listed both ways), and `extra` adds to the diagonal.
    pub fn from_rows(offsets: Vec<usize>, columns: Vec<usize>, weights: Vec<f64>, extra: Vec<f64>) -> Result<Self> {
        let mut levels = vec![Level::new(Graph { offsets, columns, weights, extra })?];
        while levels.len() < MAX_LEVELS {
            let Some(last) = levels.last_mut() else {
                break;
            };
            let n = last.len();
            if n <= COARSEST {
                break;
            }
            let (aggregate, count) = last.coarsen();
            if count as f64 > STALL * n as f64 || count == 0 {
                break;
            }
            let next = Level::new(last.coarse(&aggregate, count))?;
            last.aggregate = aggregate;
            levels.push(next);
        }
        Ok(Self { levels })
    }

    /// `out = A x` with the operator the hierarchy was built for, as the solver's own face
    /// loop computes it up to rounding, from the fine level's compact rows.
    pub fn apply_operator(&self, x: &[f64], out: &mut [f64]) -> Result<()> {
        let Some(fine) = self.levels.first() else {
            return Err(crate::SolverError::InvalidInput("empty multigrid".into()));
        };
        require(fine.len() == x.len() && out.len() == x.len(), "multigrid operator size")?;
        parallel_fill(out, |i, v| *v = fine.product_row(i, x));
        Ok(())
    }

    /// How many levels the hierarchy has (1: no coarsening).
    pub fn level_count(&self) -> usize {
        self.levels.len()
    }

    fn cycle(&self, level: usize, b: &[f64], x: &mut [f64]) {
        let Some(l) = self.levels.get(level) else {
            return;
        };
        x.iter_mut().for_each(|v| *v = 0.0);
        let Some(coarse) = self.levels.get(level + 1).filter(|_| !l.aggregate.is_empty()) else {
            for _ in 0..COARSEST_SWEEPS {
                l.forward_sweep(b, x);
                l.backward_sweep(b, x);
            }
            return;
        };
        l.forward_sweep(b, x);
        let mut r = vec![0.0; l.len()];
        l.residual(b, x, &mut r);
        let mut rc = vec![0.0; coarse.len()];
        for (i, &a) in l.aggregate.iter().enumerate() {
            rc[a] += r[i];
        }
        let mut xc = vec![0.0; coarse.len()];
        self.cycle(level + 1, &rc, &mut xc);
        parallel_fill(x, |i, v| *v += COARSE_SCALE * xc[l.aggregate[i]]);
        l.backward_sweep(b, x);
    }
}

impl crate::core::Preconditioner for PressureMultigrid {
    fn apply(&self, r: &[f64], z: &mut [f64]) -> Result<()> {
        let Some(fine) = self.levels.first() else {
            return Err(crate::SolverError::InvalidInput("empty multigrid".into()));
        };
        require(fine.len() == r.len() && z.len() == r.len(), "multigrid size")?;
        self.cycle(0, r, z);
        Ok(())
    }
}
