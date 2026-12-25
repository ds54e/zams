//! Solve-local transform storage. A job owns a whole row, including both
//! sampling grids for a Jacobian slot. Only finished rows are committed.
use super::{fft, Result, TAU, Z};
use crate::linear::{parallel_indexed_jobs, workers_for, Matrix};

const MAX_BYTES: usize = 16 * 1024 * 1024;
const MAX_ROWS: usize = 256;

pub(in super::super) struct GridTransform {
    workers: usize,
    block: Vec<Z>,
    max_rows: usize,
}

impl GridTransform {
    pub(in super::super) fn new(workers: usize) -> Self {
        Self {
            workers,
            block: Vec::new(),
            max_rows: MAX_ROWS,
        }
    }

    // The two-tone solver budgets one pair of spectra at a time.
    pub(in super::super) fn single() -> Self {
        Self {
            max_rows: 1,
            ..Self::new(1)
        }
    }

    // Half the budget for the shared tile, half for descriptors, roots
    // and transform-local storage. Odd synthesis includes both its input
    // and output in width. No worker owns a second tile.
    fn capacity<T>(width: usize) -> usize {
        let bytes = width
            .saturating_mul(size_of::<Z>())
            .saturating_add(size_of::<(&mut [Z], T)>());
        (MAX_BYTES / 2 / bytes).min(MAX_ROWS)
    }

    pub(in super::super) fn run<T: Default + Send>(
        &mut self,
        count: usize,
        width: usize,
        transform: impl Fn(usize, &mut [Z]) -> Result<T> + Sync,
        mut commit: impl FnMut(usize, &[Z], &T),
    ) -> Result<()> {
        let rows = count.min(self.max_rows).min(Self::capacity::<T>(width));
        if count == 0 {
            return Ok(());
        }
        if rows == 0 {
            return Err(crate::error("HB transform row exceeds scratch limit"));
        }
        let len = rows * width;
        if self.block.len() < len {
            self.block = Vec::new();
            self.block = vec![Z::default(); len];
        }
        // A unit result (synthesis and QP) needs no heap storage. Dispatch
        // the disjoint row slices directly and publish them in order.
        let mut results = Vec::new();
        results.resize_with(rows, T::default);
        for start in (0..count).step_by(rows) {
            let count = rows.min(count - start);
            let active = &mut self.block[..count * width];
            let workers = workers_for(self.workers, count, (256 / width).max(1));
            let jobs = active.chunks_exact_mut(width).zip(&mut results);
            parallel_indexed_jobs(jobs, workers, |i, (bins, result)| {
                *result = transform(start + i, bins)?;
                Ok(())
            })?;
            for (i, (bins, result)) in active.chunks_exact(width).zip(&results).enumerate() {
                commit(start + i, bins, result);
            }
        }
        Ok(())
    }

    pub(in super::super) fn inverse(
        &mut self,
        dim: usize,
        n: usize,
        fill: impl Fn(usize, &mut [Z]) + Sync,
        mut commit: impl FnMut(usize, &[Z]),
    ) -> Result<()> {
        let roots = if n.is_power_of_two() {
            Vec::new()
        } else {
            (0..n)
                .map(|j| super::super::phase(TAU * j as f64 / n as f64))
                .collect()
        };
        self.run(
            dim,
            n + roots.len(),
            |row, scratch| {
                let (bins, output) = scratch.split_at_mut(n);
                bins.fill(Z::default());
                fill(row, bins);
                // Conjugation and butterflies can change even all-zero rows.
                if output.is_empty() {
                    fft(bins, true);
                } else {
                    direct(bins, output, &roots, true);
                }
                Ok(())
            },
            |row, scratch, ()| commit(row, &scratch[roots.len()..]),
        )
    }

    pub(in super::super) fn synthesize(&mut self, x: &[Vec<Z>], n: usize) -> Result<Vec<Vec<f64>>> {
        let dim = x[0].len();
        let mut states = vec![vec![0.; dim]; n];
        self.inverse(
            dim,
            n,
            |row, bins| {
                bins[0] = x[0][row];
                for (h, band) in x.iter().enumerate().skip(1) {
                    bins[h] = band[row];
                    bins[n - h] = band[row].conj();
                }
            },
            |row, bins| {
                for (state, z) in states.iter_mut().zip(bins) {
                    state[row] = z.re;
                }
            },
        )?;
        // Finite coefficients can overflow when the conjugate bins add.
        // Never pass such a bias to device Jacobians or noise callbacks.
        if states.iter().flatten().any(|v| !v.is_finite()) {
            return Err(crate::error("non-finite HB conversion bias"));
        }
        Ok(states)
    }
}

// Same DC subtraction, increasing input order and final normalization as
// fft's direct DFT. Advancing the root index avoids a division per term.
// Analysis needs only the retained prefix. Synthesis always writes all bins.
pub(super) fn direct(input: &[Z], output: &mut [Z], roots: &[Z], synthesis: bool) {
    let n = input.len();
    for (h, value) in output.iter_mut().enumerate() {
        let dc = if !synthesis && h != 0 {
            input[0]
        } else {
            Z::default()
        };
        let mut sum = Z::default();
        let mut j = 0;
        for &sample in input {
            sum += (sample - dc) * roots[j];
            j += h;
            if j >= n {
                j -= n;
            }
        }
        *value = if synthesis {
            sum
        } else {
            sum * (1. / n as f64)
        };
    }
}

// One fixed CSC coordinate per job. Cache the two CSR offsets separately,
// including the insertion point for an absent charge. A stamp can move at
// any phase, even when the number of entries stays the same.
#[derive(Default)]
pub(super) struct CsrToCscSlots {
    flow: usize,
    charge: usize,
}

impl CsrToCscSlots {
    pub(super) fn gather(&mut self, row: usize, col: usize, (g, c): &super::Jacobian) -> (Z, Z) {
        let read = |matrix: &Matrix, pos: &mut usize| {
            let entries = matrix.row(row);
            if let Some(&(j, value)) = entries.get(*pos) {
                if j == col {
                    return Z::new(value, 0.);
                }
            }
            if (*pos == 0 || entries.get(*pos - 1).is_some_and(|p| p.0 < col))
                && entries.get(*pos).is_none_or(|p| p.0 > col)
            {
                return Z::default();
            }
            match entries.binary_search_by_key(&col, |p| p.0) {
                Ok(i) => {
                    *pos = i;
                    Z::new(entries[i].1, 0.)
                }
                Err(i) => {
                    *pos = i;
                    Z::default()
                }
            }
        };
        (read(g, &mut self.flow), read(c, &mut self.charge))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn transform_scratch_is_bounded_across_workers_and_reused() -> Result<()> {
        // The largest refinement grid needs two spans per synthesis job.
        let width = 2 * 257 * 16;
        let rows = GridTransform::capacity::<()>(width);
        assert!((1..MAX_ROWS).contains(&rows));
        assert_eq!(GridTransform::capacity::<()>(usize::MAX), 0);
        let mut grid = GridTransform::new(20);
        let mut completed = 0;
        grid.run(
            2 * rows + 3,
            width,
            |i, bins| {
                bins[0].re = i as f64;
                Ok(())
            },
            |i, bins, ()| {
                assert_eq!(completed, i);
                assert_eq!(bins[0].re.to_bits(), (i as f64).to_bits());
                completed += 1;
            },
        )?;
        assert_eq!(completed, 2 * rows + 3);
        let bytes = grid.block.capacity() * size_of::<Z>()
            + rows * size_of::<(&mut [Z], ())>()
            + width / 2 * size_of::<Z>();
        assert!(bytes <= 16 * 1024 * 1024);
        let storage = grid.block.as_ptr();
        grid.run(17, 32, |_, _| Ok(()), |_, _, ()| {})?;
        assert_eq!(storage, grid.block.as_ptr());
        Ok(())
    }
}
