//! Independent sparse solves for the diagonal blocks of the HB Jacobian.
use super::{ComplexGpLu, CscPattern, Jacobian, Result, SparseLuBackend, Z};
use crate::linear::{parallel_jobs, workers_for};

// Store the sums in row order so each worker can own a disjoint slice.
// Scatter to the fixed CSC pattern only once, after the last phase.
pub(super) struct MeanRows {
    offsets: Vec<usize>,
    csr_to_csc: Vec<usize>,
    sums: Vec<(f64, f64)>,
}

impl MeanRows {
    pub(super) fn new(pattern: &CscPattern, csr_to_csc: Vec<usize>) -> Self {
        let mut offsets = vec![0; pattern.n + 1];
        for &i in &pattern.row_idx {
            offsets[i + 1] += 1;
        }
        for i in 0..pattern.n {
            offsets[i + 1] += offsets[i];
        }
        Self {
            offsets,
            sums: vec![(0., 0.); csr_to_csc.len()],
            csr_to_csc,
        }
    }

    // Both Matrix rows and the target row are sorted by column. A target
    // slot belongs to column j exactly when it lies in that CSC interval.
    // Merge each stamp independently: G and C can change structure between
    // samples, and neither necessarily includes a probe or load border.
    fn accumulate(
        col_ptr: &[usize],
        slots: &[usize],
        entries: &[(usize, f64)],
        mut add: impl FnMut(usize, f64),
    ) {
        let mut pos = 0;
        for &(j, value) in entries {
            while pos < slots.len() && slots[pos] < col_ptr[j] {
                pos += 1;
            }
            if pos == slots.len() {
                break;
            }
            if slots[pos] < col_ptr[j + 1] {
                add(pos, value);
                pos += 1;
            }
        }
    }

    pub(super) fn compute(
        &mut self,
        workers: usize,
        pattern: &CscPattern,
        samples: &[Jacobian],
        mean: &mut Vec<(f64, f64)>,
    ) -> Result<()> {
        let offsets = &self.offsets;
        let slots = &self.csr_to_csc;
        let work = slots.len().saturating_mul(samples.len());
        let lanes = workers_for(workers.min(pattern.n), work, 8192);
        let height = pattern.n.div_ceil(lanes).max(1);
        let mut rest = self.sums.as_mut_slice();
        let jobs = (0..pattern.n).step_by(height).map(|first| {
            let end = (first + height).min(pattern.n);
            let (part, tail) =
                std::mem::take(&mut rest).split_at_mut(offsets[end] - offsets[first]);
            rest = tail;
            (first..end, part)
        });
        parallel_jobs(jobs, lanes, |(rows, sums)| {
            sums.fill((0., 0.));
            // Never split a phase reduction. In particular, start at +0
            // and visit the torus in its original lexicographic order.
            let base = offsets[rows.start];
            for (g, c) in samples {
                for i in rows.clone() {
                    let (a, b) = (offsets[i], offsets[i + 1]);
                    let row = &mut sums[a - base..b - base];
                    if i < g.dim() {
                        Self::accumulate(&pattern.col_ptr, &slots[a..b], g.row(i), |k, v| {
                            row[k].0 += v;
                        });
                    }
                    if i < c.dim() {
                        Self::accumulate(&pattern.col_ptr, &slots[a..b], c.row(i), |k, v| {
                            row[k].1 += v;
                        });
                    }
                }
            }
            Ok(())
        })?;
        mean.resize(slots.len(), (0., 0.));
        let n = samples.len() as f64;
        for (&dst, &(g, c)) in slots.iter().zip(&self.sums) {
            mean[dst] = (g / n, c / n);
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
pub(super) enum Operator {
    Forward,
    Adjoint,
}

impl Operator {
    pub(super) fn solve(self, lu: &ComplexGpLu, rhs: &mut [Z], work: &mut [Z]) {
        match self {
            Self::Forward => lu.solve(rhs, work),
            Self::Adjoint => {
                // The LU provides a plain transpose. Conjugate both sides to
                // apply the inverse Hermitian transpose, including wave terms.
                for z in rhs.iter_mut() {
                    *z = z.conj();
                }
                lu.solve_transpose(rhs, work);
                for z in rhs {
                    *z = z.conj();
                }
            }
        }
    }
}

// Each partition owns whole bands and one reusable permutation buffer.
// Neither pivot order nor any sum within a band depends on the worker count.
pub(super) struct BandSolves {
    dim: usize,
    pub(super) workers: usize,
}

impl BandSolves {
    pub(super) fn new(workers: usize, pattern: &CscPattern, bands: usize) -> Self {
        // Use the unfactored sparse entry count as a lower bound on work.
        // Small systems should not wake the pool at every GMRES product.
        let entries = pattern.row_idx.len().saturating_mul(bands);
        Self {
            dim: pattern.n,
            workers: workers_for(workers.min(bands), entries, 1024),
        }
    }

    // A band occupies one Vec in a real waveform spectrum and dim adjacent
    // complex entries in a conversion spectrum.
    pub(super) fn apply<T: Send>(
        &self,
        rhs: &mut [T],
        width: usize,
        work: &mut Vec<Z>,
        solve: impl Fn(usize, &mut [T], &mut [Z]) + Sync,
    ) {
        let count = rhs.len() / width;
        let lanes = self.workers.min(count).max(1);
        work.resize(self.dim * lanes, Z::default());
        let run = |start: usize, part: &mut [T], scratch: &mut [Z]| {
            for (i, band) in part.chunks_exact_mut(width).enumerate() {
                solve(start + i, band, scratch);
            }
        };
        if lanes == 1 {
            return run(0, rhs, work);
        }
        let mut rest = rhs;
        let mut start = 0;
        let jobs = work
            .chunks_exact_mut(self.dim)
            .enumerate()
            .map(|(i, scratch)| {
                let len = count / lanes + usize::from(i < count % lanes);
                let (part, tail) = std::mem::take(&mut rest).split_at_mut(len * width);
                rest = tail;
                let first = start;
                start += len;
                (first, part, scratch)
            });
        parallel_jobs(jobs, lanes, |(first, part, scratch)| {
            run(first, part, scratch);
            Ok(())
        })
        .expect("infallible harmonic block substitution");
    }
}
