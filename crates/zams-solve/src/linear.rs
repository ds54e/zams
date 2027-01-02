//! Sparse assembly, pivoted direct solves and bordered block elimination.
pub(crate) mod amg_pcg;
pub mod complex_ldl;
pub use zams_lin::linear::factor_trait;
pub use zams_lin::linear::ldl_railless;
#[cfg(test)]
use zams_lin::linear::two_prod_err;
pub use zams_lin::linear::Csc;
pub(crate) use zams_lin::linear::{
    all_finite, compensated_row, rank_threshold, residual_row, schur_warning_threshold,
    symmetric_jacobi, two_sum, weak_reference_warning,
};
use zams_lin::linear::{
    strong_branch, subtract_product, visit_components, visit_weak_islands, weak_shunt_limit,
};
pub mod noise_stream;
mod partition;
#[cfg(test)]
mod pex_tests;
pub(crate) use partition::partition_candidate;
mod transpose;
mod weak_partition;
use crate::sparse_lu::mixed_precision::{PxConfig, PxFactor};
pub use crate::sparse_lu::mixed_precision::{PxDecision, PxFallback, PxReport};
pub use crate::sparse_lu::ordering::{OrderingPolicy, OrderingSelection};
use crate::sparse_lu::{CscPattern, HelixLu, LuStats, RefactorStatus};
use crate::{error, Result};
use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};
use std::sync::atomic::{AtomicBool, AtomicPtr, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, OnceLock};
use std::time::{Duration, Instant};
pub use transpose::{solve_transpose, LinearLu};

pub(crate) const CHUNK_ROWS: usize = 2048;
pub(crate) const CHUNK_CSC: usize = 4096;
pub(crate) const DENSE_MAX: usize = 32;

// At most 32 disjoint residual slices, including the short last slice.
// Row boundaries depend only on the block dimension.
const PAR_RESIDUAL_ROWS: usize = 4096;
const RESIDUAL_PARTS: usize = 32;

fn residual_chunk(n: usize) -> usize {
    n.div_ceil(RESIDUAL_PARTS).max(256)
}

#[inline]
fn plain_exceeds(r: f64, scale: f64, tau: f64) -> bool {
    // Strict inequality avoids a division except at ties and failures.
    let limit = tau * scale;
    if r < limit && limit <= f64::MAX {
        return false;
    }
    !r.is_finite()
        || !scale.is_finite()
        || (scale > ETA_FLOOR && (!limit.is_finite() || r / scale > tau))
}

#[inline]
fn packed_entries<'a>(
    row: &'a [(usize, f64)],
    values: &'a [f64],
) -> impl Iterator<Item = (usize, f64)> + 'a {
    row.iter().zip(values).map(|(&(j, _), &a)| (j, a))
}

#[cold]
fn compensated_row_exceeds(
    row: &[(usize, f64)],
    values: &[f64],
    x: &[f64],
    rhs: f64,
    tau: f64,
) -> bool {
    let (r, scale, _) = compensated_row(packed_entries(row, values), x, rhs);
    !r.is_finite() || !scale.is_finite() || (scale > ETA_FLOOR && r.abs() / scale > tau)
}

#[derive(Clone, Debug)]
pub struct Matrix {
    rows: Vec<Vec<(usize, f64)>>,
    flat: Option<FlatRows>,
}
#[derive(Clone, Debug)]
struct FlatRows {
    // Allocated only on full rank verification. Clones can share this
    // identity until either copy grants mutable access to its entries.
    rank_stamp: OnceLock<Arc<()>>,
    offsets: std::sync::Arc<[usize]>,
    entries: Vec<(usize, f64)>,
}

impl zams_lin::linear::RowMatrix for Matrix {
    fn dim(&self) -> usize {
        self.dim()
    }
    fn nnz(&self) -> usize {
        self.nnz()
    }
    fn row(&self, i: usize) -> &[(usize, f64)] {
        self.row(i)
    }
}
impl Matrix {
    pub fn new(n: usize) -> Self {
        Self {
            rows: vec![vec![]; n],
            flat: None,
        }
    }
    pub fn dim(&self) -> usize {
        self.flat
            .as_ref()
            .map_or(self.rows.len(), |f| f.offsets.len() - 1)
    }
    pub fn nnz(&self) -> usize {
        self.flat
            .as_ref()
            .map_or_else(|| self.rows.iter().map(Vec::len).sum(), |f| f.entries.len())
    }
    pub fn row(&self, i: usize) -> &[(usize, f64)] {
        if let Some(f) = &self.flat {
            &f.entries[f.offsets[i]..f.offsets[i + 1]]
        } else {
            &self.rows[i]
        }
    }
    fn rows(&self) -> impl Iterator<Item = &[(usize, f64)]> {
        (0..self.dim()).map(|i| self.row(i))
    }

    // Public stamps can name a column beyond the square solve domain.
    // Rows are sorted, so only their final coordinates need checking.
    fn columns_in_bounds(&self) -> bool {
        let n = self.dim();
        self.rows()
            .all(|row| row.last().is_none_or(|&(j, _)| j < n))
    }

    // Keep both slice bounds in the caller's short-row loop.
    #[inline(always)]
    fn packed_row<'a>(&self, i: usize, values: &mut &'a [f64]) -> (&[(usize, f64)], &'a [f64]) {
        if let Some(flat) = &self.flat {
            let slots = flat.offsets[i]..flat.offsets[i + 1];
            return (&flat.entries[slots.clone()], &values[slots]);
        }
        let row = &self.rows[i];
        let (coefficients, rest) = values.split_at(row.len());
        *values = rest;
        (row, coefficients)
    }
    pub(crate) fn same_pattern(&self, other: &Self) -> bool {
        self.dim() == other.dim()
            && self
                .rows()
                .zip(other.rows())
                .all(|(a, b)| a.iter().map(|e| e.0).eq(b.iter().map(|e| e.0)))
    }

    // Refresh a cached snapshot including the rank certificate. Copy the
    // coordinates too, so no pattern assumption survives a topology change.
    pub(crate) fn refresh_stamp(&mut self, other: &Self) {
        if let (Some(dst), Some(src)) = (&mut self.flat, &other.flat) {
            dst.entries.clone_from(&src.entries);
            dst.offsets.clone_from(&src.offsets);
            dst.rank_stamp = src.rank_stamp.clone();
        } else {
            *self = other.clone();
        }
    }

    pub(crate) fn copy_values(&mut self, other: &Self) {
        debug_assert!(self.same_pattern(other));
        if let Some(flat) = &mut self.flat {
            flat.rank_stamp.take();
            if let Some(src) = &other.flat {
                flat.entries.copy_from_slice(&src.entries);
                return;
            }
            for (dst, src) in flat.entries.iter_mut().zip(other.rows().flatten()) {
                dst.1 = src.1;
            }
        } else {
            for (dst, src) in self.rows.iter_mut().zip(other.rows()) {
                dst.copy_from_slice(src);
            }
        }
    }

    // Each column of the transpose is already one sorted Matrix row.
    pub(crate) fn from_transposed_csc(pattern: CscPattern, values: Vec<f64>, packed: bool) -> Self {
        let mut entries = pattern.row_idx.into_iter().zip(values);
        if packed {
            return Self {
                rows: Vec::new(),
                flat: Some(FlatRows {
                    rank_stamp: OnceLock::new(),
                    offsets: pattern.col_ptr.into(),
                    entries: entries.collect(),
                }),
            };
        }
        let rows = pattern
            .col_ptr
            .windows(2)
            .map(|p| entries.by_ref().take(p[1] - p[0]).collect())
            .collect();
        Self { rows, flat: None }
    }
    // Copy complete, already sorted patterns without allocating a Vec per row.
    pub(crate) fn frozen_pattern<'a>(n: usize, row: impl Fn(usize) -> &'a [(usize, f64)]) -> Self {
        let mut offsets = Vec::with_capacity(n + 1);
        offsets.push(0);
        for i in 0..n {
            offsets.push(offsets[i] + row(i).len());
        }
        let mut entries = Vec::with_capacity(offsets[n]);
        for i in 0..n {
            entries.extend(row(i).iter().map(|&(j, _)| (j, 1.)));
        }
        Self {
            rows: Vec::new(),
            flat: Some(FlatRows {
                rank_stamp: OnceLock::new(),
                offsets: offsets.into(),
                entries,
            }),
        }
    }
    #[inline]
    pub(crate) fn row_is_empty(&self, i: usize) -> bool {
        if let Some(flat) = &self.flat {
            flat.offsets[i] == flat.offsets[i + 1]
        } else {
            self.rows[i].is_empty()
        }
    }
    pub(crate) fn freeze(&mut self) {
        if self.flat.is_some() {
            return;
        }
        let mut offsets = Vec::with_capacity(self.rows.len() + 1);
        offsets.push(0);
        for row in &self.rows {
            offsets.push(offsets.last().unwrap() + row.len());
        }
        let mut entries = Vec::with_capacity(offsets[self.rows.len()]);
        for row in std::mem::take(&mut self.rows) {
            entries.extend(row);
        }
        self.flat = Some(FlatRows {
            rank_stamp: OnceLock::new(),
            offsets: offsets.into(),
            entries,
        });
    }
    pub(crate) fn slot(&self, i: usize, j: usize) -> usize {
        self.row_slots(i).start + self.row(i).binary_search_by_key(&j, |p| p.0).unwrap()
    }
    pub(crate) fn checked_entry_mut(&mut self, i: usize, j: usize) -> Option<&mut f64> {
        let flat = self.flat.as_mut()?;
        flat.rank_stamp.take();
        let row = flat
            .entries
            .get_mut(*flat.offsets.get(i)?..*flat.offsets.get(i + 1)?)?;
        let index = row.binary_search_by_key(&j, |p| p.0).ok()?;
        Some(&mut row[index].1)
    }
    pub(crate) fn column_at(&self, slot: usize) -> usize {
        self.flat.as_ref().unwrap().entries[slot].0
    }
    pub(crate) fn row_slots(&self, row: usize) -> std::ops::Range<usize> {
        let offsets = &self.flat.as_ref().unwrap().offsets;
        offsets[row]..offsets[row + 1]
    }
    pub(crate) fn value_bits(&self) -> impl ExactSizeIterator<Item = u64> + '_ {
        self.flat
            .as_ref()
            .unwrap()
            .entries
            .iter()
            .map(|(_, v)| v.to_bits())
    }
    pub(crate) fn entries_mut(&mut self) -> &mut [(usize, f64)] {
        let flat = self.flat.as_mut().unwrap();
        flat.rank_stamp.take();
        &mut flat.entries
    }
    // A packed capacitance matrix can acquire new coordinates when a
    // device is stamped into a copy or an ideal short merges two rows.
    fn unpack(&mut self) {
        if let Some(flat) = self.flat.take() {
            self.rows = flat
                .offsets
                .windows(2)
                .map(|r| flat.entries[r[0]..r[1]].to_vec())
                .collect();
        }
    }
    pub fn add(&mut self, i: usize, j: usize, v: f64) {
        if v == 0. {
            return;
        }
        if self.flat.is_some() {
            if let Some(entry) = self.checked_entry_mut(i, j) {
                *entry += v;
                return;
            }
            self.unpack();
        }
        zams_lin::linear::add_entry(&mut self.rows[i], j, v);
    }
    pub fn get(&self, i: usize, j: usize) -> f64 {
        let row = self.row(i);
        row.binary_search_by_key(&j, |p| p.0)
            .map_or(0., |k| row[k].1)
    }
    pub fn product(&self, x: &[f64]) -> Vec<f64> {
        self.product_rows(x).collect()
    }
    pub(crate) fn product_rows<'a>(&'a self, x: &'a [f64]) -> impl Iterator<Item = f64> + 'a {
        self.rows()
            .map(move |r| r.iter().map(|&(j, v)| v * x[j]).sum())
    }
    // Keep the CSR sum's -0 identity and left-to-right rounding. These
    // rows dominate the boundary operator after passive elimination.
    #[inline]
    pub(crate) fn boundary_product(&self, row: usize, x: &[f64]) -> f64 {
        let term = |&(j, v): &(usize, f64)| v * x[j];
        match self.row(row) {
            [] => -0.,
            [a] => term(a),
            [a, b] => term(a) + term(b),
            [a, b, c] => term(a) + term(b) + term(c),
            [a, b, c, d] => term(a) + term(b) + term(c) + term(d),
            entries => {
                let (groups, tail) = entries.as_chunks::<4>();
                let mut sum = -0.;
                for [a, b, c, d] in groups {
                    sum += term(a);
                    sum += term(b);
                    sum += term(c);
                    sum += term(d);
                }
                tail.iter().fold(sum, |s, e| s + term(e))
            }
        }
    }
    pub(crate) fn product_workers(&self, workers: usize) -> usize {
        if workers <= 1 || self.dim() <= 4 * CHUNK_ROWS {
            return 1;
        }
        linear_workers(workers, self.nnz())
    }
    pub(crate) fn product_into(&self, x: &[f64], out: &mut [f64], workers: usize) -> Result<()> {
        assert_eq!(out.len(), self.dim());
        // A short RC row costs only a handful of multiplies. Amortize
        // dispatch over more rows than the per-device LTE stencils.
        let workers = self.product_workers(workers);
        parallel_chunks(out, 4 * CHUNK_ROWS, workers, |start, rows| {
            for (i, value) in rows.iter_mut().enumerate() {
                *value = self.boundary_product(start + i, x);
            }
        })
    }
    // Rebuild a numeric submatrix, retaining storage for repeated block solves.
    pub(crate) fn reset_rows(&mut self, n: usize) {
        debug_assert!(self.flat.is_none());
        self.rows.resize_with(n, Vec::new);
        for row in &mut self.rows {
            row.clear();
        }
    }
    // A block permutation can reorder columns but cannot alias them.
    pub(crate) fn gather_block_row(&mut self, i: usize, row: &[(usize, f64)], local: &[usize]) {
        let dst = &mut self.rows[i];
        debug_assert!(dst.is_empty());
        // Most mesh stencils survive the restriction intact. Bound the
        // reservation for a long rail with few entries in this block.
        dst.reserve(row.len().min(8));
        dst.extend(
            row.iter()
                .filter_map(|&(j, v)| (local[j] != usize::MAX && v != 0.).then_some((local[j], v))),
        );
        if !dst.is_sorted_by_key(|p| p.0) {
            dst.sort_unstable_by_key(|p| p.0);
        }
    }
    pub(crate) fn replace_row(&mut self, i: usize, row: Vec<(usize, f64)>) {
        self.unpack();
        self.rows[i] = row
    }
    pub(crate) fn add_scaled(&mut self, other: &Self, f: f64) {
        for (i, row) in other.rows().enumerate() {
            for &(j, v) in row {
                self.add(i, j, f * v)
            }
        }
    }
    pub(crate) fn ldl_residual(&self, x: &[f64], b: &[f64], workers: usize) -> (f64, f64) {
        let c = self.residual_check(x, b, None, |_, v| v, workers);
        (c.eta, c.relative())
    }
    /// Invalid dimensions or non-finite solutions have unbounded error.
    pub fn backward_error(&self, x: &[f64], b: &[f64]) -> f64 {
        if x.len() != self.dim()
            || b.len() != self.dim()
            || !all_finite(x)
            || !self.columns_in_bounds()
        {
            return f64::INFINITY;
        }
        self.residual_check(x, b, None, |_, v| v, 1).eta
    }

    #[cfg(test)]
    pub(crate) fn backward_error_values(&self, values: &[f64], x: &[f64], b: &[f64]) -> f64 {
        self.residual_check(x, b, None, |s, _| values[s], 1).eta
    }

    /// Measure long rows with compensation. Short rows must either all
    /// pass the ordinary screen or all pass with compensation.
    pub(crate) fn backward_error_exceeds(
        &self,
        values: &[f64],
        x: &[f64],
        b: &[f64],
        tau: f64,
    ) -> bool {
        !tau.is_finite()
            || tau < 0.
            || !all_finite(x)
            || (self.packed_screen::<false>(values, x, 0, b, tau)
                && self.retry_packed_error(values, x, b, tau))
    }

    /// A corrected trial must pass the compensated test even when the
    /// ordinary dot product happens to round the residual down.
    pub(crate) fn compensated_error_exceeds(
        &self,
        values: &[f64],
        x: &[f64],
        b: &[f64],
        tau: f64,
    ) -> bool {
        !tau.is_finite()
            || tau < 0.
            || !all_finite(x)
            || self.packed_screen::<true>(values, x, 0, b, tau)
    }

    /// A failed ordinary screen requests full compensated measurement.
    /// A failed trial requests the residual for another correction.
    pub(crate) fn interior_screen_failed<const TRIAL: bool>(
        &self,
        values: &[f64],
        x: &[f64],
        b: &[f64],
        tau: f64,
        workers: usize,
    ) -> bool {
        #[cfg(any(test, feature = "profiling-counters"))]
        let _phase = crate::profiling::Phase::Residual.enter();
        assert_eq!(b.len(), self.dim());
        debug_assert_eq!(values.len(), self.nnz());
        if b.len() < PAR_RESIDUAL_ROWS || self.flat.is_none() {
            return if TRIAL {
                self.compensated_error_exceeds(values, x, b, tau)
            } else {
                self.backward_error_exceeds(values, x, b, tau)
            };
        }
        if !tau.is_finite() || tau < 0. || !all_finite(x) {
            return true;
        }
        let size = residual_chunk(b.len());
        let mut failed = [false; RESIDUAL_PARTS];
        let jobs = b.chunks(size).zip(&mut failed);
        parallel_indexed_jobs(jobs, workers, |chunk, (rhs, fail)| {
            *fail = self.packed_screen::<TRIAL>(values, x, chunk * size, rhs, tau);
            Ok(())
        })
        .expect("infallible packed row checks");
        // A failure in any chunk requires compensation across the entire
        // block. Refinement writes the residual in that same pass.
        failed.into_iter().any(|f| f)
    }

    fn packed_screen<const TRIAL: bool>(
        &self,
        values: &[f64],
        x: &[f64],
        start: usize,
        b: &[f64],
        tau: f64,
    ) -> bool {
        self.any_packed_row(values, start, b, |row, coefficients, rhs| {
            // A long dot product can lose more than the entire tolerance.
            if row.len() > DENSE_MAX {
                return compensated_row_exceeds(row, coefficients, x, rhs, tau);
            }
            let mut sum = if TRIAL { rhs } else { 0. };
            let mut scale = rhs.abs();
            for (j, a) in packed_entries(row, coefficients) {
                let term = a * x[j];
                if TRIAL {
                    sum -= term;
                } else {
                    sum += term;
                }
                scale += term.abs();
            }
            let r = if TRIAL { sum } else { rhs - sum }.abs();
            if TRIAL {
                // sum matches the high part of compensated_row. For short
                // rows above ETA_FLOOR each sum and product error is at
                // most eps * scale (see measure_rows). Half the tolerance
                // covers 4*n such errors, including rounding of the tail
                // and final ratio. Retry extreme and close rows.
                if scale <= f64::MAX / 4.
                    && tau >= 8. * DENSE_MAX as f64 * f64::EPSILON
                    && r <= (0.5 * tau) * scale
                {
                    return false;
                }
                compensated_row_exceeds(row, coefficients, x, rhs, tau)
            } else {
                plain_exceeds(r, scale, tau)
            }
        })
    }

    #[cold]
    fn retry_packed_error(&self, values: &[f64], x: &[f64], b: &[f64], tau: f64) -> bool {
        self.any_packed_row(values, 0, b, |row, coefficients, rhs| {
            compensated_row_exceeds(row, coefficients, x, rhs, tau)
        })
    }

    // Choose the storage layout once per pass. On frozen blocks each
    // pair of adjacent offsets bounds both slices of a short row.
    #[inline]
    fn any_packed_row(
        &self,
        mut values: &[f64],
        start: usize,
        b: &[f64],
        mut exceeds: impl FnMut(&[(usize, f64)], &[f64], f64) -> bool,
    ) -> bool {
        if let Some(flat) = &self.flat {
            return flat.offsets[start..].windows(2).zip(b).any(|(w, &rhs)| {
                let slots = w[0]..w[1];
                exceeds(&flat.entries[slots.clone()], &values[slots], rhs)
            });
        }
        debug_assert_eq!(start, 0);
        self.rows.iter().zip(b).any(|(row, &rhs)| {
            let (coefficients, rest) = values.split_at(row.len());
            values = rest;
            exceeds(row, coefficients, rhs)
        })
    }

    #[cfg(test)]
    pub(crate) fn compensated_residual_values(
        &self,
        values: &[f64],
        x: &[f64],
        b: &[f64],
        residual: &mut [f64],
    ) -> f64 {
        self.interior_residual(values, x, b, residual, None, 1).1
    }

    /// Return the ordinary screen (when requested) and the compensated
    /// backward error. Read packed values, as the matrix may hold another k.
    pub(crate) fn interior_residual(
        &self,
        values: &[f64],
        x: &[f64],
        b: &[f64],
        residual: &mut [f64],
        screen: Option<f64>,
        workers: usize,
    ) -> (bool, f64) {
        #[cfg(any(test, feature = "profiling-counters"))]
        let _phase = crate::profiling::Phase::Residual.enter();
        debug_assert_eq!(values.len(), self.nnz());
        assert_eq!(b.len(), self.dim());
        assert_eq!(residual.len(), self.dim());
        let measure = |start: usize, dst: &mut [f64]| {
            let mut values = values;
            let mut failed = false;
            let mut eta = 0_f64;
            for (offset, (&rhs, out)) in b[start..].iter().zip(dst).enumerate() {
                let (row, coefficients) = self.packed_row(start + offset, &mut values);
                let entries = packed_entries(row, coefficients);
                let (r, scale, _) = if let Some(tau) = screen {
                    let (r, scale, max, plain) = residual_row::<true>(entries, x, rhs);
                    // Long rows always use the compensated value, including
                    // in the first screen. A short-row failure on one worker
                    // can expose a compensated failure on another worker.
                    failed |= if row.len() > DENSE_MAX {
                        !r.is_finite()
                            || !scale.is_finite()
                            || (scale > ETA_FLOOR && r.abs() / scale > tau)
                    } else {
                        plain_exceeds(plain.abs(), scale, tau)
                    };
                    (r, scale, max)
                } else {
                    compensated_row(entries, x, rhs)
                };
                *out = r;
                if r.abs() <= f64::MAX && scale <= f64::MAX {
                    // Equality still needs the rounded division.
                    if scale > ETA_FLOOR && r.abs() >= eta * scale {
                        eta = eta.max(r.abs() / scale);
                    }
                } else {
                    eta = f64::INFINITY;
                }
            }
            (failed, eta)
        };
        if b.len() < PAR_RESIDUAL_ROWS || self.flat.is_none() {
            return measure(0, residual);
        }
        let size = residual_chunk(b.len());
        let mut parts = [(false, 0.); RESIDUAL_PARTS];
        let jobs = residual.chunks_mut(size).zip(&mut parts);
        parallel_indexed_jobs(jobs, workers, |chunk, (dst, part)| {
            *part = measure(chunk * size, dst);
            Ok(())
        })
        .expect("infallible packed residual");
        parts
            .into_iter()
            .fold((false, 0_f64), |(failed, eta), (f, e)| {
                (failed || f, eta.max(e))
            })
    }

    pub(crate) fn frozen_bytes(&self) -> usize {
        let flat = self.flat.as_ref().unwrap();
        (flat.offsets.len() + 2) * size_of::<usize>()
            + flat.entries.capacity() * size_of::<(usize, f64)>()
    }

    #[cfg(test)]
    fn dense_residual_passes(&self, x: &[f64], b: &[f64]) -> bool {
        self.residual_passes(x, b, 1)
    }

    // Certify only the no-refinement case. An inconclusive bound must go
    // through the original residual and refinement path.
    fn residual_passes(&self, x: &[f64], b: &[f64], workers: usize) -> bool {
        let ResidualCheck {
            eta,
            scaled_residual,
            scaled_rhs,
        } = self.measure_rows::<true>(x, b, None, |_, v| v, workers);
        if eta > REFINEMENT_GATE {
            return false;
        }
        if !scaled_rhs.is_finite() || !scaled_residual.is_finite() {
            return false;
        }
        // Apply outward rounding once to each maximum. Even a binary shift
        // can round in the subnormal range. Only an actually homogeneous
        // RHS can safely take the zero-denominator shortcut here.
        if scaled_rhs == 0. {
            return b.iter().all(|&rhs| rhs == 0.);
        }
        scaled_residual.next_up() <= (RELATIVE_LIMIT * scaled_rhs.next_down()).next_down()
    }

    /// Compute b - A x, retaining both product and summation roundoff.
    /// Return the componentwise backward error from those same residuals.
    pub(crate) fn compensated_residual(&self, x: &[f64], b: &[f64], residual: &mut [f64]) -> f64 {
        self.residual_check(x, b, Some(residual), |_, v| v, 1).eta
    }

    fn residual_check(
        &self,
        x: &[f64],
        b: &[f64],
        residual: Option<&mut [f64]>,
        value: impl Fn(usize, f64) -> f64 + Sync,
        workers: usize,
    ) -> ResidualCheck {
        self.measure_rows::<false>(x, b, residual, value, workers)
    }

    // Keep each recurrence on one worker. Only maxima cross partitions.
    // For packed matrices the first live CSC slot is available in O(1).
    fn measure_rows<const SCREEN: bool>(
        &self,
        x: &[f64],
        b: &[f64],
        residual: Option<&mut [f64]>,
        value: impl Fn(usize, f64) -> f64 + Sync,
        workers: usize,
    ) -> ResidualCheck {
        #[cfg(any(test, feature = "profiling-counters"))]
        let _phase = crate::profiling::Phase::Residual.enter();
        let n = self.dim();
        let measure =
            |start: usize, end: usize, mut slot: usize, mut residual: Option<&mut [f64]>| {
                let mut check = ResidualCheck::default();
                let mut visit = |i: usize, row: &[(usize, f64)]| {
                    // The short-row bound assumes at most DENSE_MAX terms. For
                    // longer rails use the actual compensated residual in order.
                    if SCREEN && row.len() <= DENSE_MAX {
                        slot += row.len();
                        let mut sum = b[i];
                        let mut scale = sum.abs();
                        let mut max = 0_u64;
                        for &(j, a) in row {
                            // Match the high part of the compensated recurrence exactly,
                            // including products with stored signed zeros.
                            let term = -a * x[j];
                            sum += term;
                            scale += term.abs();
                            max = max.max(a.abs().to_bits());
                        }
                        // Leave room for all intermediate subtractions in two_sum.
                        if !(0.0..=f64::MAX / 4.).contains(&scale) {
                            check.eta = f64::INFINITY;
                            return false;
                        }
                        if scale == 0. {
                            // Every rounded term was zero. Its FMA remainder also
                            // rounds to zero, even for a product halfway to minsub.
                            return true;
                        }

                        // By monotonicity, scale bounds every rounded partial sum and
                        // product in magnitude. Each two_sum low part and rounded FMA
                        // remainder is at most eps * max(scale, MIN_POSITIVE), with a
                        // floor of one subnormal ulp. The factor 4 covers both errors
                        // and rounding their sums into the tail (at most 32 terms).
                        let factor = 4. * row.len() as f64 * f64::EPSILON;
                        let tail = (factor * scale.max(f64::MIN_POSITIVE)).next_up();
                        let upper = (sum.abs() + tail).next_up();
                        if scale > ETA_FLOOR && upper > (REFINEMENT_GATE * scale).next_down() {
                            check.eta = f64::INFINITY;
                            return false;
                        }
                        // Use the same monotone scaling and the same global RHS maximum
                        // as ResidualCheck, including division for extreme exponents.
                        let scaling = RowScale::from_max(f64::from_bits(max));
                        let (res, rhs) = scaling.apply_pair(upper, b[i].abs());
                        check.scaled_residual = check.scaled_residual.max(res);
                        check.scaled_rhs = check.scaled_rhs.max(rhs);
                        return true;
                    }
                    if residual.is_some() || SCREEN {
                        let entries = row
                            .iter()
                            .enumerate()
                            .map(|(k, &(j, stored))| (j, value(slot + k, stored)));
                        let (r, scale, max) = compensated_row(entries, x, b[i]);
                        slot += row.len();
                        if let Some(dst) = residual.as_deref_mut() {
                            dst[i - start] = r;
                        }
                        check.row(b[i], r, scale, max, 0);
                    } else {
                        let mut scale = b[i].abs();
                        let mut max = 0_f64;
                        let mut ax = 0.;
                        for &(j, stored) in row {
                            let a = value(slot, stored);
                            slot += 1;
                            max = max.max(a.abs());
                            let term = a * x[j];
                            ax += term;
                            scale += term.abs();
                        }
                        check.row(b[i], b[i] - ax, scale, max, row.len() + 1);
                    }
                    true
                };
                // Select the storage layout once per partition. Both traversals
                // visit the same slots in order and stop at the first failed screen.
                if let Some(flat) = &self.flat {
                    for (i, w) in (start..end).zip(flat.offsets[start..=end].windows(2)) {
                        if !visit(i, &flat.entries[w[0]..w[1]]) {
                            break;
                        }
                    }
                } else {
                    for (i, row) in (start..end).zip(&self.rows[start..end]) {
                        if !visit(i, row) {
                            break;
                        }
                    }
                }
                check
            };
        // Keep small transient systems on the caller. Large live DC
        // checks can partition complete rows without changing any dot product.
        const PARTS: usize = 64;
        // A screening pass or plain dot costs much less per row than a
        // compensated correction. Amortize wakeups over larger ranges.
        let grain = if residual.is_none() {
            2 * CHUNK_ROWS
        } else {
            1024
        };
        let workers = workers_for(workers.min(PARTS), n, grain);
        if workers == 1 {
            return measure(0, n, 0, residual);
        }
        let mut checks = [ResidualCheck::default(); PARTS];
        let size = n.div_ceil((2 * workers).min(PARTS));
        let checks = &mut checks[..n.div_ceil(size)];
        let mut rest = residual;
        let mut offset = 0;
        let jobs = checks.iter_mut().enumerate().map(|(part, check)| {
            let start = part * size;
            let end = n.min(start + size);
            let slot = if let Some(flat) = &self.flat {
                flat.offsets[start]
            } else {
                let first = offset;
                offset += self.rows[start..end].iter().map(Vec::len).sum::<usize>();
                first
            };
            let dst = rest.take().map(|r| {
                let (dst, tail) = r.split_at_mut(end - start);
                rest = Some(tail);
                dst
            });
            (start, end, slot, dst, check)
        });
        parallel_jobs(jobs, workers, |(start, end, slot, dst, check)| {
            *check = measure(start, end, slot, dst);
            Ok(())
        })
        .expect("infallible row checks");
        checks
            .iter()
            .copied()
            .fold(ResidualCheck::default(), ResidualCheck::merge)
    }
}

// Row-scaled growth is an inexpensive refinement trigger only. The
// acceptance decision uses the live, two-sided equilibrated BTF blocks.
#[derive(Clone, Copy, Default)]
struct ResidualCheck {
    eta: f64,
    scaled_residual: f64,
    scaled_rhs: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RankPolicy {
    Strict,
    // Verify uniqueness before the adjoint RHS is known. Each solution
    // is checked separately against the original Jacobian.
    Adjoint,
    // The nonlinear solver independently checks KCL at the accepted state.
    NonlinearNewton,
    // Same rank rules, but allow a finite CSC correction to go straight
    // to the nonlinear loop after the matrix-dependent checks.
    InteriorNewton,
}

impl RankPolicy {
    pub(crate) fn is_strict(self) -> bool {
        matches!(self, Self::Strict | Self::Adjoint)
    }
}

/// Tests applied to an interior correction before it is used unrefined.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum InteriorScreen {
    /// Pivot ratios and weakly referenced components.
    Full,
    /// Pivot ratios only. The caller must reach certify_pending before
    /// accepting an iterate built from the correction.
    Pivots,
}

pub(crate) use crate::policy::{BACKWARD_LIMIT, RELATIVE_LIMIT};
pub(crate) use zams_lin::linear::{row_divisor, scaled_magnitude, ETA_FLOOR};

impl ResidualCheck {
    #[inline(always)]
    fn update_eta(&mut self, r: f64, scale: f64) {
        if r == 0. || !scale.is_finite() || scale <= 0. {
            return;
        }
        // The predecessor bounds the exact product from below. Monotone
        // rounding of the quotient then gives <= eta, including subnormal ties.
        let magnitude = r.abs();
        if magnitude < (self.eta * scale).next_down() {
            return;
        }
        let ratio = magnitude / scale;
        if ratio > self.eta {
            self.eta = ratio;
        }
    }

    #[inline(always)]
    fn row(&mut self, b: f64, r: f64, scale: f64, max: f64, rounded_ops: usize) {
        if !r.is_finite() || !scale.is_finite() {
            self.eta = f64::INFINITY;
            return;
        }
        if scale > ETA_FLOOR {
            self.update_eta(r, scale);
        }
        // An ordinary dot product may round the entire residual away. If
        // its error bound matters, repeat with compensation before deciding.
        let bound = rounded_ops as f64 * f64::EPSILON * scale;
        let upper = r.abs() + bound;
        let (res, rhs) = RowScale::from_max(max).apply_pair(upper, b.abs());
        self.scaled_residual = self.scaled_residual.max(scaled_magnitude(upper, res));
        self.scaled_rhs = self.scaled_rhs.max(scaled_magnitude(b, rhs));
    }

    fn merge(self, other: Self) -> Self {
        Self {
            eta: self.eta.max(other.eta),
            scaled_residual: self.scaled_residual.max(other.scaled_residual),
            scaled_rhs: self.scaled_rhs.max(other.scaled_rhs),
        }
    }

    fn relative(&self) -> f64 {
        if self.scaled_rhs == 0. {
            0.
        } else {
            self.scaled_residual / self.scaled_rhs
        }
    }

    fn refine(&self) -> bool {
        self.eta > REFINEMENT_GATE || self.relative() > RELATIVE_LIMIT
    }

    fn score(&self) -> f64 {
        (self.eta / BACKWARD_LIMIT).max(self.relative() / RELATIVE_LIMIT)
    }
}

#[cfg(test)]
mod residual_norm_tests {
    use super::*;

    fn check_row(eta: f64, r: f64, scale: f64) {
        let mut check = ResidualCheck {
            eta,
            ..Default::default()
        };
        check.row(-r, r, scale, scale.abs(), 1);
        let mut expected = eta;
        if !r.is_finite() || !scale.is_finite() {
            expected = f64::INFINITY;
        } else {
            if scale > ETA_FLOOR {
                let ratio = r.abs() / scale;
                if ratio > expected {
                    expected = ratio;
                }
            }
            let divisor = row_divisor(scale.abs());
            let upper = r.abs() + f64::EPSILON * scale;
            let residual = scaled_magnitude(upper, upper / divisor);
            let rhs = scaled_magnitude(r, r.abs() / divisor);
            assert_eq!(
                check.scaled_residual.to_bits(),
                0_f64.max(residual).to_bits()
            );
            assert_eq!(check.scaled_rhs.to_bits(), 0_f64.max(rhs).to_bits());
        }
        assert_eq!(
            check.eta.to_bits(),
            expected.to_bits(),
            "eta={eta:e} r={r:e} scale={scale:e}"
        );
    }

    #[test]
    fn residual_norm_matches_division_at_zero_and_subnormal_ties() {
        let u = f64::from_bits(1);
        // The bound certifies <=, even when the quotient rounds back up to eta.
        assert!(12. * u < (16. * u).next_down());
        assert_eq!((12. * u / 16.).to_bits(), u.to_bits());
        for i in 0..=64 {
            for j in 0..=64 {
                check_row(i as f64 * u, j as f64 * u, 16.);
            }
        }
        let edges = [
            0.,
            -0.,
            u,
            -u,
            f64::MIN_POSITIVE.next_down(),
            f64::MIN_POSITIVE,
            ETA_FLOOR,
            ETA_FLOOR.next_up(),
            -1.,
            1.,
            16.,
            f64::MAX,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
        ];
        for eta in edges
            .into_iter()
            .filter(|v| !v.is_sign_negative() || *v == 0.)
        {
            for r in edges {
                for scale in edges {
                    check_row(eta, r, scale);
                }
            }
        }
    }

    #[test]
    fn residual_norm_matches_division_across_exponent_pairs() {
        let mut seed = 0x4ab7_628e_5312_c097_u64;
        let mut sample = |exp: u64| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            f64::from_bits((exp << 52) | (seed >> 12))
        };
        for e in 0..=0x7ff {
            let eta = sample(e);
            for s in 0..=0x7ff {
                let scale = sample(s);
                let product = eta * scale;
                for r in [product.next_down(), product, product.next_up()] {
                    check_row(eta, r, scale);
                }
            }
        }
    }

    #[test]
    fn random_residual_vectors_match_direct_division_in_both_layouts() {
        let n = 16 * CHUNK_ROWS + 1;
        let mut seed = 0x90f2_aa14_3281_12f5_u64;
        let mut sample = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            f64::from_bits((1023 << 52) | (seed >> 12)) - 0.5
        };
        let x: Vec<_> = (0..n).map(|_| sample()).collect();
        let mut a = Matrix::new(n);
        let mut values = Vec::new();
        let mut b = Vec::new();
        let mut expected = Vec::new();
        let (mut plain_eta, mut compensated_eta) = (0_f64, 0_f64);
        for i in 0..n {
            // Include empty rows and long rows on partition boundaries.
            let len = if i % CHUNK_ROWS == 0 {
                DENSE_MAX + 1
            } else {
                i % 4
            };
            let rhs = x[..len].iter().sum();
            b.push(rhs);
            let start = values.len();
            for j in 0..len {
                a.add(i, j, 1.);
                values.push(sample());
            }
            let entries = values[start..].iter().copied().enumerate();
            let (r, scale, _, plain) = residual_row::<true>(entries, &x, rhs);
            expected.push(r.to_bits());
            if scale > ETA_FLOOR {
                plain_eta = plain_eta.max(plain.abs() / scale);
                compensated_eta = compensated_eta.max(r.abs() / scale);
            }
        }
        let value = |k: usize, _: f64| values[k];
        for frozen in [false, true] {
            if frozen {
                a.freeze();
            }
            for workers in [1, 4, 8] {
                assert!(a.residual_passes(&x, &b, workers));
                let plain = a.residual_check(&x, &b, None, value, workers);
                assert_eq!(plain.eta.to_bits(), plain_eta.to_bits());
                let mut dst = vec![f64::NAN; n];
                let check = a.residual_check(&x, &b, Some(&mut dst), value, workers);
                assert_eq!(check.eta.to_bits(), compensated_eta.to_bits());
                assert!(dst.iter().map(|r| r.to_bits()).eq(expected.iter().copied()));
            }
        }
    }
}

// One reusable packed numerical graph per calling thread. The guard
// keeps nested verification independent and returns storage on errors.
thread_local! {
    static LIVE_ROWS: std::cell::Cell<Option<FlatRows>> = const { std::cell::Cell::new(None) };
}

struct LiveMatrix(Matrix);

impl std::ops::Deref for LiveMatrix {
    type Target = Matrix;
    fn deref(&self) -> &Matrix {
        &self.0
    }
}

impl Drop for LiveMatrix {
    fn drop(&mut self) {
        if let Some(flat) = self.0.flat.take() {
            if flat.offsets.len() <= crate::sparse_lu::VERIFY_ROWS + 1
                && flat.entries.capacity() <= crate::sparse_lu::VERIFY_ENTRIES
            {
                LIVE_ROWS.set(Some(flat));
            }
        }
    }
}

// Source rows are sorted and unique. Keep the original slot numbering
// for CSC lookups, omitting only signed zeros from the live graph.
fn live_matrix(a: &Matrix, value: impl Fn(usize, f64) -> f64) -> LiveMatrix {
    let n = a.dim();
    let mut flat = LIVE_ROWS
        .take()
        .filter(|f| f.offsets.len() == n + 1)
        .unwrap_or_else(|| FlatRows {
            rank_stamp: OnceLock::new(),
            offsets: vec![0; n + 1].into(),
            entries: Vec::with_capacity(a.nnz()),
        });
    flat.rank_stamp.take();
    flat.entries.clear();
    let offsets = Arc::make_mut(&mut flat.offsets);
    let mut slot = 0;
    for (i, row) in a.rows().enumerate() {
        for &(j, v) in row {
            let v = value(slot, v);
            slot += 1;
            if v != 0. {
                flat.entries.push((j, v));
            }
        }
        offsets[i + 1] = flat.entries.len();
    }
    LiveMatrix(Matrix {
        rows: Vec::new(),
        flat: Some(flat),
    })
}

#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Reference {
    Ordinary,
    Restored { shift_allow: f64 },
    // Root of the strong component, shared by all nodes on this side of the cut.
    WeakTie(usize),
}

// Summing all KCL rows of a reciprocal network cancels every internal
// current. A rounded Schur pivot can leave a large common voltage offset
// with almost no residual. Recover the offset from the total current and
// the resolved shunts, then recheck every original row.
fn restore_reference(a: &Matrix, b: &[f64], x: &mut [f64]) -> Vec<Reference> {
    // Independent islands have independent reference voltages. Mark both
    // ends of asymmetric couplings so a one-way load cannot be disturbed.
    let mut referenced = vec![Reference::Ordinary; a.dim()];
    crate::sparse_lu::with_reciprocal_rows(a, |work| {
        let crate::sparse_lu::ReferenceWork {
            eligible,
            component,
            diagonal,
            queue,
            island,
        } = work;
        component.clear();
        component.resize(a.dim(), usize::MAX);
        // The walk writes every diagonal and reads only queued entries.
        diagonal.resize(a.dim(), 0.);
        queue.resize(a.dim(), 0.);
        visit_weak_islands(
            |i| a.row(i).iter().copied(),
            diagonal,
            queue,
            |rows| {
                // Test eligibility on the whole component. Skipping a loaded
                // node during traversal could turn a strong edge into a cut.
                if rows.iter().any(|&i| !eligible[i as usize]) {
                    return false;
                }
                island.clear();
                island.extend(rows.iter().map(|&i| (i as usize, 0.)));
                let root = island[0].0;
                for &(i, _) in island.iter() {
                    component[i] = root;
                }
                // A single common shift cannot repair a second near-null mode
                // across a weak tie. A strong parallel path keeps both ends in
                // the same component and allows normal reference restoration.
                let cut = island
                    .iter()
                    .any(|&(i, _)| a.row(i).iter().any(|&(j, _)| component[j] != root));
                if cut {
                    for &(i, _) in island.iter() {
                        referenced[i] = Reference::WeakTie(root);
                    }
                } else {
                    restore_island(a, b, x, island, &mut referenced);
                }
                false
            },
        );
    });
    referenced
}

// A resolved shunt makes this reciprocal, diagonally dominant island
// nonsingular. Certify its reference even when no shift is needed.
fn restore_island(
    a: &Matrix,
    b: &[f64],
    x: &mut [f64],
    island: &mut [(usize, f64)],
    referenced: &mut [Reference],
) {
    let peak = island.iter().map(|&(i, _)| a.get(i, i)).fold(0., f64::max);
    let mut reference = None;
    let mut conductance = 0.;
    let mut total = 0.;
    let mut tail = 0.;
    for (i, row_shunt) in island.iter_mut() {
        let i = *i;
        let diagonal = a.get(i, i);
        let mut branches = 0.;
        for &(j, v) in a.row(i) {
            if i != j {
                let (sum, low) = two_sum(branches, -v);
                // Use this identity only when the shunts are known exactly.
                if low != 0. {
                    return;
                }
                branches = sum;
            }
        }
        // A shunt can be weak on the island scale even at the end of a
        // much smaller branch. Still require its recovery to be exact.
        let (shunt, low) = two_sum(diagonal, -branches);
        if diagonal <= 0. || low != 0. || shunt < 0. || shunt > weak_shunt_limit(peak) {
            return;
        }
        *row_shunt = shunt;
        let (sum, low) = two_sum(total, b[i]);
        total = sum;
        tail += low;
        if shunt > 0. {
            conductance += shunt;
            let dv = x[i] - *reference.get_or_insert(x[i]);
            let (sum, low) = two_sum(total, -shunt * dv);
            total = sum;
            tail += low;
        }
    }
    let Some(offset) = reference else {
        return;
    };
    let voltage = (total + tail) / conductance;
    if !voltage.is_finite() || !conductance.is_finite() {
        return;
    }
    if voltage == offset {
        for &(i, _) in island.iter() {
            referenced[i] = Reference::Restored { shift_allow: 0. };
        }
        return;
    }
    for &(i, _) in island.iter() {
        x[i] = (x[i] - offset) + voltage;
    }

    // A shift changes only the shunt current in exact arithmetic. The
    // subtraction and addition can also leave roundoff on a quiet branch.
    // Bound both in the original units of this island after the shift.
    let island_scale = island
        .iter()
        .map(|&(i, _)| {
            a.row(i)
                .iter()
                .fold(b[i].abs(), |scale, &(j, v)| scale + (v * x[j]).abs())
        })
        .fold(0., f64::max);
    for &(i, shunt) in island.iter() {
        let roundoff = 2.
            * f64::EPSILON
            * a.row(i)
                .iter()
                .map(|&(j, v)| v.abs() * (x[j].abs() + offset.abs() + voltage.abs()))
                .sum::<f64>();
        let shift_allow =
            ((offset - voltage).abs() * shunt + roundoff).min(BACKWARD_LIMIT * island_scale);
        referenced[i] = Reference::Restored { shift_allow };
    }
}

#[cold]
fn verify_live(live: &Matrix, b: &[f64], x: &mut [f64]) -> Result<f64> {
    verify_live_with_policy(live, b, x, RankPolicy::Strict, 1)
}

#[cold]
fn verify_live_with_policy(
    live: &Matrix,
    b: &[f64],
    x: &mut [f64],
    policy: RankPolicy,
    workers: usize,
) -> Result<f64> {
    let refs = restore_reference(live, b, x);
    check_reference(
        live,
        b,
        x,
        &mut vec![0.; live.dim()],
        &refs,
        false,
        policy,
        workers,
    )
}

// A full Newton solve validates the complete CSC on update or reuse.
// Carry that validation through the immutable slot map to the immediately
// following rank check. The address identifies the borrowed argument only
// within that call sequence. It must never serve as a generation key.
pub(crate) struct FactorMap {
    plan: Arc<SparseSlots>,
    factor_gen: Option<u64>,
    validated: AtomicUsize,
    rank: OnceLock<(Arc<()>, Result<()>)>,
}

impl FactorMap {
    fn update(&mut self, generation: Option<u64>, values: Option<&[f64]>) {
        if self.factor_gen != generation || generation.is_none() {
            self.rank.take();
        }
        self.factor_gen = generation;
        *self.validated.get_mut() = values.map_or(0, |v| v.as_ptr() as usize);
    }
}

impl std::ops::Deref for FactorMap {
    type Target = [usize];
    fn deref(&self) -> &[usize] {
        &self.plan.csr_to_csc
    }
}

impl<'a> IntoIterator for &'a FactorMap {
    type Item = &'a usize;
    type IntoIter = std::slice::Iter<'a, usize>;
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

pub(crate) trait RankSlots {
    fn slots(&self) -> &[usize];
    fn validated_factor(&self, _values: &[f64]) -> Option<&FactorMap> {
        None
    }
}

impl<T: AsRef<[usize]> + ?Sized> RankSlots for T {
    fn slots(&self) -> &[usize] {
        self.as_ref()
    }
}

impl RankSlots for FactorMap {
    fn slots(&self) -> &[usize] {
        self
    }
    fn validated_factor(&self, values: &[f64]) -> Option<&FactorMap> {
        let source = self.validated.swap(0, Ordering::Relaxed);
        (self.factor_gen.is_some()
            && values.len() == self.len()
            && source == values.as_ptr() as usize)
            .then_some(self)
    }
}

// Reduction failures can arrive with only raw slices. Keep at most one
// exact mapped stamp per caller, with a hard limit on retained storage.
const MAX_RANK_SLOTS: usize = 131_072;
struct CscRankCertificate {
    lengths: Vec<usize>,
    entries: Vec<(usize, u64)>,
    result: Result<()>,
}

thread_local! {
    static CSC_RANK: std::cell::Cell<Option<CscRankCertificate>> = const { std::cell::Cell::new(None) };
    #[cfg(test)]
    static CSC_RANK_CHECKS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

// Check uniqueness independently of the Newton RHS. As for adjoints,
// retain the exemption for reciprocal islands with a resolved shunt.
#[cold]
pub(crate) fn verify_csc_rank(
    a: &Matrix,
    map: &(impl RankSlots + ?Sized),
    values: &[f64],
) -> Result<()> {
    let slots = map.slots();
    if let (Some(factor), Some(flat)) = (map.validated_factor(values), &a.flat) {
        let stamp = flat.rank_stamp.get_or_init(|| Arc::new(()));
        let (owner, result) = factor
            .rank
            .get_or_init(|| (stamp.clone(), check_csc_rank(a, slots, values)));
        if Arc::ptr_eq(stamp, owner) {
            return result.clone();
        }
    }
    if a.dim() > MAX_RANK_SLOTS || slots.len() > MAX_RANK_SLOTS {
        return check_csc_rank(a, slots, values);
    }
    let lengths = || a.rows().map(<[_]>::len);
    let entries = || {
        a.rows()
            .flatten()
            .enumerate()
            .map(|(s, &(j, _))| (j, values[slots[s]].to_bits()))
    };
    let previous = CSC_RANK.take();
    if let Some(cert) = &previous {
        if lengths().eq(cert.lengths.iter().copied()) && entries().eq(cert.entries.iter().copied())
        {
            let result = cert.result.clone();
            CSC_RANK.set(previous);
            return result;
        }
    }
    let result = check_csc_rank(a, slots, values);
    let (mut rows, mut stamp) = previous.map(|c| (c.lengths, c.entries)).unwrap_or_default();
    rows.clear();
    rows.extend(lengths());
    stamp.clear();
    stamp.extend(entries());
    CSC_RANK.set(Some(CscRankCertificate {
        lengths: rows,
        entries: stamp,
        result: result.clone(),
    }));
    result
}

fn check_csc_rank(a: &Matrix, slots: &[usize], values: &[f64]) -> Result<()> {
    #[cfg(test)]
    CSC_RANK_CHECKS.set(CSC_RANK_CHECKS.get() + 1);
    let live = live_matrix(a, |s, _| values[slots[s]]);
    check_live_rank(&live)
}

pub(crate) fn check_live_rank(live: &Matrix) -> Result<()> {
    check_live_rank_with_policy(live, RankPolicy::Strict)
}

pub(crate) fn check_live_rank_with_policy(live: &Matrix, policy: RankPolicy) -> Result<()> {
    observe_live_rank(live, policy, None)
}

pub(crate) fn observe_live_rank(
    live: &Matrix,
    policy: RankPolicy,
    log: Option<&crate::sparse_lu::RankLog>,
) -> Result<()> {
    check_endpoint(live, policy, log, None)
}

pub(crate) fn check_endpoint(
    live: &Matrix,
    policy: RankPolicy,
    log: Option<&crate::sparse_lu::RankLog>,
    endpoint: Option<&crate::sparse_lu::Certify<'_>>,
) -> Result<()> {
    let zero = vec![0.; live.dim()];
    let refs = restore_reference(live, &zero, &mut vec![0.; live.dim()]);
    if log.is_none() && endpoint.is_none() {
        return crate::sparse_lu::verify_blocks(live, &zero, &zero, &zero, &refs, true, policy);
    }
    crate::sparse_lu::verify_observed(
        live, &zero, &zero, &zero, &refs, true, policy, 1, log, endpoint,
    )
}

// A large global condition estimate is only a warning. Verify the actual
// blocks and restore resolved shunts in original units on both solves.
#[cold]
pub(crate) fn verify_dc_adjoint(
    a: &Matrix,
    forward: Option<(&[f64], &mut [f64])>,
    selector: &[f64],
    lambda: &mut [f64],
) -> Result<()> {
    if let Some((b, x)) = forward {
        verify_live(&live_matrix(a, |_, v| v), b, x)?;
    }
    let mut transpose = Matrix::new(a.dim());
    for (i, row) in a.rows().enumerate() {
        for &(j, v) in row {
            transpose.add(j, i, v);
        }
    }
    let refs = restore_reference(&transpose, selector, lambda);
    let mut residual = vec![0.; a.dim()];
    check_reference(
        &transpose,
        selector,
        lambda,
        &mut residual,
        &refs,
        true,
        RankPolicy::Strict,
        1,
    )?;
    Ok(())
}

// Series sensors can carry exactly zero current but round to different
// tiny values. Start at failed homogeneous rows and follow their significant
// terms through the whole chain, including rows that already balance.
// Stop at a cancellation where the term is only roundoff on that row's
// own scale. No absolute voltage or current cutoff applies.
fn homogeneous_zeros(a: &Matrix, b: &[f64], x: &[f64], r: &[f64]) -> Option<Vec<f64>> {
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while i != parent[i] {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }

    // Two sentinels collect the suspect and driven components. Never
    // project a chain carrying a significant term of a driven equation.
    let zero = x.len();
    let driven = zero + 1;
    let mut parent: Vec<_> = (0..=driven).collect();
    let mut failed = false;
    for (i, row) in a.rows().enumerate() {
        let scale = row
            .iter()
            .fold(b[i].abs(), |s, &(j, v)| s + (v * x[j]).abs());
        if scale <= ETA_FLOOR || !scale.is_finite() {
            continue;
        }
        let mut terms = row
            .iter()
            .filter_map(|&(j, v)| ((v * x[j]).abs() > 64. * f64::EPSILON * scale).then_some(j));
        // A one-variable equation prescribes its unknown even at zero.
        // Leave a lost constraint to the guarded pivot retry.
        let first = if b[i] != 0. || row.len() == 1 {
            driven
        } else if r[i].abs() > BACKWARD_LIMIT * scale {
            failed = true;
            zero
        } else if let Some(j) = terms.next() {
            j
        } else {
            continue;
        };
        let component = root(&mut parent, first);
        for j in terms {
            let other = root(&mut parent, j);
            parent[other] = component;
        }
    }
    if !failed {
        return None;
    }
    let suspect = root(&mut parent, zero);
    if suspect == root(&mut parent, driven) {
        return None;
    }
    let mut trial = x.to_vec();
    for (j, value) in trial.iter_mut().enumerate() {
        if root(&mut parent, j) == suspect {
            *value = 0.;
        }
    }
    Some(trial)
}

// A forced correction can fix the common voltage while losing the
// backward-error tie break on an active row. Keep the original rounding
// if it passes, and require the same live checks for every alternate.
#[cold]
#[allow(clippy::too_many_arguments)]
pub(crate) fn verify_refined(
    live: &Matrix,
    b: &[f64],
    x: &mut [f64],
    r: &mut [f64],
    alternate: Option<Vec<f64>>,
    policy: RankPolicy,
    workers: usize,
    solve: impl FnOnce(&[f64]) -> Result<Vec<f64>>,
) -> Result<f64> {
    let refs = restore_reference(live, b, x);
    let err = match check_reference(live, b, x, r, &refs, false, policy, workers) {
        Ok(eta) => return Ok(eta),
        Err(err) => err,
    };
    if let Some(mut candidate) = alternate {
        if let Ok(eta) = verify_live_with_policy(live, b, &mut candidate, policy, workers) {
            x.copy_from_slice(&candidate);
            return Ok(eta);
        }
    }

    if let Some(mut trial) = homogeneous_zeros(live, b, x, r) {
        // The projection is only a candidate. Recheck every original row,
        // including the driven boundaries, and repeat the block rank tests.
        if let Ok(eta) = verify_live_with_policy(live, b, &mut trial, policy, workers) {
            x.copy_from_slice(&trial);
            return Ok(eta);
        }
    }

    // On a homogeneous island a correction can cancel the entire
    // voltage. Different pivots leave different tiny remainders, whose
    // componentwise errors can still be order one. For a virtual-ground
    // candidate zero the entire island and its tie terminals together.
    // Testing each voltage separately can unbalance a homogeneous row.
    let mut quiet = vec![true; x.len()];
    for (&status, &rhs) in refs.iter().zip(b) {
        if let Reference::WeakTie(root) = status {
            quiet[root] &= rhs == 0.;
        }
    }
    if !refs
        .iter()
        .any(|r| matches!(*r, Reference::WeakTie(root) if quiet[root]))
    {
        return Err(err);
    }
    // Use the signed, compensated residual of *every* row, including
    // active rows outside the island. A real net current must still
    // displace the reference and fails verification at virtual ground.
    let mut trial = solve(r)?;
    for (delta, &old) in trial.iter_mut().zip(x.iter()) {
        *delta += old;
    }
    if let Ok(eta) = verify_live_with_policy(live, b, &mut trial, policy, workers) {
        x.copy_from_slice(&trial);
        return Ok(eta);
    }
    // A different homogeneous island may follow a driven, nonzero
    // terminal. Screen each boundary on its own voltage scale before
    // changing any entry, then recheck the full projected solution.
    if !trial.iter().all(|v| v.is_finite()) {
        return Err(err);
    }
    // The correction has consumed r. Reuse it for row peaks so a
    // common terminal is scanned only once, even on a high-fanout rail.
    for (peak, row) in r.iter_mut().zip(live.rows()) {
        *peak = row.iter().map(|&(j, _)| trial[j].abs()).fold(0., f64::max);
    }
    for (i, &status) in refs.iter().enumerate() {
        if let Reference::WeakTie(root) = status {
            quiet[root] &= live
                .row(i)
                .iter()
                .all(|&(j, _)| refs[j] == status || trial[j].abs() <= BACKWARD_LIMIT * r[j]);
        }
    }
    for (i, &status) in refs.iter().enumerate() {
        if let Reference::WeakTie(root) = status {
            if quiet[root] {
                for &(j, _) in live.row(i) {
                    trial[j] = 0.;
                }
            }
        }
    }
    let eta = verify_live_with_policy(live, b, &mut trial, policy, workers).map_err(|_| err)?;
    x.copy_from_slice(&trial);
    Ok(eta)
}

#[cold]
#[allow(clippy::too_many_arguments)]
fn check_reference(
    live: &Matrix,
    b: &[f64],
    x: &[f64],
    r: &mut [f64],
    referenced: &[Reference],
    require_rank: bool,
    policy: RankPolicy,
    workers: usize,
) -> Result<f64> {
    let check = live.residual_check(x, b, Some(r), |_, v| v, workers);
    if !check.eta.is_finite() || x.iter().any(|v| !v.is_finite()) {
        return Err(error("non-finite linear solution"));
    }
    if check.scaled_rhs.is_subnormal() && check.relative() > RELATIVE_LIMIT {
        // The entire scaled RHS is subnormal. Lift both maxima by the
        // same power of two before dividing so their ratio is meaningful.
        const LIFT: f64 = f64::from_bits(2046 << 52);
        const HALF_ULP: f64 = (f64::from_bits(1) * LIFT) * 0.5;
        let mut rhs = 0_f64;
        let mut residual = 0_f64;
        for (i, row) in live.rows().enumerate() {
            let d = row_divisor(row.iter().map(|&(_, a)| a.abs()).fold(0., f64::max));
            let lifted_b = b[i] * LIFT;
            rhs = rhs.max(lifted_b.abs() / d);
            if r[i].is_subnormal() {
                // Lift before multiplying to recover bits lost in tiny
                // products. Only rounding each unknown to the 2^-1074
                // grid remains, at most half a quantum times |a| per term.
                let mut sum = lifted_b;
                let mut tail = 0.;
                let mut subnormal_floor = 0.;
                for &(j, a) in row {
                    subtract_product(&mut sum, &mut tail, a, x[j] * LIFT);
                    if x[j].abs() < f64::MIN_POSITIVE {
                        subnormal_floor += a.abs() * HALF_ULP;
                    }
                }
                // Keep the bound local to this row. A driven row must
                // still resolve at least one significant bit of its RHS.
                let err = (sum + tail).abs();
                if err <= subnormal_floor && (b[i] == 0. || 2. * err < lifted_b.abs()) {
                    continue;
                }
            }
            residual = residual.max((r[i].abs() * LIFT) / d);
        }
        if residual > RELATIVE_LIMIT * rhs {
            return Err(error(
                "singular or inaccurate linear solve failed scaled residual check",
            ));
        }
    }
    if check.eta > BACKWARD_LIMIT {
        for (i, row) in live.rows().enumerate() {
            let mut scale = b[i].abs();
            let mut subnormal_floor = 0.;
            for &(j, v) in row {
                let term = (v * x[j]).abs();
                scale += term;
                // A neighbor may round all the way to zero. Bound its
                // half-ulp error and that of a tiny product separately.
                let mut quanta = 0.;
                if x[j].abs() < f64::MIN_POSITIVE {
                    quanta += 0.5 * v.abs();
                }
                if term < f64::MIN_POSITIVE && x[j] != 0. {
                    quanta += 0.5;
                }
                // Round up before scaling so |v| < 0.5 still contributes.
                // Scale before summing to avoid overflowing on large |v|.
                subnormal_floor += quanta.ceil() * f64::from_bits(1);
            }
            if scale <= ETA_FLOOR {
                continue;
            }
            let shift_allow = match referenced[i] {
                Reference::Restored { shift_allow } => shift_allow,
                _ => 0.,
            };
            let tol = BACKWARD_LIMIT * scale + shift_allow;
            if !tol.is_finite()
                || (r[i].abs() > tol
                    && (r[i].abs() > subnormal_floor
                        || (b[i] != 0. && r[i].abs() > RELATIVE_LIMIT * b[i].abs())))
            {
                return Err(error(
                    "singular or inaccurate linear solve failed backward error check",
                ));
            }
        }
    }
    crate::sparse_lu::verify_blocks_with_workers(
        live,
        b,
        x,
        r,
        referenced,
        require_rank,
        policy,
        workers,
    )?;
    Ok(check.eta)
}

fn fresh_solve(
    a: &Matrix,
    b: &[f64],
    policy: RankPolicy,
    workers: usize,
    value: impl Fn(usize, f64) -> f64 + Sync,
) -> Result<(Vec<f64>, f64)> {
    let live = live_matrix(a, &value);
    let mut lu = Lu::sparse(&live, workers)?;
    // Some compact-model currents decay into the subnormal range. Lift
    // the whole RHS by an exact binary factor so that even a correction
    // below one subnormal ulp can be checked before rounding it to f64.
    // This leaves |b-Ax|/(|b|+|A||x|) invariant in every row.
    let lift = if b.iter().all(|v| v.abs() < 2_f64.powi(512)) {
        2_f64.powi(512)
    } else {
        1.
    };
    let rhs: Vec<_> = b.iter().map(|v| v * lift).collect();
    let mut solve = |r: &[f64], mut y: Vec<f64>| {
        y.clear();
        y.extend_from_slice(r);
        lu.solve_in_place(&mut y);
        // Pivoting across a prescribed voltage can pollute an exact zero.
        for (i, row) in live.rows().enumerate() {
            if let &[(j, v)] = row {
                y[j] = r[i] / v;
            }
        }
        Ok(y)
    };
    let mut x = solve(&rhs, Vec::new())?;
    let mut scratch = Refinement::default();
    let (_, mut alternate) = refine_solution(
        &mut x,
        &mut scratch,
        true,
        |x, r| a.residual_check(x, &rhs, Some(r), &value, workers),
        &mut solve,
    )?;
    for v in x.iter_mut().chain(alternate.iter_mut().flatten()) {
        *v /= lift;
    }
    // Undoing the lift can lose significant bits. Validate the actual
    // correction that the caller will add, including subnormal rounding.
    let eta = verify_refined(
        &live,
        b,
        &mut x,
        &mut scratch.residual,
        alternate,
        policy,
        workers,
        |r| solve(r, scratch.candidate),
    )?;
    Ok((x, eta))
}

const REFINEMENT_GATE: f64 = 1e-13;

// Lazily allocated only for stamps that need compensated refinement.
#[derive(Debug, Default)]
struct Refinement {
    residual: Vec<f64>,
    candidate: Vec<f64>,
}

// A fresh solve or a weak reference can already have a tiny backward
// error. Give it one correction to recover an exact solution. Ordinary
// solves retain their original compensated-residual gate.
fn refine_solution(
    x: &mut Vec<f64>,
    scratch: &mut Refinement,
    force_first: bool,
    mut measure: impl FnMut(&[f64], &mut [f64]) -> ResidualCheck,
    mut solve: impl FnMut(&[f64], Vec<f64>) -> Result<Vec<f64>>,
) -> Result<(ResidualCheck, Option<Vec<f64>>)> {
    let Refinement {
        residual,
        candidate,
    } = scratch;
    residual.resize(x.len(), 0.);
    let mut current = measure(x, residual);
    // In a nearly balanced bridge a winding correction can lose all
    // significant bits to cancellation. Its componentwise error can stay
    // near one even as the absolute residual shrinks. Keep the two-pass
    // path for good solves. Only a failing certificate may spend four more
    // corrections crossing a plateau, with the original checks unchanged.
    let mut fallback: Option<(ResidualCheck, Vec<f64>)> = None;
    for step in 0..6 {
        let retry = force_first && step == 0 && current.eta > 0.;
        if !current.eta.is_finite()
            || !(retry || current.refine())
            || (step >= 2 && current.score() <= 1.)
        {
            break;
        }
        *candidate = solve(residual, std::mem::take(candidate))?;
        for (v, &old) in candidate.iter_mut().zip(x.iter()) {
            *v += old;
        }
        let next = measure(candidate, residual);
        if !next.eta.is_finite() {
            break;
        }
        if next.score() >= current.score() {
            if current.score() <= 1. {
                return Ok((
                    current,
                    (retry && next.score() <= 1.).then(|| std::mem::take(candidate)),
                ));
            }
            // A later plateau may start below the first one.
            match &mut fallback {
                None => fallback = Some((current, x.clone())),
                Some((best, values)) if current.score() < best.score() => {
                    *best = current;
                    values.clone_from(x);
                }
                _ => {}
            }
        }
        std::mem::swap(x, candidate);
        current = next;
    }
    if let Some((prior, values)) = fallback {
        if prior.score() < current.score() {
            *x = values;
            current = prior;
        }
    }
    Ok((current, None))
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub enum Backend {
    #[default]
    Auto,
    Sparse,
    Schur {
        border: Vec<usize>,
        num_workers: usize,
    },
}
impl Backend {
    pub(crate) fn limited_workers(&self, budget: usize) -> Self {
        match self {
            Self::Schur {
                border,
                num_workers,
            } => Self::Schur {
                border: border.clone(),
                num_workers: (*num_workers).min(budget),
            },
            plan => plan.clone(),
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Metrics {
    pub gamma_dim: usize,
    pub structural_nnz: usize,
    pub rail_row_nnz: usize,
    pub sparse_fallback: bool,
    pub reused_factor: bool,
    pub factor_nnz: usize,
    /// Stored BTF coupling entries included in factor_nnz.
    pub off_block_nnz: usize,
    pub assembly: Duration,
    pub rail_solve: Duration,
    pub worker_wait: Duration,
}

// A positive power of two and its reciprocal must both be normal.
// In particular, exponent 2046 would encode the reciprocal as zero.
enum RowScale {
    Multiply(f64),
    Divide(f64),
}

impl RowScale {
    #[inline(always)]
    fn from_max(max: f64) -> Self {
        // The divisor of a normal row is its leading power of two.
        // Form its reciprocal directly unless it needs division.
        let exponent = max.to_bits() >> 52;
        if (1..=2045).contains(&exponent) {
            RowScale::Multiply(f64::from_bits((2046 - exponent) << 52))
        } else {
            RowScale::new(row_divisor(max))
        }
    }

    #[inline(always)]
    fn new(divisor: f64) -> Self {
        let bits = divisor.to_bits();
        let exp = bits >> 52;
        if (1..=2045).contains(&exp) && bits == exp << 52 {
            Self::Multiply(f64::from_bits((2046 - exp) << 52))
        } else {
            Self::Divide(divisor)
        }
    }

    #[inline(always)]
    fn apply_pair(&self, residual: f64, rhs: f64) -> (f64, f64) {
        match *self {
            Self::Multiply(s) => (residual * s, rhs * s),
            Self::Divide(d) => (residual / d, rhs / d),
        }
    }

    #[inline(always)]
    fn apply(&self, value: f64) -> f64 {
        match *self {
            Self::Multiply(reciprocal) => value * reciprocal,
            Self::Divide(divisor) => value / divisor,
        }
    }
}

// With a single RHS we can eliminate it alongside the matrix. Only take
// this route when a row permutation proves strong diagonal dominance.
// Otherwise return the unmodified system to the ordinary guarded LU.
impl Matrix {
    pub(crate) fn dominant_step(&self, b: &[f64], x: &mut Vec<f64>) -> Option<Metrics> {
        match self.dim() {
            1 => self.eliminate::<1>(b, x),
            2 => self.eliminate::<2>(b, x),
            3 => self.eliminate::<3>(b, x),
            4 => self.eliminate::<4>(b, x),
            5 => self.eliminate::<5>(b, x),
            6 => self.eliminate::<6>(b, x),
            7 => self.eliminate::<7>(b, x),
            8 => self.eliminate::<8>(b, x),
            _ => None,
        }
    }

    fn eliminate<const N: usize>(&self, b: &[f64], x: &mut Vec<f64>) -> Option<Metrics> {
        let factor = crate::profiling::Stage::Factor.enter();
        #[cfg(any(test, feature = "profiling-counters"))]
        let phase = crate::profiling::Phase::Factor.enter();
        let mut lu = [[0.; N]; N];
        let mut divisor = [0.; N];
        let mut rhs = [0.; N];
        for (row, &v) in self.rows().zip(b) {
            let mut col = 0;
            let mut peak = 0.;
            let mut sum = 0.;
            for &(j, a) in row {
                sum += a.abs();
                if a.abs() > peak {
                    peak = a.abs();
                    col = j;
                }
            }
            // In scaled units the largest entry is in [1,2), the
            // remaining absolute row sum is at most 1/4 of that entry
            // (allow 1/3 for rounding). Distinct columns thus give
            // ||B||inf < 3, ||inv(B)||inf <= 3/2 by the maximum
            // component of Bx. Even the 1-norm condition is < 5 N².
            // In original units |row sum| >= 2 peak / 3 also rules
            // out a weak reference in every component.
            if !peak.is_normal() || !sum.is_finite() || sum > 1.25 * peak || divisor[col] != 0. {
                return None;
            }
            let RowScale::Multiply(scale) = RowScale::from_max(peak) else {
                return None;
            };
            divisor[col] = row_divisor(peak);
            rhs[col] = v * scale;
            for &(j, a) in row {
                lu[col][j] = a * scale;
            }
        }
        for k in 0..N {
            let diag = lu[k][k];
            if !(0.5..=4.).contains(&diag.abs()) {
                return None;
            }
            let pivot = diag.abs() * divisor[k];
            for i in k + 1..N {
                let a = lu[i][k];
                // Require a unique winner in the original units and a
                // bounded scaled multiplier. Ties use Dense::numeric.
                if !(a.abs() <= diag.abs() && a.abs() * divisor[i] < pivot) {
                    return None;
                }
                let m = a / diag;
                lu[i][k] = m;
                for j in k + 1..N {
                    lu[i][j] -= m * lu[k][j];
                }
                rhs[i] -= m * rhs[k];
            }
        }
        let nnz = lu.iter().flatten().filter(|&&a| a != 0.).count();
        drop(factor);
        #[cfg(any(test, feature = "profiling-counters"))]
        drop(phase);
        let start = Instant::now();
        let _solve = crate::profiling::Stage::Solve.enter();
        #[cfg(any(test, feature = "profiling-counters"))]
        let _phase = crate::profiling::Phase::Solve.enter();
        for i in (0..N).rev() {
            for j in i + 1..N {
                rhs[i] -= lu[i][j] * rhs[j];
            }
            rhs[i] /= lu[i][i];
        }
        if !all_finite(&rhs) || !self.residual_passes(&rhs, b, 1) {
            return None;
        }
        x.clear();
        x.extend_from_slice(&rhs);
        Some(Metrics {
            structural_nnz: self.nnz(),
            factor_nnz: nnz,
            rail_solve: start.elapsed(),
            ..Default::default()
        })
    }
}

const DENSE_PIVOT_TOL: f64 = 1e-3;

enum DenseOrder {
    Scaled,
    Guarded,
    BridgeReplay,
}

impl DenseOrder {
    fn new(scaled: bool) -> Self {
        if scaled {
            Self::Scaled
        } else {
            Self::Guarded
        }
    }
}

#[cfg(test)]
thread_local! {
    pub(crate) static DENSE_FACTORS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

// A new bias or block must search for pivots from scratch. Only the
// allocations of the previous direct dense solve can cross that boundary.
#[derive(Debug, Default)]
pub(crate) struct DenseScratch(Option<Dense>);

impl DenseScratch {
    pub(crate) fn recycle(&mut self, factor: Factorization) {
        if let Factors::Direct(Lu::Dense(dense)) = factor.factors {
            self.0 = Some(dense);
        }
    }
}

#[derive(Debug, Default)]
struct Dense {
    rcond: f64,
    repivoted: bool,
    weak_reference: Option<bool>,
    n: usize,
    lu: Vec<f64>,
    piv: Vec<usize>,
    row_divisors: Vec<f64>,
    refinement: Refinement,
}
impl Dense {
    #[cfg(test)]
    fn factor(a: &Matrix, scaled_pivots: bool) -> Result<Self> {
        Self::default().factor_ordered(a, DenseOrder::new(scaled_pivots))
    }

    fn factor_ordered(mut self, a: &Matrix, order: DenseOrder) -> Result<Self> {
        #[cfg(test)]
        DENSE_FACTORS.set(DENSE_FACTORS.get() + 1);
        self.numeric(a, order, None)?;
        Ok(self)
    }

    fn refactor(&mut self, a: &Matrix, order: DenseOrder) -> Result<()> {
        let mut rows = [0; DENSE_MAX];
        rows[..self.n].copy_from_slice(&self.piv);
        self.numeric(a, order, Some(&rows[..self.n]))
    }

    fn numeric(&mut self, a: &Matrix, order: DenseOrder, locked: Option<&[usize]>) -> Result<()> {
        let n = a.dim();
        self.n = n;
        self.repivoted = false;
        self.weak_reference = None;
        let (lu, piv, row_divisors) = (&mut self.lu, &mut self.piv, &mut self.row_divisors);
        lu.clear();
        lu.resize(n * n, 0.);
        piv.clear();
        piv.extend(0..n);
        row_divisors.clear();
        row_divisors.reserve(n);
        let mut column_max = [0_f64; DENSE_MAX];
        let mut column_sum = [0_f64; DENSE_MAX];
        for (i, r) in a.rows().enumerate() {
            // Unsigned magnitudes sort every NaN above infinity. A floating
            // max would silently discard a NaN next to a finite coefficient.
            let max = f64::from_bits(r.iter().map(|&(_, v)| v.abs().to_bits()).max().unwrap_or(0));
            pivot(max)?;
            let divisor = row_divisor(max);
            row_divisors.push(divisor);
            let scaling = RowScale::new(divisor);
            for &(j, v) in r {
                let scaled = scaling.apply(v);
                lu[i * n + j] = scaled;
                column_max[j] = column_max[j].max(scaled.abs());
                column_sum[j] += scaled.abs();
            }
        }
        for k in 0..n {
            // Non-native Newton trajectories have a byte-stable pivot order.
            // Compare in original units there, still eliminating scaled rows.
            let magnitude = |i: usize| {
                let v = lu[i * n + k].abs();
                if matches!(order, DenseOrder::Scaled) {
                    v
                } else {
                    v * row_divisors[piv[i]]
                }
            };
            let mut p = if let Some(rows) = locked {
                // Replay swaps in the same coordinates as a full search. A
                // healthy pivot alone doesn't preserve rounding: max_by
                // selects the last equal row in the remaining column.
                let p = k + piv[k..].iter().position(|&row| row == rows[k]).unwrap();
                let chosen = magnitude(p);
                let diagonal = lu[p * n + k].abs();
                pivot(chosen)?;
                for i in k..n {
                    if i == p {
                        continue;
                    }
                    let other = magnitude(i);
                    if !other.is_finite()
                        || other > chosen
                        || (other == chosen && i > p)
                        || diagonal <= DENSE_PIVOT_TOL * lu[i * n + k].abs()
                    {
                        return Err(error("dense pivot order changed"));
                    }
                }
                p
            } else {
                (k..n)
                    .max_by(|&i, &j| magnitude(i).total_cmp(&magnitude(j)))
                    .unwrap()
            };
            if locked.is_none() && matches!(order, DenseOrder::Guarded) {
                // Bound multiplier growth even when the original units
                // favor an almost vanishing entry in the scaled column.
                let best = (k..n)
                    .max_by(|&i, &j| lu[i * n + k].abs().total_cmp(&lu[j * n + k].abs()))
                    .unwrap();
                if lu[p * n + k].abs() < DENSE_PIVOT_TOL * lu[best * n + k].abs() {
                    p = best;
                    self.repivoted = true;
                }
            }
            let diagonal = lu[p * n + k];
            pivot(diagonal)?;
            // Test numerical rank in the scaled matrix. Use each original
            // column's max norm so a small drain conductance is not judged
            // against an unrelated voltage constraint or transconductance.
            if diagonal.abs() <= n as f64 * f64::EPSILON * column_max[k] {
                return Err(error("singular dense matrix pivot"));
            }
            if p != k {
                piv.swap(k, p);
                let (top, bottom) = lu.split_at_mut(p * n);
                top[k * n..(k + 1) * n].swap_with_slice(&mut bottom[..n]);
            }
            // The pivot row is disjoint from every trailing row. Only
            // independent columns can run together, never successive pivots.
            let (top, below) = lu.split_at_mut((k + 1) * n);
            let upper = &top[k * n + k + 1..];
            for row in below.chunks_exact_mut(n) {
                let m = row[k] / diagonal;
                row[k] = m;
                for (v, &a) in row[k + 1..].iter_mut().zip(upper) {
                    *v -= m * a;
                }
            }
        }
        // A roundoff pivot can clear the local column test. Estimate the
        // condition of B = D⁻¹ A in a bounded number of triangular solves.
        let norm = column_sum[..n].iter().copied().fold(0., f64::max);
        // Reuse the column buffers for the probe and permutation scratch.
        // Each solve writes its scratch entries before reading them.
        let inverse = crate::sparse_lu::inverse_norm_1(&mut column_sum[..n], |probe, transpose| {
            self.solve_scaled(probe, transpose, &mut column_max[..n])
        });
        self.rcond = (norm * inverse).recip();
        if n != 0 && self.rcond <= n as f64 * f64::EPSILON {
            return Err(error("ill-conditioned dense matrix"));
        }
        Ok(())
    }
    fn solve_into(&self, b: &[f64], mut x: Vec<f64>) -> Vec<f64> {
        x.clear();
        x.extend(
            self.piv
                .iter()
                .map(|&i| RowScale::new(self.row_divisors[i]).apply(b[i])),
        );
        Self::triangular_solve(self.n, &self.lu, &mut x);
        x
    }

    // PB = LU. Apply B⁻¹ or B⁻ᵀ without scaling an already scaled probe.
    fn solve_scaled(&self, x: &mut [f64], transpose: bool, work: &mut [f64]) {
        // The inverse-norm estimator calls both orientations several times
        // per factor. Expose short, fixed loop bounds to the compiler without
        // changing any pivot, probe or subtraction order.
        match self.n {
            1 => self.solve_probe(1, x, transpose, work),
            2 => self.solve_probe(2, x, transpose, work),
            3 => self.solve_probe(3, x, transpose, work),
            4 => self.solve_probe(4, x, transpose, work),
            5 => self.solve_probe(5, x, transpose, work),
            6 => self.solve_probe(6, x, transpose, work),
            7 => self.solve_probe(7, x, transpose, work),
            8 => self.solve_probe(8, x, transpose, work),
            n => self.solve_probe(n, x, transpose, work),
        }
    }

    #[inline(always)]
    fn solve_probe(&self, n: usize, x: &mut [f64], transpose: bool, work: &mut [f64]) {
        let lu = &self.lu[..n * n];
        let x = &mut x[..n];
        let work = &mut work[..n];
        if transpose {
            for i in 0..n {
                let mut v = x[i];
                for (j, &w) in work[..i].iter().enumerate() {
                    v -= lu[j * n + i] * w;
                }
                work[i] = v / lu[i * n + i];
            }
            for i in (0..n).rev() {
                let mut v = work[i];
                for j in i + 1..n {
                    v -= lu[j * n + i] * work[j];
                }
                work[i] = v;
                x[self.piv[i]] = v;
            }
        } else {
            work.copy_from_slice(x);
            for (v, &i) in x.iter_mut().zip(&self.piv) {
                *v = work[i];
            }
            Self::triangular_solve(n, lu, x);
        }
    }

    #[inline(always)]
    fn triangular_solve(n: usize, lu: &[f64], x: &mut [f64]) {
        for i in 0..n {
            let mut v = x[i];
            for (&a, &y) in lu[i * n..i * n + i].iter().zip(&x[..i]) {
                v -= a * y;
            }
            x[i] = v;
        }
        for i in (0..n).rev() {
            let mut v = x[i];
            for (&a, &y) in lu[i * n + i + 1..(i + 1) * n].iter().zip(&x[i + 1..]) {
                v -= a * y;
            }
            x[i] = v / lu[i * n + i];
        }
    }
}
fn pivot(v: f64) -> Result<()> {
    if v == 0. || !v.is_finite() {
        Err(error("singular or non-finite matrix pivot"))
    } else {
        Ok(())
    }
}

/// Precision of a reusable sparse factor. Existing LU entry points always use FP64.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PrecisionPolicy {
    #[default]
    Fp64,
    /// Equilibrated FP32 triangular solves with certification in the original FP64 equations.
    MixedPx,
}

/// One decision per successful mixed solve, in forward/transpose call order.
/// The caller can append each stamp's log to its checkpoint in that same order.
pub type PxDecisionLog = Vec<PxDecision>;

enum SparseFactors<'a> {
    Rows(Box<LinearLu<'a>>),
    Columns(Box<CscLu<'a>>),
    Mixed(Box<PxFactor<'a>>),
}

/// Forward and adjoint actions on one immutable sparse stamp. Only MixedPx
/// records decisions. Rejected RHSs do not advance the replay log.
pub struct SparseLinearSolver<'a> {
    factors: SparseFactors<'a>,
    log: PxDecisionLog,
    last: Option<PxReport>,
}

impl<'a> SparseLinearSolver<'a> {
    /// Factor an assembled MNA matrix. The default uses the same sparse
    /// backend, pivots and residual checks as [`LinearLu::factor`].
    pub fn factor(matrix: &'a Matrix, workers: usize, policy: PrecisionPolicy) -> Result<Self> {
        let factors = match policy {
            PrecisionPolicy::Fp64 => SparseFactors::Rows(Box::new(LinearLu::factor(
                matrix,
                &Backend::Sparse,
                workers,
            )?)),
            PrecisionPolicy::MixedPx => {
                if !matrix.columns_in_bounds() {
                    return Err(error("matrix column out of bounds"));
                }
                SparseFactors::Mixed(Box::new(PxFactor::from_matrix(matrix, workers)?))
            }
        };
        Ok(Self::new(factors))
    }

    /// Borrow the original CSC slots directly for repeated RHSs.
    pub fn factor_csc(
        pattern: &'a CscPattern,
        values: &'a [f64],
        workers: usize,
        policy: PrecisionPolicy,
    ) -> Result<Self> {
        let factors = match policy {
            PrecisionPolicy::Fp64 => {
                SparseFactors::Columns(Box::new(LinearLu::factor_csc_with_ordering_policy(
                    pattern,
                    values,
                    workers,
                    OrderingPolicy::default(),
                )?))
            }
            PrecisionPolicy::MixedPx => SparseFactors::Mixed(Box::new(PxFactor::factor(
                pattern,
                values,
                PxConfig {
                    workers,
                    ..PxConfig::default()
                },
            )?)),
        };
        Ok(Self::new(factors))
    }

    fn new(factors: SparseFactors<'a>) -> Self {
        Self {
            factors,
            log: Vec::new(),
            last: None,
        }
    }

    pub fn solve(&mut self, b: &[f64]) -> Result<Vec<f64>> {
        self.solve_system(b, false)
    }

    pub fn solve_transpose(&mut self, b: &[f64]) -> Result<Vec<f64>> {
        self.solve_system(b, true)
    }

    fn solve_system(&mut self, b: &[f64], transpose: bool) -> Result<Vec<f64>> {
        let (x, report) = match (&mut self.factors, transpose) {
            (SparseFactors::Rows(lu), false) => return lu.solve(b),
            (SparseFactors::Rows(lu), true) => return lu.solve_transpose(b),
            (SparseFactors::Columns(lu), _) => return lu.solve_checked(b, transpose),
            (SparseFactors::Mixed(lu), false) => lu.solve(b)?,
            (SparseFactors::Mixed(lu), true) => lu.solve_transpose(b)?,
        };
        self.log.push(report.decision);
        self.last = Some(report);
        Ok(x)
    }

    pub fn decision_log(&self) -> &[PxDecision] {
        &self.log
    }

    pub fn take_decision_log(&mut self) -> PxDecisionLog {
        std::mem::take(&mut self.log)
    }

    /// Certificate for the last successful mixed solve in either orientation.
    pub fn last_px_report(&self) -> Option<PxReport> {
        self.last
    }
}

/// Reusable sparse LU bound to the original CSC stamp for residual checks.
pub struct CscLu<'a> {
    backend: HelixLu,
    pattern: &'a CscPattern,
    values: &'a [f64],
    work: Vec<f64>,
    rows: Vec<[f64; 3]>,
    refinement: Refinement,
}

impl<'a> LinearLu<'a> {
    /// Factor CSC slots directly. Ordering is selected after row matching.
    pub fn factor_csc_with_ordering_policy(
        pattern: &'a CscPattern,
        values: &'a [f64],
        workers: usize,
        policy: OrderingPolicy,
    ) -> Result<CscLu<'a>> {
        Ok(CscLu {
            backend: HelixLu::factor_with_policy(pattern, values, workers, policy)?,
            pattern,
            values,
            work: vec![0.; pattern.n],
            rows: vec![[0.; 3]; pattern.n],
            refinement: Refinement::default(),
        })
    }
}

impl CscLu<'_> {
    pub fn ordering_selection(&self) -> OrderingSelection {
        self.backend.ordering_selection()
    }

    pub fn stats(&self) -> LuStats {
        self.backend.stats()
    }

    pub fn metrics(&self) -> Metrics {
        let s = self.stats();
        Metrics {
            structural_nnz: self.values.len(),
            factor_nnz: s.nnz_l + s.nnz_u + s.nnz_off_block - self.pattern.n,
            off_block_nnz: s.nnz_off_block,
            ..Default::default()
        }
    }

    pub fn solve(&mut self, b: &[f64]) -> Result<Vec<f64>> {
        self.solve_checked(b, false)
    }

    pub fn solve_transpose(&mut self, b: &[f64]) -> Result<Vec<f64>> {
        self.solve_checked(b, true)
    }

    fn solve_checked(&mut self, b: &[f64], transpose: bool) -> Result<Vec<f64>> {
        let a = self.pattern;
        if b.len() != a.n || !all_finite(b) {
            return Err(error("invalid LU right hand side"));
        }
        let mut solve = |rhs: &[f64], mut x: Vec<f64>| {
            x.clear();
            x.extend_from_slice(rhs);
            if transpose {
                self.backend.solve_transpose(&mut x, &mut self.work);
            } else {
                self.backend.solve(&mut x, &mut self.work);
            }
            Ok(x)
        };
        // Accumulate compensated row residuals in original CSC order for
        // either direction without assembling a second copy of the matrix.
        let measure = |x: &[f64], r: &mut [f64]| {
            r.copy_from_slice(b);
            for (row, v) in self.rows.iter_mut().zip(b) {
                *row = [0., v.abs(), 0.];
            }
            for (j, p) in a.col_ptr.windows(2).enumerate() {
                for s in p[0]..p[1] {
                    let i = a.row_idx[s];
                    let (i, j) = if transpose { (j, i) } else { (i, j) };
                    let [tail, scale, peak] = &mut self.rows[i];
                    *scale += subtract_product(&mut r[i], tail, self.values[s], x[j]).abs();
                    *peak = peak.max(self.values[s].abs());
                }
            }
            let mut check = ResidualCheck::default();
            for ((v, &rhs), &[tail, scale, peak]) in r.iter_mut().zip(b).zip(&self.rows) {
                *v += tail;
                check.row(rhs, *v, scale, peak, 0);
            }
            check
        };
        let mut x = solve(b, Vec::new())?;
        let (check, _) = refine_solution(&mut x, &mut self.refinement, false, measure, solve)?;
        if !all_finite(&x) || check.score() > 1. {
            return Err(error("CSC solve failed residual check"));
        }
        Ok(x)
    }
}

#[cfg(test)]
thread_local! {
    pub(crate) static SPARSE_ANALYSES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

#[derive(Debug)]
enum ResidualSlots {
    None,
    U16(Vec<[u16; 2]>),
    U32(Vec<[u32; 2]>),
}

impl ResidualSlots {
    #[inline(always)]
    fn row_sum(
        &self,
        slots: std::ops::Range<usize>,
        csc: &[f64],
        x: &[f64],
        scale: f64,
    ) -> Option<[f64; 3]> {
        match self {
            Self::U16(pairs) => {
                let terms = pairs[slots].iter().map(|&[s, j]| (s as usize, j as usize));
                Some(csc_row_sum(terms, csc, x, scale))
            }
            Self::U32(pairs) => {
                let terms = pairs[slots].iter().map(|&[s, j]| (s as usize, j as usize));
                Some(csc_row_sum(terms, csc, x, scale))
            }
            Self::None => None,
        }
    }
}

#[derive(Debug)]
struct SparseSlots {
    pattern: CscPattern,
    csr_to_csc: Vec<usize>,
    csc_to_csr: Vec<usize>,
    // Bind both gather indices (CSC slot and column index) in one compact
    // CSR-ordered stream for both Full-MNA and Reduced Newton residual screens.
    residual_slots: ResidualSlots,
    #[cfg(test)]
    residual_scans: AtomicUsize,
    long_rows: Vec<(usize, std::ops::Range<usize>)>,
    residual_segments: Vec<std::ops::Range<usize>>,
    diagonal: Vec<usize>,
    // Row-relative slots work for both frozen and unpacked CSR stamps.
    csr_diagonal: Vec<Option<usize>>,
}

impl SparseSlots {
    fn first_diagonal(i: usize, row: &[(usize, f64)]) -> Option<usize> {
        row.iter().position(|&(j, _)| j == i)
    }

    fn weak_rows(&self, a: &Matrix, diagonal: &mut [f64], queue: &mut [f64]) -> bool {
        // Only the locations are invariant. Read the current numeric stamp,
        // including stored zeros, before the original ordered component walk.
        for (i, (d, &slot)) in diagonal.iter_mut().zip(&self.csr_diagonal).enumerate() {
            *d = slot.map_or(0., |p| a.row(i)[p].1);
        }
        visit_components(|i| a.row(i).iter().copied(), diagonal, queue, |_| true)
    }

    // The pattern was just analyzed or belongs to the frozen transient
    // workspace. A column refresh may already have copied a prefix.
    fn gather_frozen(
        &self,
        entries: &[(usize, f64)],
        values: &mut [f64],
        start: usize,
        workers: usize,
    ) -> Result<()> {
        let sources = &self.csc_to_csr[start..];
        let lanes = linear_workers(workers, sources.len());
        parallel_chunks(&mut values[start..], CHUNK_CSC, lanes, |offset, out| {
            for (dst, &src) in out.iter_mut().zip(&sources[offset..]) {
                *dst = entries[src].1;
            }
        })
    }

    fn gather(&self, a: &Matrix, values: &mut [f64], workers: usize) -> bool {
        let pattern = &self.pattern;
        if a.dim() != pattern.n || a.nnz() != values.len() || values.len() != self.csr_to_csc.len()
        {
            return false;
        }
        // The inverse map gives each job disjoint CSC destinations. Verify
        // both coordinates even for packed inputs with the original nnz.
        let lanes = linear_workers(workers, values.len());
        if let Some(flat) = a.flat.as_ref().filter(|_| lanes > 1) {
            let jobs = values.chunks_mut(CHUNK_CSC).enumerate();
            return parallel_jobs(jobs, lanes, |(chunk, out)| {
                for (s, dst) in (chunk * CHUNK_CSC..).zip(out) {
                    let src = self.csc_to_csr[s];
                    let (j, v) = flat.entries[src];
                    let i = pattern.row_idx[s];
                    if j >= pattern.n
                        || !(flat.offsets[i]..flat.offsets[i + 1]).contains(&src)
                        || !(pattern.col_ptr[j]..pattern.col_ptr[j + 1]).contains(&s)
                    {
                        return Err(error("sparse matrix structure changed"));
                    }
                    *dst = v;
                }
                Ok(())
            })
            .is_ok();
        }
        let mut slots = self.csr_to_csc.as_slice();
        for (i, row) in a.rows().enumerate() {
            let (targets, rest) = slots.split_at(row.len());
            slots = rest;
            for (&(j, v), &dst) in row.iter().zip(targets) {
                if j >= pattern.n
                    || pattern.row_idx[dst] != i
                    || !(pattern.col_ptr[j]..pattern.col_ptr[j + 1]).contains(&dst)
                {
                    return false;
                }
                values[dst] = v;
            }
        }
        true
    }
    // The CSC walk starts roots in index order. A positive diagonal
    // reached by a strong edge from any earlier positive column cannot
    // start a component, even for directed device stamps. For each
    // remaining possible root, prove its shunt alone exceeds the limit
    // for the entire matrix. Recheck both facts on every numeric stamp:
    // frozen slots may open, reverse direction or lose their ground.
    fn rooted_columns(&self, flat: &FlatRows, csc: &[f64], diagonal: &[f64], peak: f64) -> bool {
        let limit = weak_shunt_limit(peak);
        let threshold = rank_threshold(diagonal.len()) * peak;
        for (i, &d) in diagonal.iter().enumerate() {
            // Missing MNA constraint diagonals are outside the positive
            // graph. A stored diagonal that becomes tiny needs the full walk.
            if !d.is_finite() || (d.abs() <= threshold && self.diagonal[i] != usize::MAX) {
                return false;
            }
            if d <= 0. {
                continue;
            }
            let incoming = flat.offsets[i]..flat.offsets[i + 1];
            if flat.entries[incoming.clone()]
                .iter()
                .zip(&self.csr_to_csc[incoming])
                .take_while(|&(&(j, _), _)| j < i)
                .any(|(&(j, _), &s)| diagonal[j] > 0. && strong_branch(csc[s], d, diagonal[j]))
            {
                continue;
            }
            let mut branches = 0.;
            let mut positive = false;
            let column = self.pattern.col_ptr[i]..self.pattern.col_ptr[i + 1];
            for (&j, &v) in self.pattern.row_idx[column.clone()]
                .iter()
                .zip(&csc[column])
            {
                if i != j {
                    positive |= v > 0.;
                    branches -= v;
                }
            }
            if !positive && (d - branches).abs() <= limit {
                return false;
            }
        }
        true
    }

    fn analyze(a: &Matrix, _reduced: bool) -> Result<Arc<Self>> {
        #[cfg(test)]
        SPARSE_ANALYSES.set(SPARSE_ANALYSES.get() + 1);
        let crate::sparse_lu::PatternMap {
            pattern,
            csr_to_csc,
        } = CscPattern::from_matrix(a)?;
        let mut csc_to_csr = vec![0; csr_to_csc.len()];
        for (csr, &dst) in csr_to_csc.iter().enumerate() {
            csc_to_csr[dst] = csr;
        }
        let residual_slots = if a.dim() <= u16::MAX as usize + 1
            && pattern.row_idx.len() <= u16::MAX as usize + 1
            && csr_to_csc.len() <= u16::MAX as usize + 1
        {
            ResidualSlots::U16(
                csr_to_csc
                    .iter()
                    .zip(a.rows().flatten())
                    .map(|(&s, &(j, _))| [s as u16, j as u16])
                    .collect(),
            )
        } else if a.dim() <= u32::MAX as usize
            && pattern.row_idx.len() <= u32::MAX as usize
            && csr_to_csc.len() <= u32::MAX as usize
        {
            ResidualSlots::U32(
                csr_to_csc
                    .iter()
                    .zip(a.rows().flatten())
                    .map(|(&s, &(j, _))| [s as u32, j as u32])
                    .collect(),
            )
        } else {
            ResidualSlots::None
        };
        // Split long rail rows once. Their dot products and absolute scales use
        // identical segment boundaries for all worker counts.
        let mut long_rows = Vec::new();
        let mut residual_segments = Vec::new();
        let mut diagonal = Vec::with_capacity(a.dim());
        let mut csr_diagonal = Vec::with_capacity(a.dim());
        let mut offset = 0;
        for (i, row) in a.rows().enumerate() {
            let slot = Self::first_diagonal(i, row);
            csr_diagonal.push(slot);
            diagonal.push(slot.map_or(usize::MAX, |p| csr_to_csc[offset + p]));
            let end = offset + row.len();
            if row.len() >= 2048 {
                let first = residual_segments.len();
                for k in (offset..end).step_by(256) {
                    residual_segments.push(k..end.min(k + 256));
                }
                long_rows.push((i, first..residual_segments.len()));
            }
            offset = end;
        }
        Ok(Arc::new(Self {
            pattern,
            csr_to_csc,
            csc_to_csr,
            residual_slots,
            #[cfg(test)]
            residual_scans: AtomicUsize::new(0),
            long_rows,
            residual_segments,
            diagonal,
            csr_diagonal,
        }))
    }
}

#[test]
fn csr_diagonal_slots_read_live_values_at_zero_ulp() -> Result<()> {
    // Match the first occurrence even in a raw row with repeated indices.
    let row = [(2, 1.), (1, -0.), (1, 3.)];
    assert_eq!(SparseSlots::first_diagonal(1, &row), Some(1));
    assert_eq!(SparseSlots::first_diagonal(0, &row), None);

    let trace = |workers| -> Result<_> {
        let mut a = Matrix::new(4);
        a.replace_row(0, vec![(0, 1.25), (1, -1.)]);
        a.replace_row(1, vec![(0, -1.), (1, 1.)]);
        a.replace_row(2, vec![(3, 1.)]);
        a.replace_row(3, vec![(2, 1.), (3, 1.)]);
        let mut f = SparseFactor::analyze_limited(&a, workers, usize::MAX)?;
        assert_eq!(f.map.plan.csr_diagonal, [Some(0), Some(1), None, Some(1)]);
        let mut bits = Vec::new();
        for weak in [false, true] {
            if weak {
                a.freeze();
                a.add(0, 0, 1e-9 - 0.25);
                a.add(3, 3, -1.);
            }
            f.factor(&a)?;
            let mut x = [0.; 4];
            f.solve_rows(&a, &[1., -0.5, 0.25, 2.], &mut x);
            assert_eq!(f.row_warnings, Some((false, weak)));
            bits.extend(x.map(f64::to_bits));
        }
        Ok(bits)
    };
    let serial = trace(1)?;
    for workers in [4, 8] {
        assert_eq!(serial, trace(workers)?);
    }
    Ok(())
}

// Shared by recovery lanes for one frozen normal matrix. Scaling, pivots,
// activity flags and all writable factor storage remain worker-local.
#[derive(Clone)]
pub(crate) struct NewtonPlan {
    slots: Arc<SparseSlots>,
    symbolic: Arc<crate::sparse_lu::Symbolic>,
}

impl std::fmt::Debug for NewtonPlan {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("NewtonPlan")
            .field("n", &self.slots.pattern.n)
            .finish_non_exhaustive()
    }
}

impl NewtonPlan {
    /// Frozen CSC structure and the slot of each entry in the assembled CSR rows.
    pub(crate) fn slots(&self) -> (&CscPattern, &[usize]) {
        (&self.slots.pattern, &self.slots.csr_to_csc)
    }

    pub(crate) fn analyze(a: &Matrix) -> Result<Self> {
        Self::analyze_with_ordering(a, OrderingPolicy::AmdDefault)
    }

    pub(crate) fn analyze_with_ordering(a: &Matrix, policy: OrderingPolicy) -> Result<Self> {
        let slots = SparseSlots::analyze(a, false)?;
        let symbolic = HelixLu::newton_plan_with_ordering(&slots.pattern, policy)?;
        Ok(Self { slots, symbolic })
    }
}

// Both Schur levels need CSC indices, but a successful second reduction
// never needs the first level's LU schedule. Share even a failed analysis
// across workers while keeping pivot decisions and numeric storage private.
#[derive(Clone, Debug)]
pub(crate) struct ReducedPlan {
    slots: Arc<SparseSlots>,
    // Clones made before the first solve must also share the lazy analysis.
    schedule: Arc<OnceLock<Result<NewtonPlan>>>,
}

impl ReducedPlan {
    pub(crate) fn analyze(a: &Matrix) -> Result<Self> {
        Ok(Self {
            slots: SparseSlots::analyze(a, true)?,
            schedule: Arc::default(),
        })
    }

    pub(crate) fn slots(&self) -> (&CscPattern, &[usize]) {
        (&self.slots.pattern, &self.slots.csr_to_csc)
    }

    pub(crate) fn factorization(&self, a: &Matrix, workers: usize) -> Result<Factorization> {
        let plan = self
            .schedule
            .get_or_init(|| {
                Ok(NewtonPlan {
                    slots: self.slots.clone(),
                    symbolic: HelixLu::reduced_plan(&self.slots.pattern)?,
                })
            })
            .as_ref()
            .map_err(Clone::clone)?;
        Ok(Factorization::from_newton_plan(a, workers, plan))
    }
}

/// A caller-owned structural cache for a sequence of numeric analyses.
/// Each returned factor remains independent when the slot is rebound.
#[derive(Clone, Default)]
pub struct PlanSlot {
    slots: Option<Arc<SparseSlots>>,
    symbolic: Option<Arc<crate::sparse_lu::Symbolic>>,
}

impl PlanSlot {
    pub(crate) fn bind(a: &Matrix) -> Result<Self> {
        Ok(Self {
            slots: Some(SparseSlots::analyze(a, false)?),
            symbolic: None,
        })
    }
}

/// Reusable sparse factorization for row-assembled Newton matrices. Analyze
/// once per structure, factor on the first iteration of each stage, and
/// refactor on later iterations. Matrix slots may cross through numeric zero.
/// After a rejected load, call [`Self::factor`] with the analyzed pattern
/// before solving again.
pub struct SparseFactor {
    backend: HelixLu,
    workers: usize,
    jacobian: crate::sparse_lu::JacobianChanges,
    // Only matrix-dependent checks can be reused for another RHS.
    // Keep the CSR rank and weak-reference flags separate because
    // they trigger different refinement policies.
    row_warnings: Option<(bool, bool)>,
    csc_warning: Option<bool>,
    // Strong components of an earlier stamp. Valid only while every edge
    // that defines them passes the same tests on the current stamp.
    partition: weak_partition::ComponentPartition,
    // The same Schur factor can be checked with different cancellation
    // bounds on a chord. Keep the exact scales with its inverse norm.
    schur_scales: Vec<f64>,
    schur_inverse: Option<f64>,
    // Interior Newton can swap its output buffer before strict endpoint
    // verification. Retain the exact RHS and unrefined correction together.
    csc_candidate: Vec<f64>,
    pending_x: Vec<f64>,
    // Survives a numeric update, unlike the candidate itself.
    uncertified: bool,
    reach: crate::sparse_lu::Reach,
    refinement: Refinement,
    work: Vec<f64>,
    chunk_errors: Vec<ResidualCheck>,
    map: FactorMap,
    changed_columns: Vec<usize>,
    residual_segments: Vec<[f64; 3]>,
    values: Vec<f64>,
}

// Keep the per-row dot product in the solver loop, even when that loop
// also supports segmented reductions of long supply rails.
#[inline(always)]
fn csc_row_sum(
    mut terms: impl Iterator<Item = (usize, usize)>,
    values: &[f64],
    x: &[f64],
    mut scale: f64,
) -> [f64; 3] {
    let mut ax = 0.;
    // Nonnegative finite binary64 values have the same integer ordering.
    // Non-finite terms fail the residual check below.
    let mut max = 0_u64;
    while let Some((slot, j)) = terms.next() {
        let a = values[slot];
        let term = a * x[j];
        ax += term;
        scale += term.abs();
        let Some((slot, j)) = terms.next() else {
            max = max.max(a.abs().to_bits());
            break;
        };
        let b = values[slot];
        // Only the integer magnitude comparisons are grouped. Both dot
        // products still accumulate one term at a time in CSR order.
        max = max.max(a.abs().to_bits().max(b.abs().to_bits()));
        let term = b * x[j];
        ax += term;
        scale += term.abs();
    }
    [ax, scale, f64::from_bits(max)]
}

fn project_homogeneous(flat: &FlatRows, map: &[usize], csc: &[f64], b: &[f64], x: &mut [f64]) {
    for (row, &rhs) in flat.offsets.windows(2).zip(b) {
        if rhs == 0. {
            let mut terms =
                (row[0]..row[1]).filter(|&s| csc[map[s]] != 0. && x[flat.entries[s].0] != 0.);
            if let (Some(s), None) = (terms.next(), terms.next()) {
                x[flat.entries[s].0] = 0.;
            }
        }
    }
}

// Only refinement needs a mutable solution. Deferred candidates borrow
// the stamp retained by the backend and keep the raw solution for replay.
enum CscCandidate<'a> {
    Existing {
        stamp: &'a [f64],
        x: &'a mut Vec<f64>,
    },
    Pending(&'a [f64]),
}

impl SparseFactor {
    pub(crate) fn dim(&self) -> usize {
        self.map.plan.pattern.n
    }

    pub fn analyze(a: &Matrix) -> Result<Self> {
        Self::analyze_limited(a, 1, usize::MAX)
    }

    // Adopt the existing numeric LU of the equilibrated DC stamp. Only
    // the pattern comes from the original matrix, never its unscaled values.
    pub(crate) fn from_equilibrated(
        a: &Matrix,
        pattern: &CscPattern,
        backend: HelixLu,
        values: Vec<f64>,
    ) -> Result<Self> {
        let slots = SparseSlots::analyze(a, false)?;
        if slots.pattern.col_ptr != pattern.col_ptr || slots.pattern.row_idx != pattern.row_idx {
            return Err(error("DC factor pattern mismatch"));
        }
        Ok(Self::new(a, slots, backend, 1, values, false))
    }

    pub(crate) fn equilibrated_values(&self) -> &[f64] {
        &self.values
    }

    fn analyze_limited(a: &Matrix, workers: usize, limit: usize) -> Result<Self> {
        let slots = SparseSlots::analyze(a, false)?;
        let mut values = vec![0.; slots.csr_to_csc.len()];
        if let Some(flat) = &a.flat {
            slots.gather_frozen(&flat.entries, &mut values, 0, workers)?;
        } else {
            for ((_, v), &dst) in a.rows().flatten().zip(&slots.csr_to_csc) {
                values[dst] = *v;
            }
        }
        let backend =
            HelixLu::analyze_limited(&slots.pattern, Some(&values), workers, None, limit)?;
        Ok(Self::new(a, slots, backend, workers, values, true))
    }

    /// Recompute weighted matching and scaling, reusing only an identical
    /// ordered pattern and matching from this slot.
    pub fn analyze_with(a: &Matrix, slot: &mut PlanSlot) -> Result<Self> {
        let mut values = vec![0.; a.nnz()];
        if !slot
            .slots
            .as_ref()
            .is_some_and(|map| map.gather(a, &mut values, 1))
        {
            *slot = PlanSlot::bind(a)?;
            for ((_, v), &dst) in a
                .rows()
                .flatten()
                .zip(&slot.slots.as_ref().unwrap().csr_to_csc)
            {
                values[dst] = *v;
            }
        }
        let slots = slot.slots.as_ref().unwrap().clone();
        let backend =
            HelixLu::analyze_with(&slots.pattern, Some(&values), 1, Some(&mut slot.symbolic))?;
        Ok(Self::new(a, slots, backend, 1, values, true))
    }

    fn new(
        a: &Matrix,
        slots: Arc<SparseSlots>,
        backend: HelixLu,
        workers: usize,
        values: Vec<f64>,
        numeric_matching: bool,
    ) -> Self {
        Self {
            row_warnings: None,
            csc_warning: None,
            partition: Default::default(),
            schur_scales: Vec::new(),
            schur_inverse: None,
            csc_candidate: Vec::with_capacity(if numeric_matching { 0 } else { 2 * a.dim() }),
            pending_x: Vec::new(),
            uncertified: false,
            reach: crate::sparse_lu::Reach::new(a.dim()),
            refinement: if numeric_matching {
                Refinement::default()
            } else {
                Refinement {
                    residual: Vec::with_capacity(a.dim()),
                    candidate: Vec::with_capacity(a.dim()),
                }
            },
            work: vec![0.; a.dim()],
            chunk_errors: vec![ResidualCheck::default(); a.dim().div_ceil(512)],
            // Both panel and compact schedules accept certified BDF changes.
            changed_columns: if numeric_matching {
                Vec::with_capacity(a.dim() / 4)
            } else {
                Vec::new()
            },
            residual_segments: vec![[0.; 3]; slots.residual_segments.len()],
            backend,
            workers: workers.max(1),
            jacobian: Default::default(),
            map: FactorMap {
                plan: slots,
                factor_gen: None,
                validated: AtomicUsize::new(0),
                rank: OnceLock::new(),
            },
            values,
        }
    }

    pub(crate) fn csr_to_csc(&self) -> &FactorMap {
        &self.map
    }

    // A reduced CSC solve can satisfy its own residual after roundoff
    // lifts a null mode. Let the caller verify rank on the original stamp.
    pub(crate) fn csc_rank_warning(&self) -> bool {
        self.csc_warning == Some(true)
    }

    pub(crate) fn pivot_warning(&self, full_dim: usize) -> bool {
        self.backend.rank_warning(full_dim)
    }

    // If |delta S| has row sums bounded by eps * D, the relative
    // perturbation is bounded by eps * ||S^-1 D||_inf. Estimate this
    // as ||D S^-T||_1, independently of the Newton right-hand side.
    pub(crate) fn schur_rank_warning(&mut self, scales: &[f64], full_dim: usize) -> bool {
        if self.pivot_warning(full_dim) {
            return true;
        }
        // The pivot test and threshold depend on full_dim. Only the
        // estimate of ||D S^-T||_1 is independent of that dimension.
        if let Some(estimate) = self.schur_inverse {
            if crate::sparse_lu::same_stamp(&self.schur_scales, scales) {
                return estimate.recip() <= schur_warning_threshold(full_dim);
            }
        }
        if self.backend.schur_pivot_margin(
            scales,
            schur_warning_threshold(full_dim),
            &mut self.work,
        ) {
            return false;
        }
        let probe = &mut self.refinement.residual;
        probe.resize(scales.len(), 0.);
        let estimate = crate::sparse_lu::inverse_norm_1(probe, |x, transpose| {
            if !transpose {
                self.backend.solve_transpose(x, &mut self.work);
            }
            for (v, d) in x.iter_mut().zip(scales) {
                *v *= d;
            }
            if transpose {
                self.backend.solve(x, &mut self.work);
            }
        });
        self.schur_scales.clear();
        self.schur_scales.extend_from_slice(scales);
        self.schur_inverse = Some(estimate);
        estimate.recip() <= schur_warning_threshold(full_dim)
    }

    pub(crate) fn certify_column_maxima(&mut self) {
        self.backend.certify_column_maxima(&self.values);
    }

    // A Newton factor can predate the final unlimited evaluation. Reuse
    // only a complete, well-pivoted factor of the exact physical stamp.
    pub(crate) fn matches_bias(&self, a: &Matrix) -> bool {
        let n = a.dim();
        let Some(values) = self.backend.unscaled_input() else {
            return false;
        };
        if !self.backend.is_valid()
            || self.dim() != n
            || self.stats().min_pivot_ratio < 1.
            || self.pivot_warning(n)
        {
            return false;
        }
        let p = &self.map.plan.pattern;
        let csc = Csc::from(a);
        p.col_ptr == csc.offsets
            && p.row_idx == csc.row_indices
            && crate::sparse_lu::same_stamp(values, &csc.values)
            && !p.weak_reference_warning(values, &mut vec![0.; n], &mut vec![0.; n])
    }

    // Only for a numeric factor of this workspace's frozen pattern.
    pub(crate) fn same_values(&self, a: &Matrix) -> bool {
        let stamp = self.backend.unscaled_input().unwrap_or(&self.values);
        self.backend.is_valid()
            && a.dim() == self.map.plan.pattern.n
            && a.nnz() == stamp.len()
            && a.flat
                .as_ref()
                .unwrap()
                .entries
                .iter()
                .zip(&self.map.plan.csr_to_csc)
                .all(|((_, v), &s)| v.to_bits() == stamp[s].to_bits())
    }

    // Record only a successfully factored direct transient stamp. Pivoted
    // factors need a separate copy for a chord within the same stage.
    pub(crate) fn record_stage(&mut self, k: f64, values: &[f64]) {
        self.jacobian.commit(&self.backend, k);
        if !self.backend.has_unscaled_input() {
            self.values.copy_from_slice(values);
        }
    }

    pub(crate) fn same_coefficient(&self, k: f64) -> bool {
        self.jacobian.same_k(k)
    }

    pub(crate) fn stage_matches(&self, k: f64, values: &[f64], iter: usize) -> bool {
        self.jacobian.same_k(k) && self.backend.matches_unscaled(values, iter)
    }

    pub(crate) fn reuse_stage(&self, k: f64, values: &[f64], iter: usize) -> bool {
        let matched = self.stage_matches(k, values, iter);
        self.map.validated.store(
            if matched { values.as_ptr() as usize } else { 0 },
            Ordering::Relaxed,
        );
        matched
    }

    pub(crate) fn update_jacobian(&mut self, k: f64, values: &[f64], iter: usize) -> Result<()> {
        // The driver may skip a trial, exchange scratch banks or refresh
        // passive entries. Certify all writers at the immutable CSC boundary.
        let result = self
            .backend
            .update_jacobian(k, values, iter, &mut self.jacobian);
        self.finish_csc_update(result, Some(values))
    }

    // Caller compared every mutable slot against this factor's committed
    // CSC bank. Keep the comparison and numeric update in one borrow.
    pub(crate) fn update_jacobian_with_dirty_cols(
        &mut self,
        k: f64,
        values: &[f64],
        iter: usize,
        dirty_cols: &[u64],
    ) -> Result<()> {
        let result = self.backend.update_jacobian_with_dirty_cols(
            k,
            values,
            iter,
            dirty_cols,
            &mut self.jacobian,
        );
        self.finish_csc_update(result, Some(values))
    }

    pub(crate) fn matches_chord(&self, k: f64, values: &[f64]) -> bool {
        if self.backend.has_unscaled_input() {
            // A chord uses the current locked pivots within a stage.
            return self.reuse_stage(k, values, 1);
        }
        self.jacobian.same_k(k)
            && self.backend.is_valid()
            && self.values.len() == values.len()
            && self
                .values
                .iter()
                .zip(values)
                .all(|(a, b)| a.to_bits() == b.to_bits())
    }

    pub(crate) fn is_compact(&self) -> bool {
        self.backend.is_compact()
    }

    pub(crate) fn take_root_hist(&mut self) -> [u64; 4] {
        self.backend.take_root_hist()
    }

    pub(crate) fn shape(&self) -> Option<crate::sparse_lu::FactorShape> {
        self.backend.shape()
    }

    pub(crate) fn save_retry(&self, out: &mut crate::disk_io::Encoder) {
        self.backend.save_retry(out);
    }

    pub(crate) fn load_retry(&mut self, input: &mut crate::disk_io::Decoder) -> Result<()> {
        self.backend.load_retry(input)
    }

    pub(crate) fn used_reduced_retry(&self) -> bool {
        self.backend.used_reduced_retry()
    }

    pub(crate) fn invalidate_numeric(&mut self) {
        self.invalidate_warnings();
        self.backend.invalidate_numeric();
    }

    fn invalidate_warnings(&mut self) {
        self.map.update(None, None);
        self.clear_solve_cache();
    }

    fn clear_solve_cache(&mut self) {
        self.jacobian.invalidate();
        self.row_warnings = None;
        self.csc_warning = None;
        self.schur_inverse = None;
        self.csc_candidate.clear();
    }

    fn finish_csc_update<T>(&mut self, result: Result<T>, values: Option<&[f64]>) -> Result<T> {
        let previous = (self.csc_warning, self.schur_inverse);
        self.clear_solve_cache();
        let generation = result.is_ok().then(|| self.backend.factor_gen()).flatten();
        self.map.update(generation, values);
        if result.is_ok() && self.backend.same_static_input() {
            (self.csc_warning, self.schur_inverse) = previous;
        }
        result
    }

    fn load(&mut self, a: &Matrix) -> Result<()> {
        self.invalidate_warnings();
        if !self.map.plan.gather(a, &mut self.values, self.workers) {
            // A rejected gather may have overwritten part of the cached stamp.
            self.backend.invalidate_numeric();
            return Err(error("sparse matrix structure changed"));
        }
        Ok(())
    }

    // Linear transient solves use numeric matching. The same frozen
    // pattern can have different optimal matches at different step sizes.
    pub(crate) fn update_linear(&mut self, a: &Matrix) -> Result<bool> {
        // This cache belongs to one frozen transient pattern. Public
        // factor/refactor calls still validate every coordinate in load.
        self.invalidate_warnings();
        let entries = &a.flat.as_ref().unwrap().entries;
        let limit = a.dim() / 4;
        let mut start = 0;
        if limit > 1 && self.backend.can_refresh_columns() {
            // Gear order and step-size changes often touch just the storage
            // columns. Compare every raw slot, even for a replay at equal k.
            self.changed_columns.clear();
            for (j, range) in self.map.plan.pattern.col_ptr.windows(2).enumerate() {
                let mut changed = false;
                let column = range[0]..range[1];
                let sources = &self.map.plan.csc_to_csr[column.clone()];
                for (old, &src) in self.values[column].iter_mut().zip(sources) {
                    let v = entries[src].1;
                    changed |= old.to_bits() != v.to_bits();
                    *old = v;
                }
                if changed {
                    self.changed_columns.push(j);
                    if self.changed_columns.len() == limit {
                        // A broad change will need the full scale pass anyway.
                        start = range[1];
                        break;
                    }
                }
            }
            if self.changed_columns.len() < limit {
                return self
                    .backend
                    .update_linear(&self.values, Some(&self.changed_columns));
            }
        }
        self.map
            .plan
            .gather_frozen(entries, &mut self.values, start, self.workers)?;
        self.backend.update_linear(&self.values, None)
    }

    pub fn factor(&mut self, a: &Matrix) -> Result<()> {
        self.load(a)?;
        self.backend.factor(&self.values)
    }

    pub(crate) fn update_dc(&mut self, a: &Matrix, stage_entry: bool) -> Result<()> {
        self.invalidate_warnings();
        let entries = &a.flat.as_ref().unwrap().entries;
        self.backend
            .update_dc(stage_entry, |s| entries[self.map.plan.csc_to_csr[s]].1)
    }

    // The workspace keeps a separate cache for each frozen matrix pattern.
    pub(crate) fn update_stage(
        &mut self,
        a: &Matrix,
        csc: Option<&[f64]>,
        iter: usize,
        columns: Option<&[usize]>,
    ) -> Result<()> {
        if let Some(v) = csc {
            let result = if let Some(writers) = columns {
                self.backend
                    .update_active(v, iter, writers, &mut self.jacobian)
            } else {
                self.backend.update_csc(iter, v)
            };
            return self.finish_csc_update(result, columns.is_none().then_some(v));
        }
        self.invalidate_warnings();
        let entries = &a.flat.as_ref().unwrap().entries;
        self.backend
            .update(iter, columns, |s| entries[self.map.plan.csc_to_csr[s]].1)
    }

    pub(crate) fn factor_csc(&mut self, v: &[f64]) -> Result<()> {
        self.invalidate_warnings();
        let result = self.backend.factor(v);
        self.finish_csc_update(result, Some(v))
    }
    pub(crate) fn refactor_csc(&mut self, v: &[f64]) -> Result<RefactorStatus> {
        let result = self.backend.refactor(v);
        self.finish_csc_update(result, Some(v))
    }

    #[cfg(test)]
    fn solve_csc(
        &mut self,
        a: &Matrix,
        csc: &[f64],
        b: &[f64],
        workers: usize,
    ) -> Result<Vec<f64>> {
        let mut x = Vec::new();
        self.solve_csc_into(a, csc, b, workers, &mut x, RankPolicy::Strict)?;
        Ok(x)
    }

    // Verify the correction against the assembled (unscaled) CSC values.
    // CSR supplies row traversal order for independent residual reductions.
    pub(crate) fn solve_csc_into(
        &mut self,
        a: &Matrix,
        csc: &[f64],
        b: &[f64],
        workers: usize,
        x: &mut Vec<f64>,
        policy: RankPolicy,
    ) -> Result<()> {
        if policy == RankPolicy::InteriorNewton {
            if self.solve_csc_trial(a, csc, b, workers, x, InteriorScreen::Full)? {
                self.csc_candidate.extend_from_slice(b);
                self.csc_candidate.extend_from_slice(x);
            }
            return Ok(());
        }
        x.resize(b.len(), 0.);
        if self.csc_candidate.len() == 2 * b.len()
            && crate::sparse_lu::same_stamp(&self.csc_candidate[..b.len()], b)
        {
            x.copy_from_slice(&self.csc_candidate[b.len()..]);
        } else {
            self.backend
                .solve_activity(b, x, &mut self.work, &mut self.reach);
        }
        self.discard_pending();
        self.certify_csc_existing(a, csc, b, workers, x, policy)
    }

    // Direct Full Newton can postpone the component walk and the residual
    // until certify_pending. No other caller may use this entry, since both
    // Schur levels read the cached weak-reference flag after a solve.
    pub(crate) fn solve_csc_deferred(
        &mut self,
        a: &Matrix,
        csc: &[f64],
        b: &[f64],
        workers: usize,
        x: &mut Vec<f64>,
    ) -> Result<()> {
        if self.solve_csc_trial(a, csc, b, workers, x, InteriorScreen::Pivots)? {
            self.csc_candidate.extend_from_slice(b);
            self.csc_candidate.extend_from_slice(x);
            self.uncertified = true;
        }
        Ok(())
    }

    pub(crate) fn has_pending(&self) -> bool {
        // Numeric invalidation can erase an owed correction. Certification
        // must still run and reject it even when the replay buffer is empty.
        self.uncertified || !self.csc_candidate.is_empty()
    }

    pub(crate) fn discard_pending(&mut self) {
        self.uncertified = false;
        self.csc_candidate.clear();
    }

    /// Complete the checks postponed by solve_csc_deferred. Return false if
    /// certification had to change the correction, so the iterate built from
    /// it cannot be accepted. The candidate is consumed in every case.
    ///
    /// An unlimited balance pass can overwrite the live CSC bank. Check the
    /// stamp retained with the factor instead of accepting one from the caller.
    pub(crate) fn certify_pending(
        &mut self,
        a: &Matrix,
        workers: usize,
        policy: RankPolicy,
    ) -> Result<bool> {
        let owed = std::mem::take(&mut self.uncertified);
        if self.csc_candidate.is_empty() {
            // A numeric update retired the candidate before it was checked.
            return Ok(!owed);
        }
        let mut pending = std::mem::take(&mut self.csc_candidate);
        let (b, raw) = pending.split_at(pending.len() / 2);
        let result = self.certify_csc(a, b, workers, CscCandidate::Pending(raw), policy);
        // Keep the allocation for the next interior correction.
        pending.clear();
        self.csc_candidate = pending;
        result
    }

    // Return true only for the raw triangular solution. Reduced Newton
    // owns both RHS and output through the immediate strict retry, so it
    // can use that solution without populating the general replay cache.
    pub(crate) fn solve_csc_trial(
        &mut self,
        a: &Matrix,
        csc: &[f64],
        b: &[f64],
        workers: usize,
        x: &mut Vec<f64>,
        screen: InteriorScreen,
    ) -> Result<bool> {
        self.discard_pending();
        x.resize(b.len(), 0.);
        self.backend
            .solve_activity(b, x, &mut self.work, &mut self.reach);
        let warning = match screen {
            InteriorScreen::Full => self.check_csc_warning(a, csc, workers),
            // Do not cache a pass here. csc_warning also covers weak islands.
            InteriorScreen::Pivots => self.backend.rank_warning(a.dim()),
        };
        if !warning && all_finite(x) {
            return Ok(true);
        }
        self.certify_csc_existing(a, csc, b, workers, x, RankPolicy::InteriorNewton)?;
        Ok(false)
    }

    fn check_csc_warning(&mut self, a: &Matrix, csc: &[f64], workers: usize) -> bool {
        Self::check_csc_warning_split(
            &self.backend,
            &self.map.plan,
            &mut self.csc_warning,
            &mut self.partition,
            &mut self.work,
            a,
            csc,
            workers,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn check_csc_warning_split(
        backend: &HelixLu,
        plan: &Arc<SparseSlots>,
        csc_warning: &mut Option<bool>,
        partition: &mut weak_partition::ComponentPartition,
        work: &mut [f64],
        a: &Matrix,
        csc: &[f64],
        workers: usize,
    ) -> bool {
        // The caller keeps the CSC stamp fixed until the next numeric
        // update. In particular an unlimited residual pass changes only b.
        if let Some(warning) = *csc_warning {
            return warning;
        }
        let warning = Self::scan_csc_warning_split(backend, plan, partition, work, a, csc, workers);
        *csc_warning = Some(warning);
        warning
    }

    fn scan_csc_warning_split(
        backend: &HelixLu,
        plan: &Arc<SparseSlots>,
        partition: &mut weak_partition::ComponentPartition,
        work: &mut [f64],
        a: &Matrix,
        csc: &[f64],
        workers: usize,
    ) -> bool {
        // Successful LU already requires finite coefficients and pivots.
        if backend.rank_warning(a.dim()) {
            return true;
        }
        let mut peak = 0_f64;
        for (d, &s) in work.iter_mut().zip(&plan.diagonal) {
            *d = csc.get(s).copied().unwrap_or(0.);
            peak = peak.max(*d);
        }
        let cached = partition.partition_holds(plan, csc, work, workers);
        #[cfg(test)]
        if let Some(warning) = cached {
            assert_eq!(warning, Self::walk_components(plan, csc), "stale partition");
        }
        if let Some(warning) = cached {
            return warning;
        }
        let flat = a.flat.as_ref().unwrap();
        if plan.rooted_columns(flat, csc, work, peak) {
            return false;
        }
        let recorded = partition.record(plan, csc, work);
        #[cfg(test)]
        if let Some(warning) = recorded {
            assert_eq!(
                warning,
                Self::walk_components(plan, csc),
                "recorded partition"
            );
        }
        recorded.unwrap_or_else(|| Self::walk_components(plan, csc))
    }

    // Reference walk from the live CSC diagonal, stopping at the first
    // component with an unresolved shunt.
    #[cold]
    fn walk_components(plan: &SparseSlots, csc: &[f64]) -> bool {
        let p = &plan.pattern;
        let mut diagonal: Vec<_> = plan
            .diagonal
            .iter()
            .map(|&s| csc.get(s).copied().unwrap_or(0.))
            .collect();
        let mut queue = vec![0.; diagonal.len()];
        visit_components(
            |j| (p.col_ptr[j]..p.col_ptr[j + 1]).map(|s| (p.row_idx[s], csc[s])),
            &mut diagonal,
            &mut queue,
            |_| true,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn measure_csc_residual(
        plan: &SparseSlots,
        flat: &FlatRows,
        csc: &[f64],
        b: &[f64],
        x: &[f64],
        workers: usize,
        residual_segments: &mut [[f64; 3]],
        chunk_errors: &mut [ResidualCheck],
    ) -> Result<ResidualCheck> {
        #[cfg(test)]
        plan.residual_scans.fetch_add(1, Ordering::Relaxed);
        let map = &plan.csr_to_csc;
        let sum = |slots: std::ops::Range<usize>, scale: f64| {
            if let Some(res) = plan.residual_slots.row_sum(slots.clone(), csc, x, scale) {
                res
            } else {
                let indices = &map[slots.clone()];
                let row = &flat.entries[slots];
                let terms = indices.iter().zip(row).map(|(&s, &(j, _))| (s, j));
                csc_row_sum(terms, csc, x, scale)
            }
        };
        // With no segmented rails and a single lane the chunk maxima
        // are identical to one ordered pass, including the finite gate.
        if plan.long_rows.is_empty()
            && b.len() <= 4096
            && workers_for(workers, flat.entries.len(), 3 * CHUNK_CSC) == 1
        {
            let mut check = ResidualCheck::default();
            match &plan.residual_slots {
                ResidualSlots::U16(pairs) => {
                    let mut rest = pairs.as_slice();
                    for (offsets, &rhs) in flat.offsets.windows(2).zip(b) {
                        let (row, next) = rest.split_at(offsets[1] - offsets[0]);
                        rest = next;
                        let terms = row.iter().map(|&[s, j]| (s as usize, j as usize));
                        let [ax, scale, max] = csc_row_sum(terms, csc, x, rhs.abs());
                        check.row(rhs, rhs - ax, scale, max, row.len() + 1);
                    }
                }
                ResidualSlots::U32(pairs) => {
                    let mut rest = pairs.as_slice();
                    for (offsets, &rhs) in flat.offsets.windows(2).zip(b) {
                        let (row, next) = rest.split_at(offsets[1] - offsets[0]);
                        rest = next;
                        let terms = row.iter().map(|&[s, j]| (s as usize, j as usize));
                        let [ax, scale, max] = csc_row_sum(terms, csc, x, rhs.abs());
                        check.row(rhs, rhs - ax, scale, max, row.len() + 1);
                    }
                }
                ResidualSlots::None => {
                    for (offsets, &rhs) in flat.offsets.windows(2).zip(b) {
                        let row = offsets[0]..offsets[1];
                        let len = row.len();
                        let [ax, scale, max] = sum(row, rhs.abs());
                        check.row(rhs, rhs - ax, scale, max, len + 1);
                    }
                }
            }
            if !check.eta.is_finite() {
                return Err(error("non-finite CSC residual"));
            }
            Ok(check)
        } else {
            Self::segmented_check(flat, b, workers, sum, residual_segments, chunk_errors, plan)
        }
    }

    // Check an existing correction in original units. Only a failed residual
    // or rank screen can require additional triangular solves for refinement.
    pub(crate) fn certify_csc_existing(
        &mut self,
        a: &Matrix,
        csc: &[f64],
        b: &[f64],
        workers: usize,
        x: &mut Vec<f64>,
        policy: RankPolicy,
    ) -> Result<()> {
        self.certify_csc(
            a,
            b,
            workers,
            CscCandidate::Existing { stamp: csc, x },
            policy,
        )
        .map(|_| ())
    }

    fn certify_csc(
        &mut self,
        a: &Matrix,
        b: &[f64],
        workers: usize,
        candidate: CscCandidate<'_>,
        policy: RankPolicy,
    ) -> Result<bool> {
        if !self.backend.is_valid() {
            return Err(error(
                "CSC certification requires a successful factorization",
            ));
        }
        let (csc, x) = match &candidate {
            CscCandidate::Existing { stamp, x } => (*stamp, x.as_slice()),
            CscCandidate::Pending(raw) => {
                (self.backend.unscaled_input().unwrap_or(&self.values), *raw)
            }
        };
        if b.len() != a.dim()
            || a.dim() != self.map.plan.pattern.n
            || x.len() != b.len()
            || csc.len() != self.map.plan.pattern.row_idx.len()
        {
            return Err(error("wrong CSC correction dimensions"));
        }
        let flat = a.flat.as_ref().unwrap();
        let warning = Self::check_csc_warning_split(
            &self.backend,
            &self.map.plan,
            &mut self.csc_warning,
            &mut self.partition,
            &mut self.work,
            a,
            csc,
            workers,
        );
        #[cfg(any(test, feature = "profiling-counters"))]
        let residual = crate::profiling::Phase::Residual.enter();
        let check = Self::measure_csc_residual(
            &self.map.plan,
            flat,
            csc,
            b,
            x,
            workers,
            &mut self.residual_segments,
            &mut self.chunk_errors,
        )?;
        #[cfg(any(test, feature = "profiling-counters"))]
        drop(residual);
        // Both rank warnings and failed screens use this same measurement.
        if !warning && !check.refine() {
            return Ok(true);
        }
        let (x, original) = match candidate {
            CscCandidate::Existing { x, .. } => (x, None),
            CscCandidate::Pending(raw) => {
                self.pending_x.clear();
                self.pending_x.extend_from_slice(raw);
                (&mut self.pending_x, Some(raw))
            }
        };
        let unchanged = |x: &[f64]| original.is_none_or(|raw| crate::sparse_lu::same_stamp(x, raw));
        let map = &self.map.plan.csr_to_csc;
        let value = |s: usize, _| csc[map[s]];
        // A homogeneous constraint may have just one nonzero term
        // after pivoting through a driven row. Its componentwise error
        // is then one, no matter how small the spurious correction.
        // Try exact zeros first, retaining the original solve if another
        // equation needs the correction or the rank screen fired.
        if !warning && check.eta == 1. {
            self.work.copy_from_slice(x);
            project_homogeneous(flat, map, csc, b, &mut self.work);
            if !a
                .measure_rows::<false>(&self.work, b, None, value, workers)
                .refine()
            {
                x.copy_from_slice(&self.work);
                return Ok(unchanged(x));
            }
        }
        let mut solve = |r: &[f64], mut d: Vec<f64>| {
            d.resize(r.len(), 0.);
            self.backend
                .solve_activity(r, &mut d, &mut self.work, &mut self.reach);
            Ok(d)
        };
        let (refined, alternate) = refine_solution(
            x,
            &mut self.refinement,
            warning,
            |x, r| a.measure_rows::<false>(x, b, Some(r), value, workers),
            &mut solve,
        )?;
        if !warning && refined.score() <= 1. {
            return Ok(unchanged(x));
        }
        if let Err(e) = verify_refined(
            &live_matrix(a, value),
            b,
            x,
            &mut self.refinement.residual,
            alternate,
            policy,
            workers,
            |r| solve(r, std::mem::take(&mut self.refinement.candidate)),
        ) {
            *x = fresh_solve(a, b, policy, workers, value).map_err(|_| e)?.0;
        }
        Ok(unchanged(x))
    }

    fn segmented_check(
        flat: &FlatRows,
        b: &[f64],
        workers: usize,
        sum: impl Fn(std::ops::Range<usize>, f64) -> [f64; 3] + Sync,
        segments: &mut [[f64; 3]],
        errors: &mut [ResidualCheck],
        plan: &SparseSlots,
    ) -> Result<ResidualCheck> {
        // Keep the same segments and fold order even when both passes fit
        // on the caller.
        // A few long rails in a small system rarely pay for both joins.
        // Larger stamps can spread the same fixed 256-term segments.
        let grain = if b.len() <= 4096 {
            3 * CHUNK_CSC
        } else {
            CHUNK_CSC
        };
        let workers = workers_for(workers, flat.entries.len(), grain);
        parallel(segments, workers, 2, |k, v| {
            *v = sum(plan.residual_segments[k].clone(), 0.);
            Ok(())
        })?;
        parallel(errors, workers, 2, |chunk, err| {
            *err = ResidualCheck::default();
            let start = chunk * 512;
            for (offset, &rhs) in b[start..b.len().min(start + 512)].iter().enumerate() {
                let i = start + offset;
                let row = flat.offsets[i]..flat.offsets[i + 1];
                let len = row.len();
                let [ax, scale, max] = if len < 2048 {
                    sum(row, rhs.abs())
                } else {
                    let long_rows = &plan.long_rows;
                    let k = long_rows.binary_search_by_key(&i, |r| r.0).unwrap();
                    let parts = &segments[long_rows[k].1.clone()];
                    parts
                        .iter()
                        .fold([0., rhs.abs(), 0_f64], |[ax, scale, max], v| {
                            [ax + v[0], scale + v[1], max.max(v[2])]
                        })
                };
                let residual = rhs - ax;
                if !residual.is_finite() || !scale.is_finite() {
                    return Err(error("non-finite CSC residual"));
                }
                err.row(rhs, residual, scale, max, len + 1);
            }
            Ok(())
        })?;
        Ok(errors
            .iter()
            .copied()
            .fold(ResidualCheck::default(), ResidualCheck::merge))
    }

    pub fn refactor(&mut self, a: &Matrix) -> Result<RefactorStatus> {
        self.load(a)?;
        self.backend.refactor(&self.values)
    }

    pub(crate) fn pack(&self, values: &mut Vec<f64>) -> Arc<crate::sparse_lu::PackedPlan> {
        self.backend.pack(values)
    }

    fn solve_rows(&mut self, a: &Matrix, b: &[f64], x: &mut [f64]) {
        // Borrow the solution as the component queue before loading b.
        self.row_warnings.get_or_insert_with(|| {
            let rank = self.backend.rank_warning(a.dim());
            let weak = !rank && self.map.plan.weak_rows(a, &mut self.work, x);
            (rank, weak)
        });
        self.backend
            .solve_activity(b, x, &mut self.work, &mut self.reach);
    }

    pub fn solve(&self, rhs: &mut [f64], work: &mut [f64]) {
        self.backend.solve(rhs, work)
    }

    /// Solve Aᵀ x = b in place with the current sparse LU.
    pub fn solve_transpose(&self, rhs: &mut [f64], work: &mut [f64]) {
        self.backend.solve_transpose(rhs, work)
    }

    /// Sparse selectors may skip zero products in the upper transpose.
    pub(crate) fn solve_transpose_sparse(&self, rhs: &mut [f64], work: &mut [f64]) {
        self.backend.solve_transpose_rhs::<true, _>(rhs, work)
    }

    /// One complex RHS through the existing real factors, in a single sweep.
    pub fn solve_transpose_complex(
        &self,
        rhs: &mut [crate::Complex64],
        work: &mut [crate::Complex64],
    ) {
        self.backend.solve_transpose_rhs::<true, _>(rhs, work)
    }

    pub(crate) fn set_workers(&mut self, workers: usize) {
        self.workers = workers.max(1);
        self.backend.set_workers(workers);
    }

    pub fn stats(&self) -> LuStats {
        self.backend.stats()
    }
}

// The monolithic sparse solver historically eliminated two-entry leaf
// columns in ascending order before the full rail column. Keep that order
// and its division-before-multiplication rounding for direct star solves.
struct DirectStar {
    rail: usize,
    weak_reference: Option<bool>,
    pivot: f64,
    rail_scale: f64,
    leaves: Vec<(f64, f64, f64)>, // diagonal, L[rail,i], U[i,rail]
}

impl DirectStar {
    fn factor(a: &Matrix) -> Option<Self> {
        let n = a.dim();
        if n < 3 || (a.row(0).len() != 2 && a.row(0).len() != n) || a.nnz() != 3 * n - 2 {
            return None;
        }
        let rail = a.rows().position(|row| row.len() == n)?;
        let rail_row = a.row(rail);
        let mut pivot = rail_row[rail].1;
        let mut rail_scale = pivot.abs();
        let mut leaves = Vec::with_capacity(n);
        for (i, row) in a.rows().enumerate() {
            if i == rail {
                leaves.push((0., 0., 0.));
                continue;
            }
            let &[first, last] = row else { return None };
            let ((j, diag), (k, upper)) = if i < rail {
                (first, last)
            } else {
                (last, first)
            };
            if j != i || k != rail || rail_row[i].0 != i {
                return None;
            }
            let lower = rail_row[i].1;
            if diag == 0.
                || upper == 0.
                || lower == 0.
                || !diag.is_finite()
                || lower.abs() > diag.abs()
                || (lower.abs() == diag.abs() && rail > i)
            {
                return None;
            }
            let multiplier = lower / diag;
            let term = multiplier * upper;
            rail_scale += term.abs();
            pivot -= term;
            leaves.push((diag, multiplier, upper));
        }
        (pivot != 0. && pivot.is_finite()).then_some(Self {
            rail,
            weak_reference: None,
            pivot,
            rail_scale,
            leaves,
        })
    }

    fn solve_in_place(&self, x: &mut [f64]) {
        let mut rail_rhs = x[self.rail];
        for (i, &(_, multiplier, _)) in self.leaves.iter().enumerate() {
            if i != self.rail {
                rail_rhs -= multiplier * x[i];
            }
        }
        let rail = rail_rhs / self.pivot;
        for (i, &(diag, _, upper)) in self.leaves.iter().enumerate() {
            if i != self.rail {
                x[i] = (x[i] - upper * rail) / diag;
            }
        }
        x[self.rail] = rail;
    }
}

enum Lu {
    Chain(partition::Chain),
    Dense(Dense),
    Sparse(Box<SparseFactor>),
    Star(DirectStar),
}
impl Lu {
    fn rank_warning(&self, n: usize) -> bool {
        match self {
            Self::Dense(f) => f.rcond <= rank_threshold(n),
            Self::Sparse(f) => f.backend.rank_warning(n),
            Self::Chain(_) => false,
            Self::Star(f) => f.pivot.abs() <= schur_warning_threshold(n) * f.rail_scale,
        }
    }

    fn schur_warning(&self, full_dim: usize) -> bool {
        let threshold = schur_warning_threshold(full_dim);
        match self {
            Self::Dense(f) => f.rcond <= threshold,
            // The norm estimator gives a lower bound on the condition
            // number, so it cannot rule out a cancelled sparse pivot.
            Self::Sparse(f) => {
                f.backend.rank_warning(full_dim)
                    || f.backend.estimate_kappa_1(&f.values).recip() <= threshold
            }
            Self::Chain(_) => false,
            Self::Star(f) => f.pivot.abs() <= threshold * f.rail_scale,
        }
    }

    fn new(a: &Matrix, sparse: bool) -> Result<Self> {
        Self::with_workers(a, sparse, 1, true, &mut DenseScratch::default())
    }
    fn with_workers(
        a: &Matrix,
        sparse: bool,
        workers: usize,
        scaled_pivots: bool,
        scratch: &mut DenseScratch,
    ) -> Result<Self> {
        if a.dim() <= DENSE_MAX && !sparse {
            // Poor row-scaled conditioning alone does not imply rank loss.
            // Retry with independent row/column matching and BTF ordering.
            scratch
                .0
                .take()
                .unwrap_or_default()
                .factor_ordered(a, DenseOrder::new(scaled_pivots))
                .map(Self::Dense)
                .or_else(|_| Self::sparse(a, workers))
        } else if let Some(star) = DirectStar::factor(a) {
            Ok(Self::Star(star))
        } else {
            Self::sparse(a, workers)
        }
    }

    fn sparse(a: &Matrix, workers: usize) -> Result<Self> {
        Self::sparse_limited(a, workers, usize::MAX)
    }

    fn sparse_limited(a: &Matrix, workers: usize, limit: usize) -> Result<Self> {
        let mut factor = SparseFactor::analyze_limited(a, workers, limit)?;
        // Analysis just assembled this exact CSC stamp for numeric matching.
        factor.backend.factor(&factor.values)?;
        Ok(Self::Sparse(Box::new(factor)))
    }

    fn solve_in_place(&mut self, x: &mut [f64]) {
        match self {
            Self::Dense(f) => {
                for (v, &divisor) in x.iter_mut().zip(&f.row_divisors) {
                    *v = RowScale::new(divisor).apply(*v);
                }
                f.solve_scaled(x, false, &mut [0.; DENSE_MAX][..f.n]);
            }
            Self::Chain(c) => c.solve(x, false),
            Self::Star(f) => f.solve_in_place(x),
            Self::Sparse(f) => f.backend.solve(x, &mut f.work),
        }
    }
    fn nnz(&self) -> usize {
        match self {
            Self::Chain(c) => c.nnz,
            Self::Star(f) => 3 * f.leaves.len() - 2,
            Self::Dense(f) => f.lu.iter().filter(|&&v| v != 0.).count(),
            Self::Sparse(f) => {
                let stats = f.stats();
                stats.nnz_l + stats.nnz_u + stats.nnz_off_block - f.map.plan.pattern.n
            }
        }
    }
}

// Solves on a caller thread share its helpers for their entire lifetime.
// The caller builds all disjoint jobs before publishing a generation and
// joins every helper before releasing the borrowed closure and slices.
struct Job {
    data: *mut (),
    len: usize,
    offset: usize,
    op: *const (),
    run: unsafe fn(&Job) -> Result<()>,
    failure: Option<JobFailure>,
}

enum JobFailure {
    Error(crate::api::AmsError),
    Panic(Box<dyn std::any::Any + Send>),
}

fn discard_panic(payload: Box<dyn std::any::Any + Send>) {
    // Drop user code behind its own unwind boundary. Even the
    // replacement payload could panic on drop, so never drop it.
    if let Err(second) = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| drop(payload))) {
        std::mem::forget(second);
    }
}

// Publish generation and participating prefix together. An idle helper can
// miss any number of smaller dispatches without reading their job storage.
const GENERATION: u64 = 1 << 32;
const STOP: u64 = u64::MAX;

#[repr(align(64))]
#[derive(Default)]
struct CacheLine<T>(T);

impl<T> std::ops::Deref for CacheLine<T> {
    type Target = T;
    fn deref(&self) -> &T {
        &self.0
    }
}

#[derive(Default)]
struct Dispatch {
    epoch: CacheLine<AtomicU64>,
    sticky: Sticky,
    jobs: AtomicPtr<Job>,
    indexed_len: AtomicUsize,
    seeded: AtomicUsize,
    next: CacheLine<AtomicUsize>,
    remaining: CacheLine<AtomicUsize>,
    caller_asleep: CacheLine<AtomicBool>,
    caller_lock: Mutex<()>,
    caller_wake: Condvar,
}

struct HelperCompletion<'a>(&'a Dispatch);

impl Drop for HelperCompletion<'_> {
    fn drop(&mut self) {
        // The release sequence publishes every result to the caller.
        let shared = self.0;
        if shared.remaining.fetch_sub(1, Ordering::SeqCst) == 1
            && shared.caller_asleep.load(Ordering::SeqCst)
        {
            let _guard = shared.caller_lock.lock().unwrap();
            shared.caller_asleep.store(false, Ordering::Relaxed);
            shared.caller_wake.notify_one();
        }
    }
}

// Only the caller can opt into a longer join. Helpers yield the core
// promptly during serial assembly and solves, even inside a wide scope.
const BURST_GAP: Duration = Duration::from_micros(100);
const HELPER_SPIN: Duration = Duration::from_micros(20);

fn helper_spin() -> Duration {
    crate::solve_env::INPUTS.helper_spin.unwrap_or(HELPER_SPIN)
}

// Allocate the cursor bank with the dispatcher. Switching a warmed pool
// from ordinary jobs to sticky jobs must not allocate during a stamp.
struct Sticky {
    lanes: AtomicUsize,
    ranges: [CacheLine<HomeRange>; INLINE_JOBS],
}

impl Default for Sticky {
    fn default() -> Self {
        Self {
            lanes: AtomicUsize::new(0),
            ranges: std::array::from_fn(|_| CacheLine::default()),
        }
    }
}

#[derive(Default)]
struct HomeRange {
    next: AtomicUsize,
    end: AtomicUsize,
}

impl HomeRange {
    fn claim(&self) -> Option<usize> {
        // Most steal attempts find an empty range. Avoid taking exclusive
        // ownership of the cache line in that case.
        let end = self.end.load(Ordering::Relaxed);
        if self.next.load(Ordering::Relaxed) >= end {
            return None;
        }
        let index = self.next.fetch_add(1, Ordering::Relaxed);
        (index < end).then_some(index)
    }
}

impl Dispatch {
    fn join(&self, burst_start: Option<Instant>) {
        let spins = if burst_start.is_some() { 32_768 } else { 128 };
        for i in 0..spins {
            if self.remaining.load(Ordering::Acquire) == 0 {
                return;
            }
            std::hint::spin_loop();
            if i % 128 == 127 && burst_start.is_some_and(|t| t.elapsed() >= BURST_GAP) {
                break;
            }
        }
        // Register and recheck against the final HelperCompletion. A late
        // notification from an earlier join can wake us too.
        let mut guard = self.caller_lock.lock().unwrap();
        while self.remaining.load(Ordering::Acquire) != 0 {
            self.caller_asleep.store(true, Ordering::SeqCst);
            if self.remaining.load(Ordering::SeqCst) == 0 {
                break;
            }
            guard = self.caller_wake.wait(guard).unwrap();
        }
    }

    fn worker(&self, index: usize, mut seen: u64, helper: &Helper) {
        crate::determinism_cert::fp_control_word_ok();
        let parked = &helper.parked;
        let budget = helper_spin();
        let mut start: Option<Instant> = None;
        loop {
            let ready = |order| {
                let epoch = self.epoch.load(order);
                epoch == STOP || (epoch != seen && index < epoch as u32 as usize)
            };
            if let Some(t) = start {
                // Poll each pause for new work, but sample the clock only
                // once per batch while the helper is idle.
                'spin: loop {
                    for _ in 0..64 {
                        if ready(Ordering::Acquire) {
                            break 'spin;
                        }
                        std::hint::spin_loop();
                    }
                    if t.elapsed() >= budget {
                        break;
                    }
                }
            }
            if !ready(Ordering::Acquire) {
                // The parent acquires the published epoch before checking
                // this flag. An unpark before park leaves a token.
                // Neither a stale token nor a spurious wake authorizes work.
                parked.store(true, Ordering::SeqCst);
                while !ready(Ordering::SeqCst) {
                    std::thread::park();
                }
                parked.store(false, Ordering::Relaxed);
            }
            seen = self.epoch.load(Ordering::SeqCst);
            // Lane zero is the caller. Even a spinning helper or a helper
            // that claims no jobs must pass the wake on before completing.
            // STOP has all count bits set, including previously idle lanes.
            let first = 2 * (index + 1) + 1;
            let count = seen as u32 as usize;
            if first <= count {
                for child in helper.children.iter().take(count - first + 1) {
                    if let Some(child) = child.get() {
                        child.wake();
                    }
                }
            }
            if seen == STOP {
                return;
            }
            let completion = HelperCompletion(self);
            self.run_jobs(index + 1);
            drop(completion);
            start = (!budget.is_zero()).then(Instant::now);
        }
    }

    fn prepare_sticky(&self, jobs: usize, lanes: usize) {
        let ranges = &self.sticky.ranges[..lanes];
        let mut start = 0;
        for (lane, range) in ranges.iter().enumerate() {
            range.next.store(start, Ordering::Relaxed);
            start += jobs / lanes + usize::from(lane < jobs % lanes);
            range.end.store(start, Ordering::Relaxed);
        }
    }

    // Sticky lanes start at home, then visit each other range once in
    // cyclic order. All cursors advance in ascending job order.
    fn run_jobs(&self, lane: usize) {
        let n = self.indexed_len.load(Ordering::Relaxed);
        let seeded = self.seeded.load(Ordering::Relaxed);
        let lanes = self.sticky.lanes.load(Ordering::Relaxed);
        let ranges = &self.sticky.ranges[..lanes];
        let mut home = lane;
        let mut visited = 0;
        let mut first = (lane < seeded).then_some(lane);
        loop {
            let index = if lanes != 0 {
                if visited == lanes {
                    break;
                }
                let Some(index) = ranges[home].claim() else {
                    visited += 1;
                    home = if home + 1 == lanes { 0 } else { home + 1 };
                    continue;
                };
                index
            } else if let Some(index) = first.take() {
                index
            } else {
                // Late lanes need no exclusive access to an exhausted
                // counter. The atomic claim still arbitrates the last job.
                if self.next.load(Ordering::Relaxed) >= n {
                    break;
                }
                let job_id = self.next.fetch_add(1, Ordering::Relaxed);
                if job_id >= n {
                    break;
                }
                job_id
            };
            // SAFETY: the epoch publishes the vector and disjoint Send slices
            // until all helpers join. Distinct lanes own the seeded prefix.
            // The global counter starts after it. Sticky dispatches instead
            // have disjoint ranges with one atomic claim counter per range.
            let job = unsafe { &mut *self.jobs.load(Ordering::Relaxed).add(index) };
            job.failure = match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                // SAFETY: run_partitions paired the erased pointers with this invoke.
                unsafe { (job.run)(job) }
            })) {
                Ok(result) => result.err().map(JobFailure::Error),
                // Only seeded schedules convert helper panics to errors.
                // Indexed jobs preserve the payload regardless of the lane.
                Err(payload) if seeded != 0 && lane != 0 => {
                    discard_panic(payload);
                    Some(JobFailure::Error(error("local block worker panicked")))
                }
                Err(payload) => Some(JobFailure::Panic(payload)),
            };
            if job.failure.is_some() || n == seeded {
                break;
            }
            // A single trailing batch belongs to the caller's first job.
            // If that job failed, its partial work must not be extended.
            if lane != 0 && n == seeded + 1 {
                break;
            }
        }
    }
}

#[derive(Default)]
struct Helper {
    thread: OnceLock<std::thread::Thread>,
    parked: AtomicBool,
    // The pool grows between dispatches. Publish each edge once, keeping
    // children alive through shutdown without a back edge to the parent.
    children: [OnceLock<Arc<Helper>>; 2],
}

impl Helper {
    fn wake(&self) {
        if self.parked.load(Ordering::SeqCst) {
            self.thread.get().unwrap().unpark();
        }
    }
}

#[derive(Default)]
struct WorkerPool {
    shared: Arc<Dispatch>,
    helpers: Vec<Arc<Helper>>,
    jobs: Vec<Job>,
    last_wide_join: Option<Instant>,
}

impl WorkerPool {
    fn prepare(&mut self, helpers: usize) -> u64 {
        let count = u32::try_from(helpers).expect("too many helpers");
        let mut previous = self.shared.epoch.load(Ordering::Relaxed);
        // Never reuse a generation that an unscheduled helper could remember.
        if previous / GENERATION == u64::from(u32::MAX - 1) {
            *self = Self::default();
            previous = 0;
        }
        while self.helpers.len() < helpers {
            let index = self.helpers.len();
            let shared = self.shared.clone();
            let helper = Arc::new(Helper::default());
            let node = helper.clone();
            let handle = std::thread::spawn(move || shared.worker(index, previous, &node));
            helper.thread.set(handle.thread().clone()).unwrap();
            // Helper index i represents lane i + 1, with parent lane i / 2.
            if index >= 2 {
                self.helpers[index / 2 - 1].children[index % 2]
                    .set(helper.clone())
                    .unwrap_or_else(|_| unreachable!());
            }
            self.helpers.push(helper);
        }
        self.jobs.clear();
        (previous & !(GENERATION - 1)) + GENERATION + u64::from(count)
    }

    fn publish(&self, epoch: u64, count: usize) {
        self.shared.epoch.store(epoch, Ordering::SeqCst);
        for helper in &self.helpers[..count.min(2)] {
            helper.wake();
        }
    }
}

impl Drop for WorkerPool {
    fn drop(&mut self) {
        self.publish(STOP, self.helpers.len());
    }
}

thread_local! {
    static WORKERS: std::cell::RefCell<WorkerPool> = std::cell::RefCell::new(WorkerPool::default());
    static WIDE_SPIN: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

// Read the actual dispatch generation and participating lane count on
// the calling thread, independent of how many idle helpers it retains.
#[cfg(test)]
pub(crate) fn worker_dispatch() -> (u64, usize) {
    let epoch = WORKERS.with_borrow(|pool| pool.shared.epoch.load(Ordering::SeqCst));
    (epoch / GENERATION, (epoch % GENERATION) as usize + 1)
}

// Restore the enclosing scope even when an error or panic unwinds the stage.
pub(crate) fn wide_spin_scope(enabled: bool) -> impl Drop {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            WIDE_SPIN.set(self.0);
        }
    }
    Restore(WIDE_SPIN.replace(enabled))
}

// A worker wake and join costs more than a short streaming linear pass.
// Keep the same segments and reduction order on the caller.
pub(crate) fn linear_workers(workers: usize, nnz: usize) -> usize {
    if nnz < 16_384 {
        1
    } else {
        workers
    }
}

pub(crate) use zams_lin::linear::workers_for;

// The matrix dimensions determine chunk boundaries. The pool only decides
// which worker owns each complete chunk, including a short final chunk.
pub(crate) fn parallel_chunks<T: Send>(
    values: &mut [T],
    size: usize,
    workers: usize,
    op: impl Fn(usize, &mut [T]) + Sync,
) -> Result<()> {
    let workers = workers_for(workers, values.len(), size);
    parallel_indexed_jobs(values.chunks_mut(size), workers, |chunk, part| {
        op(chunk * size, part);
        Ok(())
    })
}

pub(crate) fn parallel_jobs<I: Iterator>(
    jobs: I,
    workers: usize,
    op: impl Fn(I::Item) -> Result<()> + Sync,
) -> Result<()>
where
    I::Item: Send,
{
    dispatch_jobs(jobs, workers, Schedule::Batches, |_, job| op(job))
}

// Build slots in iterator order, including for Send-only items such as
// disjoint mutable output slices. A claim moves just its own item into op.
pub(crate) fn parallel_indexed_jobs<I: Iterator>(
    jobs: I,
    workers: usize,
    op: impl Fn(usize, I::Item) -> Result<()> + Sync,
) -> Result<()>
where
    I::Item: Send,
{
    dispatch_jobs(jobs, workers, Schedule::Indexed, op)
}

// Evaluation waves and scatter streams fit the inline queue. Bound the
// reusable cursor bank to the same number of lanes, even for long restores.
pub(crate) fn sticky_jobs<I: Iterator>(
    jobs: I,
    workers: usize,
    op: impl Fn(I::Item) -> Result<()> + Sync,
) -> Result<()>
where
    I::Item: Send,
{
    dispatch_jobs(
        jobs,
        workers.min(INLINE_JOBS),
        Schedule::Sticky,
        |_, job| op(job),
    )
}

pub(crate) const INLINE_JOBS: usize = 128;

#[derive(Clone, Copy)]
enum Schedule {
    Tiles,
    Indexed,
    Sticky,
    Batches,
}

fn dispatch_jobs<I: Iterator>(
    jobs: I,
    workers: usize,
    schedule: Schedule,
    op: impl Fn(usize, I::Item) -> Result<()> + Sync,
) -> Result<()>
where
    I::Item: Send,
{
    let upper = jobs.size_hint().1;
    if workers <= 1 || upper.is_some_and(|n| n <= 1) {
        return jobs.enumerate().try_for_each(|(i, job)| op(i, job));
    }

    // Keep small filtered assemblies allocation-free and wake only as many
    // lanes as there are actual jobs.
    let mut inline;
    let mut heap;
    let slots = if upper.is_some_and(|n| n <= INLINE_JOBS) {
        inline = [const { None }; INLINE_JOBS];
        let mut n = 0;
        for job in jobs {
            inline[n] = Some(job);
            n += 1;
        }
        &mut inline[..n]
    } else {
        heap = jobs.map(Some).collect::<Vec<_>>();
        &mut heap[..]
    };
    let count = workers.min(slots.len());
    run_partitions(slots, count, schedule, |job_id, slot| {
        op(job_id, slot.take().unwrap())
    })?;
    Ok(())
}

pub(crate) fn all_rows(
    rows: usize,
    workers: usize,
    predicate: impl Fn(usize) -> bool + Sync,
) -> Result<bool> {
    const GRAIN: usize = 8192;
    // Each row keeps its own arithmetic order. Only booleans cross chunks.
    let workers = workers_for(workers, rows, GRAIN);
    if workers == 1 {
        return Ok((0..rows).all(predicate));
    }
    let passed = AtomicBool::new(true);
    parallel_jobs((0..rows).step_by(GRAIN), workers, |start| {
        if !(start..rows.min(start + GRAIN)).all(&predicate) {
            passed.store(false, Ordering::Relaxed);
        }
        Ok(())
    })?;
    Ok(passed.into_inner())
}

pub(crate) fn parallel<T: Send, F: Fn(usize, &mut T) -> Result<()> + Sync>(
    items: &mut [T],
    workers: usize,
    min_chunk: usize,
    op: F,
) -> Result<Duration> {
    let count = workers_for(workers, items.len(), min_chunk);
    run_partitions(items, count, Schedule::Tiles, op)
}

fn run_partitions<T: Send, F: Fn(usize, &mut T) -> Result<()> + Sync>(
    items: &mut [T],
    count: usize,
    schedule: Schedule,
    op: F,
) -> Result<Duration> {
    unsafe fn invoke<T, F: Fn(usize, &mut T) -> Result<()>>(job: &Job) -> Result<()> {
        // SAFETY: constructed below with these exact T and F types.
        let (slice, op) = unsafe {
            (
                std::slice::from_raw_parts_mut(job.data.cast::<T>(), job.len),
                &*job.op.cast::<F>(),
            )
        };
        slice
            .iter_mut()
            .enumerate()
            .try_for_each(|(i, v)| op(job.offset + i, v))
    }
    if count <= 1 {
        items
            .iter_mut()
            .enumerate()
            .try_for_each(|(i, v)| op(i, v))?;
        return Ok(Duration::ZERO);
    }
    WORKERS.with_borrow_mut(|pool| {
        let epoch = pool.prepare(count - 1);
        let opted_in = WIDE_SPIN.get();
        // Offsets are fixed before publication. Seed one tile per lane for
        // guaranteed participation, then claim the rest via Dispatch::next.
        // Only ownership varies, never the destination or reduction order.
        let (partitions, seeded) = match schedule {
            Schedule::Tiles => (items.len().min(count.saturating_mul(4)), count),
            Schedule::Indexed | Schedule::Sticky => (items.len(), 0),
            // Batched solver passes rely on actual helper participation.
            Schedule::Batches => (items.len(), count),
        };
        // Warm the descriptor storage alongside the threads so subsequent
        // inline assemblies need no allocation, even when wider than count.
        pool.jobs.reserve(partitions.max(INLINE_JOBS));
        let chunk = items.len() / partitions;
        let extra = items.len() % partitions;
        let mut tail = items;
        let mut offset = 0;
        for i in 0..partitions {
            let (part, rest) = tail.split_at_mut(chunk + usize::from(i < extra));
            tail = rest;
            let len = part.len();
            pool.jobs.push(Job {
                data: part.as_mut_ptr().cast(),
                len,
                offset,
                op: (&op as *const F).cast(),
                run: invoke::<T, F>,
                failure: None,
            });
            offset += len;
        }
        let shared = &pool.shared;
        let lanes = if matches!(schedule, Schedule::Sticky) {
            shared.prepare_sticky(partitions, count);
            count
        } else {
            0
        };
        shared.sticky.lanes.store(lanes, Ordering::Relaxed);
        shared.jobs.store(pool.jobs.as_mut_ptr(), Ordering::Relaxed);
        shared.indexed_len.store(partitions, Ordering::Relaxed);
        shared.seeded.store(seeded, Ordering::Relaxed);
        shared.next.store(seeded, Ordering::Relaxed);
        shared.remaining.store(count - 1, Ordering::Relaxed);
        // Charge caller work and the join to the same budget. A long
        // dispatch with a short tail must not prime the next wide spin.
        let started = opted_in.then(Instant::now);
        let burst = started.filter(|now| {
            pool.last_wide_join
                .is_some_and(|last| now.duration_since(last) <= helper_spin())
        });
        pool.publish(epoch, count - 1);
        // Job panics stay in their slots. Guard the join against an unwind
        // in the dispatcher itself while helpers still borrow the slices.
        let main = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| shared.run_jobs(0)));
        let wait = Instant::now();
        shared.join(burst.filter(|&start| wait.duration_since(start) < BURST_GAP));
        pool.last_wide_join = started.and_then(|start| {
            let joined = Instant::now();
            (joined.duration_since(start) <= BURST_GAP).then_some(joined)
        });
        main.unwrap_or_else(|p| std::panic::resume_unwind(p));
        // Each sticky home is drained by its owner up to at least its
        // first failure, even if thieves fail in other ranges. Thus every
        // job below the lowest failure has run by the time we join.
        // Slots are in ascending job ID order. Dispose of later panics
        // before propagating the first failure, even if it is a panic too.
        let mut failures = pool.jobs.drain(..).filter_map(|job| job.failure);
        if let Some(first) = failures.next() {
            for failure in failures {
                if let JobFailure::Panic(payload) = failure {
                    discard_panic(payload);
                }
            }
            match first {
                JobFailure::Error(err) => return Err(err),
                JobFailure::Panic(payload) => std::panic::resume_unwind(payload),
            }
        }
        Ok(wait.elapsed())
    })
}

// Claim short batches to spread variable limiter costs across lanes.
pub(crate) fn parallel_batches<T: Send>(
    items: &mut [T],
    workers: usize,
    op: impl Fn(&mut T) -> Result<()> + Sync,
) -> Result<()> {
    if workers <= 1 || items.len() <= 1 {
        return items.iter_mut().try_for_each(op);
    }
    // Retain spatial locality across adjacent panels.
    let per_batch = (items.len() / workers / 8).max(1);
    parallel_jobs(items.chunks_mut(per_batch), workers, |chunk| {
        chunk.iter_mut().try_for_each(&op)
    })
}

struct PortRow {
    index: usize,
    response_scale: f64,
    value: f64, // Norton admittance during factorization, then current for each RHS
    edges: usize,
}
struct Star {
    weak_reference: Option<bool>,
    aggregates: Vec<PortRow>,
    sparse_lower_bound: usize,
    rail: usize,
    local: Vec<(f64, f64)>, // diagonal and local response to border voltage
    coupling: Vec<(usize, f64)>,
    pivot: f64,
    rail_scale: f64,
}
struct Block {
    reload: partition::Reload,
    ids: Vec<usize>,
    solution: Vec<f64>,
    lu: Lu,
    response: BTreeMap<usize, Vec<f64>>,
    rank_warning: bool,
    coupling: Vec<(usize, usize, f64)>,
}
struct Bordered {
    plan: Option<partition::Plan>,
    weak_reference: Option<bool>,
    border: Vec<usize>,
    blocks: Vec<Block>,
    interface: Lu,
    rail: Vec<f64>,
    rank_warning: bool,
}
enum Factors {
    Direct(Lu),
    Star(Star),
    Bordered(Bordered),
}
pub(crate) struct Factorization {
    factors: Factors,
    pub metrics: Metrics,
    workers: usize,
}
impl Factorization {
    pub(crate) fn new(a: &Matrix, backend: &Backend) -> Result<Self> {
        Self::with_workers(a, backend, 1)
    }
    pub(crate) fn with_workers(a: &Matrix, backend: &Backend, workers: usize) -> Result<Self> {
        if !a.columns_in_bounds() {
            return Err(error("matrix column out of bounds"));
        }
        if matches!(backend, Backend::Schur { .. }) && a.rows().flatten().any(|e| !e.1.is_finite())
        {
            return Err(error("non-finite Schur matrix"));
        }
        Self::with_pivoting(a, backend, workers, true)
    }
    pub(crate) fn with_pivoting(
        a: &Matrix,
        backend: &Backend,
        workers: usize,
        scaled_pivots: bool,
    ) -> Result<Self> {
        Self::with_dense_scratch(
            a,
            backend,
            workers,
            scaled_pivots,
            &mut DenseScratch::default(),
        )
    }
    pub(crate) fn with_dense_scratch(
        a: &Matrix,
        backend: &Backend,
        mut workers: usize,
        scaled_pivots: bool,
        scratch: &mut DenseScratch,
    ) -> Result<Self> {
        #[cfg(any(test, feature = "profiling-counters"))]
        let _phase = crate::profiling::Phase::Factor.enter();
        let mut m = Metrics {
            structural_nnz: a.nnz(),
            ..Default::default()
        };

        if partition_candidate(backend, a) {
            if let Some(factors) = Self::partitioned(a, workers, &mut m) {
                return Ok(Self {
                    factors,
                    metrics: m,
                    workers,
                });
            }
        }
        let factors = match backend {
            Backend::Schur {
                border,
                num_workers,
            } => {
                workers = *num_workers;
                let mut boundary = vec![None; a.dim()];
                if workers == 0 || border.is_empty() {
                    return Err(error("empty Schur border or worker set"));
                }
                for (k, &i) in border.iter().enumerate() {
                    if i >= a.dim() || boundary[i].replace(k).is_some() {
                        return Err(error("invalid Schur border"));
                    }
                }
                m.gamma_dim = border.len();
                m.rail_row_nnz = a.row(border[0]).len();
                let candidate = Self::bordered(a, border, &boundary, workers, &mut m).ok();
                // A structural zero can disappear from sparse numeric LU.
                // A nonsingular factor always contains at least n pivots.
                if let Some(f) = candidate {
                    let lower_bound = match &f {
                        Factors::Star(f) => f.sparse_lower_bound,
                        _ => a.dim(),
                    };
                    if m.factor_nnz <= lower_bound * 3 / 2 {
                        f
                    } else {
                        let single = Lu::sparse(a, workers)?;
                        if 2 * m.factor_nnz > 3 * single.nnz() {
                            m.factor_nnz = single.nnz();
                            m.sparse_fallback = true;
                            Factors::Direct(single)
                        } else {
                            f
                        }
                    }
                } else {
                    let single = Lu::sparse(a, workers)?;
                    m.factor_nnz = single.nnz();
                    m.sparse_fallback = true;
                    Factors::Direct(single)
                }
            }
            _ => {
                let lu = Lu::with_workers(
                    a,
                    matches!(backend, Backend::Sparse),
                    workers,
                    scaled_pivots,
                    scratch,
                )?;
                m.sparse_fallback = matches!(backend, Backend::Auto)
                    && a.dim() <= DENSE_MAX
                    && matches!(lu, Lu::Sparse(_));
                m.factor_nnz = lu.nnz();
                Factors::Direct(lu)
            }
        };
        if let Factors::Direct(Lu::Sparse(f)) = &factors {
            m.off_block_nnz = f.stats().nnz_off_block;
        }
        Ok(Self {
            factors,
            metrics: m,
            workers,
        })
    }
    // Newton scratch can be rebuilt at any accepted state. Its matching and
    // scaling must depend only on the pattern, including on a warm DC start.
    pub(crate) fn symbolic_sparse(
        a: &Matrix,
        workers: usize,
        shared: &OnceLock<Result<NewtonPlan>>,
    ) -> Result<Self> {
        let plan = shared
            .get_or_init(|| NewtonPlan::analyze(a))
            .as_ref()
            .map_err(Clone::clone)?;
        Ok(Self::from_newton_plan(a, workers, plan))
    }

    fn from_newton_plan(a: &Matrix, workers: usize, plan: &NewtonPlan) -> Self {
        let backend = HelixLu::from_newton_plan(plan.symbolic.clone(), workers);
        let factor = SparseFactor::new(
            a,
            plan.slots.clone(),
            backend,
            workers,
            vec![0.; a.nnz()],
            false,
        );
        Self {
            factors: Factors::Direct(Lu::Sparse(Box::new(factor))),
            metrics: Metrics {
                structural_nnz: a.nnz(),
                ..Default::default()
            },
            workers,
        }
    }

    // Consume the old factor so a failed partial update can never be solved.
    // Only the permutation and storage survive a change of Newton tangent.
    pub(crate) fn refactor_dense_dc(mut self, a: &Matrix, scaled_pivots: bool) -> Option<Self> {
        #[cfg(any(test, feature = "profiling-counters"))]
        let _phase = crate::profiling::Phase::Factor.enter();
        let Factors::Direct(lu) = &mut self.factors else {
            return None;
        };
        let Lu::Dense(f) = lu else { return None };
        if f.n != a.dim() {
            return None;
        }
        f.refactor(a, DenseOrder::new(scaled_pivots)).ok()?;
        self.metrics = Metrics {
            structural_nnz: a.nnz(),
            factor_nnz: lu.nnz(),
            ..Default::default()
        };
        Some(self)
    }

    // A local DC block is reassembled without numeric zeros. Revalidate
    // every slot and the weighted matching before reusing its schedule.
    pub(crate) fn update_block(&mut self, a: &Matrix) -> Result<bool> {
        #[cfg(any(test, feature = "profiling-counters"))]
        let _phase = crate::profiling::Phase::Factor.enter();
        let Some(f) = self.sparse_numeric() else {
            return Ok(false);
        };
        if f.load(a).is_err() || !f.backend.update_linear(&f.values, None)? {
            return Ok(false);
        }
        let stats = f.stats();
        self.metrics.factor_nnz = stats.nnz_l + stats.nnz_u + stats.nnz_off_block - a.dim();
        self.metrics.off_block_nnz = stats.nnz_off_block;
        Ok(true)
    }

    pub(crate) fn is_dense(&self) -> bool {
        matches!(self.factors, Factors::Direct(Lu::Dense(_)))
    }

    fn refinement(&mut self) -> Option<&mut Refinement> {
        match &mut self.factors {
            Factors::Direct(Lu::Dense(f)) => Some(&mut f.refinement),
            Factors::Direct(Lu::Sparse(f)) => Some(&mut f.refinement),
            _ => None,
        }
    }

    pub(crate) fn sparse_factor(&self) -> Option<&SparseFactor> {
        if let Factors::Direct(Lu::Sparse(f)) = &self.factors {
            Some(f)
        } else {
            None
        }
    }

    pub(crate) fn sparse_numeric(&mut self) -> Option<&mut SparseFactor> {
        if let Factors::Direct(Lu::Sparse(f)) = &mut self.factors {
            Some(f)
        } else {
            None
        }
    }
    fn bordered(
        a: &Matrix,
        border: &[usize],
        boundary: &[Option<usize>],
        workers: usize,
        m: &mut Metrics,
    ) -> Result<Factors> {
        let rail = border[0];
        if border.len() == 1 {
            let leaf: Vec<_> = a
                .rows()
                .enumerate()
                .map(|(i, row)| row.iter().all(|&(j, v)| v == 0. || j == i || j == rail))
                .collect();
            let mut aggregates: Vec<_> = (0..a.dim())
                .filter(|&i| i != rail && !leaf[i])
                .map(|index| PortRow {
                    index,
                    response_scale: 0.,
                    value: 0.,
                    edges: 0,
                })
                .collect();
            // Independent port rows may depend on any diagonal leaf but
            // never on each other. Keep the CSR column order within each sum.
            if aggregates.iter().all(|p| {
                a.row(p.index)
                    .iter()
                    .all(|&(j, v)| v == 0. || j == p.index || j == rail || leaf[j])
            }) {
                let mut local = vec![(0., 0.); a.dim()];
                let chunk = 1024;
                m.worker_wait += parallel(&mut local, workers, chunk, |i, v| {
                    if i != rail {
                        let d = a.get(i, i);
                        pivot(d)?;
                        *v = (d, a.get(i, rail) / d);
                    }
                    Ok(())
                })?;
                m.worker_wait += parallel(&mut aggregates, workers, 16, |_, port| {
                    let i = port.index;
                    let mut response = a.get(i, rail);
                    let mut scale = response.abs();
                    for &(j, c) in a.row(i) {
                        if j != rail && j != i && c != 0. {
                            port.edges += 1;
                            let term = c * local[j].1;
                            scale += term.abs();
                            response -= term;
                        }
                    }
                    port.value = response / local[i].0;
                    port.response_scale = scale / local[i].0.abs();
                    Ok(())
                })?;
                for port in &aggregates {
                    local[port.index].1 = port.value;
                }
                let edges: usize = aggregates.iter().map(|p| p.edges).sum();
                let mut coupling = Vec::with_capacity(a.row(rail).len());
                coupling.extend(
                    a.row(rail)
                        .iter()
                        .copied()
                        .filter(|&(i, v)| i != rail && v != 0.),
                );
                let mut d = a.get(rail, rail);
                let mut rail_scale = d.abs();
                for &(i, c) in &coupling {
                    let term = c * local[i].1;
                    rail_scale += term.abs();
                    d -= term;
                }
                // Include cancellation inside a multi-leaf port even if its
                // computed Norton admittance is exactly zero.
                for port in &aggregates {
                    let c = a.get(rail, port.index);
                    if c != 0. {
                        rail_scale += c.abs() * (port.response_scale - port.value.abs()).max(0.);
                    }
                }
                pivot(d)?;
                m.factor_nnz =
                    a.dim() + local.iter().filter(|v| v.1 != 0.).count() + coupling.len() + edges;
                // For each vertex linked directly to the rail the connected
                // LU graph needs an edge in addition to its diagonal pivot.
                let connected = if coupling.len() == a.dim() - 1 {
                    // The rail row already accounts for every other vertex.
                    coupling.len()
                } else {
                    (0..a.dim())
                        .filter(|&i| i != rail && a.get(i, rail) != 0.)
                        .count()
                        + coupling
                            .iter()
                            .filter(|&&(i, _)| a.get(i, rail) == 0.)
                            .count()
                };
                return Ok(Factors::Star(Star {
                    rail,
                    weak_reference: None,
                    aggregates,
                    local,
                    coupling,
                    pivot: d,
                    rail_scale,
                    sparse_lower_bound: a.dim() + connected,
                }));
            }
        }
        let mut graph = vec![vec![]; a.dim()];
        for (i, row) in a.rows().enumerate() {
            if boundary[i].is_none() {
                for &(j, v) in row {
                    if i != j && v != 0. && boundary[j].is_none() {
                        graph[i].push(j);
                        graph[j].push(i);
                    }
                }
            }
        }
        let mut visited = vec![false; a.dim()];
        let mut groups = Vec::new();
        for i in 0..a.dim() {
            if boundary[i].is_some() || visited[i] {
                continue;
            }
            let mut ids = vec![i];
            visited[i] = true;
            let mut k = 0;
            while k < ids.len() {
                for &j in &graph[ids[k]] {
                    if !visited[j] {
                        visited[j] = true;
                        ids.push(j);
                    }
                }
                k += 1;
            }
            groups.push(ids);
        }
        Self::factor_blocks(a, border, boundary, groups, workers, m, false)
    }

    fn factor_blocks(
        a: &Matrix,
        border: &[usize],
        boundary: &[Option<usize>],
        groups: Vec<Vec<usize>>,
        workers: usize,
        m: &mut Metrics,
        automatic: bool,
    ) -> Result<Factors> {
        let mut loc = vec![None; a.dim()];
        for (p, ids) in groups.iter().enumerate() {
            for (l, &i) in ids.iter().enumerate() {
                loc[i] = Some((p, l));
            }
        }
        // A dense response vector per touched interface column can dwarf
        // the original matrix. Estimate its storage before allocating any.
        let mut touched = vec![usize::MAX; border.len()];
        let mut response_slots = 0usize;
        let mut interface_cols = vec![0usize; groups.len()];
        for (p, ids) in groups.iter().enumerate() {
            for &i in ids {
                for &(j, v) in a.row(i) {
                    if let Some(k) =
                        boundary[j].filter(|&k| (automatic || v != 0.) && touched[k] != p)
                    {
                        touched[k] = p;
                        interface_cols[p] += 1;
                        response_slots = response_slots.saturating_add(ids.len());
                    }
                }
            }
        }
        // A single eliminated hub can also create a dense interface, even
        // when all the response vectors have length one.
        let mut last_row = vec![usize::MAX; groups.len()];
        let mut interface_terms = 0usize;
        for (k, &i) in border.iter().enumerate() {
            for &(j, v) in a.row(i) {
                if let Some((p, _)) =
                    loc[j].filter(|&(p, _)| (automatic || v != 0.) && last_row[p] != k)
                {
                    last_row[p] = k;
                    interface_terms = interface_terms.saturating_add(interface_cols[p]);
                }
            }
        }
        // Include structural zeros in automatic sizing. Cap responses at
        // 256 MiB and the outer products at two million terms.
        let over_budget = if automatic {
            response_slots > 32 * 1024 * 1024 || interface_terms > 2 * 1024 * 1024
        } else {
            response_slots.max(interface_terms) > a.nnz().saturating_mul(8)
        };
        if over_budget {
            return Err(error("Schur responses exceed sparse storage budget"));
        }
        let bytes = partition::interior_bytes(a, border.len(), response_slots);
        if automatic && bytes < (a.dim() as u64).saturating_mul(32) {
            return Err(error("partition exceeds storage budget"));
        }
        let mut plan = a
            .flat
            .as_ref()
            .filter(|_| automatic)
            .map(|flat| partition::Plan {
                offsets: flat.offsets.clone(),
                interface: Vec::new(),
            });
        let mut blocks: Vec<_> = groups.into_iter().map(|ids| (ids, None)).collect();
        m.worker_wait += parallel(
            &mut blocks,
            workers,
            if automatic { 1 } else { 4 },
            |_, (ids, out)| {
                let mut reload = partition::Reload::default();
                let mut local = Matrix::new(ids.len());
                let mut response = BTreeMap::new();
                for (i, &global) in ids.iter().enumerate() {
                    for &(j, v) in a.row(global) {
                        if v == 0. && !automatic {
                            continue;
                        }
                        if let Some(k) = boundary[j] {
                            response.entry(k).or_insert_with(|| vec![0.; ids.len()])[i] = v;
                            if plan.is_some() {
                                reload.input.push((k, i, a.slot(global, j)));
                            }
                        } else {
                            local.rows[i].push((loc[j].unwrap().1, v));
                        }
                    }
                    local.rows[i].sort_unstable_by_key(|e| e.0);
                }
                let chain = automatic
                    .then(|| partition::Chain::factor(&local, a.dim()))
                    .flatten();
                let mut lu = if let Some(chain) = chain {
                    Lu::Chain(chain)
                } else if automatic {
                    local.freeze();
                    let share = bytes / (a.dim() - border.len()) as u64 * ids.len() as u64;
                    let limit = crate::sparse_lu::storage_slots(share, ids.len(), local.nnz());
                    Lu::sparse_limited(&local, 1, limit)?
                } else {
                    Lu::new(&local, false)?
                };
                for w in response.values_mut() {
                    lu.solve_in_place(w);
                }
                if plan.is_some() {
                    reload.bind(a, ids, &local, &lu);
                }
                *out = Some(Block {
                    reload,
                    ids: std::mem::take(ids),
                    rank_warning: lu.schur_warning(a.dim()),
                    solution: Vec::new(),
                    lu,
                    response,
                    coupling: vec![],
                });
                Ok(())
            },
        )?;
        let mut blocks: Vec<_> = blocks
            .into_iter()
            .map(|(_, block)| block.unwrap())
            .collect();
        let mut interface = Matrix::new(border.len());
        // Accumulate absolute contributions before cancellation, in the same
        // order as the Schur updates. An intact column can hide a lost row
        // and vice versa, so compare each axis against its own scale.
        let mut row_scale = vec![0_f64; border.len()];
        let mut col_scale = vec![0_f64; border.len()];
        for (k, &i) in border.iter().enumerate() {
            for &(j, c) in a.row(i) {
                if let Some(l) = boundary[j] {
                    row_scale[k] += c.abs();
                    col_scale[l] += c.abs();
                    interface.add(k, l, c);
                    if let Some(plan) = &mut plan {
                        plan.interface.push((k, l, a.slot(i, j)));
                    }
                } else {
                    let (p, l) = loc[j].unwrap();
                    blocks[p].coupling.push((k, l, c));
                    if plan.is_some() {
                        blocks[p].reload.coupling.push(a.slot(i, j));
                    }
                }
            }
        }
        let (interface, rank_warning) =
            Self::form_interface(a, &blocks, interface, row_scale, col_scale, m, None)?;
        Ok(Factors::Bordered(Bordered {
            plan,
            weak_reference: None,
            border: border.to_vec(),
            blocks,
            interface,
            rail: Vec::new(),
            rank_warning,
        }))
    }

    fn form_interface(
        a: &Matrix,
        blocks: &[Block],
        mut interface: Matrix,
        mut row_scale: Vec<f64>,
        mut col_scale: Vec<f64>,
        m: &mut Metrics,
        previous: Option<Lu>,
    ) -> Result<(Lu, bool)> {
        // Check cancellation while forming the Schur complement. A scalar
        // interface LU alone has condition number one even after rank loss.
        let mut rank_warning = false;
        // A weak interior tie can disappear behind a well-grounded border.
        // Screen each factor against the rank budget of the original system.
        for block in blocks {
            rank_warning |= block.rank_warning;
            m.factor_nnz += block.lu.nnz()
                + block.coupling.len()
                + block
                    .response
                    .values()
                    .flatten()
                    .filter(|&&v| v != 0.)
                    .count();
            for &(k, l, c) in &block.coupling {
                for (&j, w) in &block.response {
                    let term = c * w[l];
                    row_scale[k] += term.abs();
                    col_scale[j] += term.abs();
                    interface.add(k, j, -term);
                }
            }
        }
        let threshold = schur_warning_threshold(a.dim());
        let mut max_col_interface = vec![0_f64; interface.dim()];
        for (row, scale) in interface.rows().zip(row_scale) {
            let mut maximum = 0_f64;
            for &(j, v) in row {
                maximum = maximum.max(v.abs());
                max_col_interface[j] = max_col_interface[j].max(v.abs());
            }
            rank_warning |= maximum <= threshold * scale;
        }
        rank_warning |= max_col_interface
            .into_iter()
            .zip(col_scale)
            .any(|(maximum, scale)| maximum <= threshold * scale);
        // Zero crossings can change the assembled Schur pattern. A cached
        // sparse interface must validate every coordinate before refactoring.
        let interface = match previous {
            Some(Lu::Sparse(mut f)) => {
                if f.load(&interface).is_ok() && f.backend.update_linear(&f.values, None)? {
                    Lu::Sparse(f)
                } else {
                    Lu::new(&interface, false)?
                }
            }
            _ => Lu::new(&interface, false)?,
        };
        rank_warning |= interface.schur_warning(a.dim());
        m.factor_nnz += interface.nnz();
        Ok((interface, rank_warning))
    }
    #[cfg(test)]
    fn apply(&mut self, a: &Matrix, b: &[f64]) -> Result<Vec<f64>> {
        self.apply_into(a, b, Vec::new())
    }

    fn apply_into(&mut self, a: &Matrix, b: &[f64], mut x: Vec<f64>) -> Result<Vec<f64>> {
        match &mut self.factors {
            Factors::Direct(Lu::Sparse(f)) => {
                x.resize(b.len(), 0.);
                f.solve_rows(a, b, &mut x);
                Ok(x)
            }
            Factors::Direct(Lu::Dense(f)) => Ok(f.solve_into(b, x)),
            Factors::Direct(Lu::Chain(_)) => unreachable!("chains are interior factors"),
            Factors::Direct(Lu::Star(f)) => {
                x.clear();
                x.extend_from_slice(b);
                f.solve_in_place(&mut x);
                Ok(x)
            }
            Factors::Star(f) => {
                x.clear();
                x.extend_from_slice(b);
                parallel(&mut x, self.workers, 8192, |i, v| {
                    if i != f.rail {
                        *v /= f.local[i].0;
                    }
                    Ok(())
                })?;
                parallel(&mut f.aggregates, self.workers, 16, |_, port| {
                    let i = port.index;
                    let mut rhs = b[i];
                    for &(j, c) in a.row(i) {
                        if j != i && j != f.rail {
                            rhs -= c * x[j];
                        }
                    }
                    port.value = rhs / f.local[i].0;
                    Ok(())
                })?;
                for port in &f.aggregates {
                    x[port.index] = port.value;
                }
                let mut rhs = b[f.rail];
                for &(i, c) in &f.coupling {
                    rhs -= c * x[i];
                }
                let rail = rhs / f.pivot;
                for (v, local) in x.iter_mut().zip(&f.local) {
                    *v -= local.1 * rail;
                }
                x[f.rail] = rail;
                Ok(x)
            }
            Factors::Bordered(f) => {
                parallel(&mut f.blocks, self.workers, 1, |_, block| {
                    block.solution.clear();
                    block.solution.extend(block.ids.iter().map(|&i| b[i]));
                    block.lu.solve_in_place(&mut block.solution);
                    Ok(())
                })?;
                let rail = &mut f.rail;
                rail.clear();
                rail.extend(f.border.iter().map(|&i| b[i]));
                for block in &f.blocks {
                    let y = &block.solution;
                    for &(k, l, c) in &block.coupling {
                        rail[k] -= c * y[l];
                    }
                }
                f.interface.solve_in_place(rail);
                x.resize(b.len(), 0.);
                for (&i, &v) in f.border.iter().zip(rail.iter()) {
                    x[i] = v;
                }
                for block in &f.blocks {
                    let y = &block.solution;
                    if block.response.len() == 1 {
                        let (&j, w) = block.response.first_key_value().unwrap();
                        let v = rail[j];
                        for ((&i, &t), &r) in block.ids.iter().zip(y).zip(w) {
                            x[i] = t - r * v;
                        }
                    } else {
                        for (l, &i) in block.ids.iter().enumerate() {
                            x[i] = y[l]
                                - block
                                    .response
                                    .iter()
                                    .map(|(&j, w)| w[l] * rail[j])
                                    .sum::<f64>();
                        }
                    }
                }
                Ok(x)
            }
        }
    }
    pub(crate) fn solve(&mut self, a: &Matrix, b: &[f64]) -> Result<(Vec<f64>, Metrics)> {
        self.solve_with_policy(a, b, RankPolicy::Strict)
    }

    pub(crate) fn solve_with_policy(
        &mut self,
        a: &Matrix,
        b: &[f64],
        policy: RankPolicy,
    ) -> Result<(Vec<f64>, Metrics)> {
        self.solve_into_with_policy(a, b, Vec::new(), policy)
    }

    pub(crate) fn solve_into(
        &mut self,
        a: &Matrix,
        b: &[f64],
        buffer: Vec<f64>,
    ) -> Result<(Vec<f64>, Metrics)> {
        self.solve_into_with_policy(a, b, buffer, RankPolicy::Strict)
    }

    pub(crate) fn solve_into_with_policy(
        &mut self,
        a: &Matrix,
        b: &[f64],
        buffer: Vec<f64>,
        policy: RankPolicy,
    ) -> Result<(Vec<f64>, Metrics)> {
        match self.solve_checked_with_policy(a, b, buffer, policy) {
            // Dense pivoting can contaminate a homogeneous MNA block with
            // roundoff from the driven ports. Retry with block-triangular LU.
            Err(_) if !matches!(self.factors, Factors::Direct(Lu::Sparse(_))) => {
                let lu = Lu::sparse(a, self.workers)?;
                self.metrics.factor_nnz = lu.nnz();
                if let Lu::Sparse(f) = &lu {
                    self.metrics.off_block_nnz = f.stats().nnz_off_block;
                }
                self.metrics.sparse_fallback = true;
                self.factors = Factors::Direct(lu);
                self.solve_checked_with_policy(a, b, Vec::new(), policy)
            }
            result => result,
        }
    }
    // Digital bridges replay a bit-exact analog trajectory. When guarding a
    // pivot changed the elimination order, retain the original rounding only
    // if that order independently passes the rank and both residual checks.
    // The guarded factor remains available if the replay candidate fails.
    pub(crate) fn bridge_replay(&self, a: &Matrix) -> Option<Self> {
        if !matches!(&self.factors, Factors::Direct(Lu::Dense(f)) if f.repivoted) {
            return None;
        }
        let lu = Lu::Dense(
            Dense::default()
                .factor_ordered(a, DenseOrder::BridgeReplay)
                .ok()?,
        );
        Some(Self {
            metrics: Metrics {
                factor_nnz: lu.nnz(),
                ..self.metrics
            },
            factors: Factors::Direct(lu),
            workers: self.workers,
        })
    }

    #[cfg(test)]
    pub(crate) fn solve_checked(&mut self, a: &Matrix, b: &[f64]) -> Result<(Vec<f64>, Metrics)> {
        self.solve_checked_into(a, b, Vec::new())
    }

    pub(crate) fn solve_checked_into(
        &mut self,
        a: &Matrix,
        b: &[f64],
        buffer: Vec<f64>,
    ) -> Result<(Vec<f64>, Metrics)> {
        self.solve_checked_with_policy(a, b, buffer, RankPolicy::Strict)
    }

    pub(crate) fn solve_checked_with_policy(
        &mut self,
        a: &Matrix,
        b: &[f64],
        buffer: Vec<f64>,
        policy: RankPolicy,
    ) -> Result<(Vec<f64>, Metrics)> {
        self.solve_checked_impl::<true>(a, b, buffer, policy)
    }

    fn rank_warning(&self, n: usize) -> bool {
        match &self.factors {
            Factors::Direct(f) => f.rank_warning(n),
            Factors::Star(f) => f.pivot.abs() <= schur_warning_threshold(n) * f.rail_scale,
            Factors::Bordered(f) => f.rank_warning,
        }
    }

    fn solve_checked_impl<const PRESCREEN: bool>(
        &mut self,
        a: &Matrix,
        b: &[f64],
        buffer: Vec<f64>,
        policy: RankPolicy,
    ) -> Result<(Vec<f64>, Metrics)> {
        let start = Instant::now();
        #[cfg(any(test, feature = "profiling-counters"))]
        let _phase = crate::profiling::Phase::Solve.enter();
        let mut x = self.apply_into(a, b, buffer)?;
        let mut scratch = [0.; DENSE_MAX];
        let n = a.dim();
        let (warning, weak_reference) = if let Some(f) = self.sparse_numeric() {
            f.row_warnings.expect("sparse apply checked this stamp")
        } else {
            let row = |i| a.row(i).iter().copied();
            let rank = self.rank_warning(n);
            // This screen depends only on the numeric stamp. Star factors
            // are immutable, dense and bordered refactors reset their flags.
            let weak = match &mut self.factors {
                Factors::Direct(Lu::Dense(f)) => &mut f.weak_reference,
                Factors::Direct(Lu::Star(f)) => &mut f.weak_reference,
                Factors::Star(f) => &mut f.weak_reference,
                Factors::Bordered(f) => &mut f.weak_reference,
                _ => unreachable!("sparse and interior factors handled separately"),
            };
            let weak = !rank
                && *weak.get_or_insert_with(|| {
                    if n <= DENSE_MAX {
                        weak_reference_warning(row, &mut scratch[..n], &mut [0.; DENSE_MAX])
                    } else {
                        weak_reference_warning(row, &mut vec![0.; n], &mut vec![0.; n])
                    }
                });
            (rank, weak)
        };
        let dense = self.is_dense();
        let sparse = matches!(self.factors, Factors::Direct(Lu::Sparse(_)));
        let workers = self.workers;
        let healthy = (dense || sparse) && !warning && !weak_reference;
        let trial = policy == RankPolicy::NonlinearNewton && a.gmin_trial(b, &x, healthy);
        if trial || (PRESCREEN && healthy && all_finite(&x) && a.residual_passes(&x, b, workers)) {
            let mut m = self.metrics;
            m.rail_solve = start.elapsed();
            return Ok((x, m));
        }
        // Schur cancellation can leave a small backward error but a
        // resolvable voltage offset. Try a compensated correction first.
        let schur = matches!(
            self.factors,
            Factors::Bordered(_) | Factors::Star(_) | Factors::Direct(Lu::Star(_))
        );
        let refine = weak_reference || (warning && schur);
        // Forced refinement starts by measuring the compensated residual
        // into its own buffer. Keep the unconditional pass in the unscreened
        // test reference and the original gate for all other solutions.
        let accepted = if PRESCREEN && refine {
            None
        } else {
            // A rounded dot can hide the entire residual of a dense KCL row.
            let check =
                a.measure_rows::<false>(&x, b, dense.then_some(&mut scratch), |_, v| v, workers);
            (!check.refine() && !refine).then_some(check)
        };
        let needs_refinement = accepted.is_none();
        // Temporarily move the buffers out so correction solves can borrow
        // the factor. Keep them across RHS changes and dense refactors.
        let mut refinement = if needs_refinement || warning {
            self.refinement().map(std::mem::take).unwrap_or_default()
        } else {
            Refinement::default()
        };
        let (residual, alternate) = if let Some(check) = accepted {
            (check, None)
        } else {
            refine_solution(
                &mut x,
                &mut refinement,
                refine,
                |x, r| a.measure_rows::<false>(x, b, Some(r), |_, v| v, workers),
                |r, buffer| self.apply_into(a, r, buffer),
            )?
        };
        let verified = if residual.score() > 1.
            || warning
            || weak_reference
            || x.iter().any(|v| !v.is_finite())
        {
            refinement.residual.resize(b.len(), 0.);
            verify_refined(
                &live_matrix(a, |_, v| v),
                b,
                &mut x,
                &mut refinement.residual,
                alternate,
                policy,
                workers,
                |r| self.apply_into(a, r, std::mem::take(&mut refinement.candidate)),
            )
        } else {
            Ok(residual.eta)
        };
        if needs_refinement || warning {
            if let Some(work) = self.refinement() {
                *work = refinement;
            }
        }
        // A Schur pivot can leave a resolvable drop across a weak branch
        // even when restoration bounds the shunt current. Prefer a fresh
        // sparse solution if it passes without the extra allowance.
        let retry_schur = schur && refine && matches!(verified, Ok(eta) if eta > BACKWARD_LIMIT);
        if retry_schur || (verified.is_err() && self.sparse_numeric().is_some()) {
            if let Ok((y, eta)) = fresh_solve(a, b, policy, workers, |_, v| v) {
                if !retry_schur || eta <= BACKWARD_LIMIT {
                    let mut metrics = self.metrics;
                    metrics.sparse_fallback = true;
                    metrics.rail_solve = start.elapsed();
                    return Ok((y, metrics));
                }
            }
        }
        verified?;
        let mut m = self.metrics;
        m.rail_solve = start.elapsed();
        Ok((x, m))
    }
}

#[test]
fn issue_2399_refinement_retains_the_best_intermediate_certificate() -> Result<()> {
    let mut x = vec![0.];
    let (best, _) = refine_solution(
        &mut x,
        &mut Refinement::default(),
        false,
        |v, _| ResidualCheck {
            eta: BACKWARD_LIMIT * [6., 7., 2., 4., 5., 3., 4.][v[0] as usize],
            ..Default::default()
        },
        |_, _| Ok(vec![1.]),
    )?;
    assert_eq!(x, [2.]);
    assert_eq!(best.score(), 2.);
    Ok(())
}

#[test]
fn forced_refinement_matches_unscreened_solution_and_certificate() -> Result<()> {
    let mut a = Matrix::new(3);
    for (i, g) in [(0, 3.), (1, 5.)] {
        a.add(i, i, g);
        a.add(i + 1, i + 1, g);
        a.add(i, i + 1, -g);
        a.add(i + 1, i, -g);
    }
    a.add(2, 2, 2_f64.powi(-26));
    a.freeze();
    let b = [1., -0., -1.];
    assert!(weak_reference_warning(
        |i| a.row(i).iter().copied(),
        &mut [0.; 3],
        &mut [0.; 3],
    ));
    let run = |workers, screened| -> Result<_> {
        let mut results = Vec::new();
        for backend in [
            Backend::Auto,
            Backend::Sparse,
            Backend::Schur {
                border: vec![1],
                num_workers: workers,
            },
        ] {
            let mut f = Factorization::with_workers(&a, &backend, workers)?;
            // Direct factors see a weak reference. The Schur pivot instead
            // triggers the warning that also forces the first correction.
            let schur = matches!(backend, Backend::Schur { .. });
            assert_eq!(f.rank_warning(a.dim()), schur);
            assert_eq!(matches!(f.factors, Factors::Star(_)), schur);
            let mut profile = crate::profiling::StageTimings::default();
            let (x, m) = profile.measure(|| {
                if screened {
                    f.solve_checked(&a, &b)
                } else {
                    f.solve_checked_impl::<false>(&a, &b, Vec::new(), RankPolicy::Strict)
                }
            })?;
            let mut r = [0.; 3];
            let check = a.residual_check(&x, &b, Some(&mut r), |_, v| v, workers);
            let c = profile.counters;
            results.push((
                x.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
                r.map(f64::to_bits),
                [check.eta, check.scaled_residual, check.scaled_rhs].map(f64::to_bits),
                (
                    m.gamma_dim,
                    m.structural_nnz,
                    m.rail_row_nnz,
                    m.sparse_fallback,
                    m.reused_factor,
                    m.factor_nnz,
                    m.off_block_nnz,
                ),
                (
                    c.chord_hits,
                    c.reduced_solves,
                    c.helix_gp_fallbacks,
                    c.watchdog_backtracks,
                    c.scc_evals,
                ),
            ));
        }
        Ok(results)
    };
    let reference = run(1, false)?;
    for workers in [1, 4, 8] {
        assert_eq!(run(workers, true)?, reference);
    }
    Ok(())
}

pub fn solve(a: &Matrix, b: &[f64], backend: &Backend) -> Result<(Vec<f64>, Metrics)> {
    if a.dim() != b.len() {
        return Err(error("matrix/rhs dimension mismatch"));
    }
    if !all_finite(b) {
        return Err(error("non-finite linear right hand side"));
    }
    Factorization::new(a, backend)?.solve(a, b)
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum JumpSolve {
    Strict,
    Refined,
}

pub(crate) const JUMP_RATE_SCALE: f64 = (1_u64 << 40) as f64;

/// Rectangular sparse elimination for differentiated constraints at a jump.
/// State columns precede derivative columns. Derivative gauges can be free;
/// a free state or an incompatible constraint is an initialization error.
pub(crate) fn jump_state_and_rates(
    equations: Vec<(BTreeMap<usize, f64>, f64, f64)>,
    n: usize,
    verify: bool,
    kcl_rows: &[usize],
    abstol: f64,
    vntol: f64,
    mode: JumpSolve,
) -> Result<Vec<f64>> {
    let kcl = JumpKcl {
        rows: kcl_rows,
        abstol,
        vntol,
        mode,
    };
    full_constrained_solution(equations, 2 * n, 0..n, verify, Some(kcl))
}

struct JumpKcl<'a> {
    mode: JumpSolve,
    rows: &'a [usize],
    abstol: f64,
    vntol: f64,
}

// The inductive startup adjoint also needs both halves of the solution,
// but its transposed columns and rows do not have the forward jump units.
pub(crate) fn constrained_state_and_rates(
    equations: Vec<(BTreeMap<usize, f64>, f64, f64)>,
    n: usize,
    verify: bool,
) -> Result<Vec<f64>> {
    full_constrained_solution(equations, 2 * n, 0..n, verify, None)
}

type ConstraintRow = (Vec<(usize, f64)>, f64, f64);
type ConstraintPivot = (usize, usize, f64); // stable row ID, column, divisor

// Back substitution must retain a resolved unit difference between
// coefficients near 2^50, even when a slope is free.
const ROUND_OFF: f64 = f64::EPSILON;
const MARKOWITZ_ROW_TOL: f64 = 16. * ROUND_OFF;
const ORDERED_CONSTRAINT_LIMIT: usize = 64;

fn compact_constraints(
    equations: Vec<(BTreeMap<usize, f64>, f64, f64)>,
    columns: usize,
) -> (Vec<ConstraintRow>, Vec<Vec<usize>>) {
    // Map iteration gives sorted rows. Structural zeros must not hide
    // one-variable equations or enter the column index.
    let mut col_rows = vec![Vec::new(); columns];
    let mut rows = Vec::with_capacity(equations.len());
    for (id, (row, b, floor)) in equations.into_iter().enumerate() {
        let mut entries = Vec::with_capacity(row.len());
        for (k, v) in row {
            if v != 0. {
                entries.push((k, v));
                if k < columns {
                    col_rows[k].push(id);
                }
            }
        }
        rows.push((entries, b, floor));
    }
    (rows, col_rows)
}

// The transposed startup projection also has free gauges. Only the
// requested multipliers need to be unique in that system.
pub(crate) fn constrained_solution(
    equations: Vec<(BTreeMap<usize, f64>, f64, f64)>,
    columns: usize,
    required: std::ops::Range<usize>,
    verify: bool,
) -> Result<Vec<f64>> {
    let mut x = full_constrained_solution(equations, columns, required.clone(), verify, None)?;
    x.copy_within(required.clone(), 0);
    x.truncate(required.len());
    Ok(x)
}

// Sampled white feedthrough has two blocks of equal size. A mixed pivot
// from G^T h + C^T y can leave roundoff in h even when C^T h = 0 fixes
// it exactly. On failure prefer constraints involving h alone, retaining
// the rank bounds, free-variable check and verification of every row.
pub(crate) fn sampled_adjoint(
    mut equations: Vec<(BTreeMap<usize, f64>, f64, f64)>,
    required: usize,
) -> Result<Vec<f64>> {
    let columns = equations.len();
    constrained_solution(equations.clone(), columns, 0..required, true).or_else(|original| {
        // A voltage clamp fixes h[j] exactly but can leave its charge
        // multiplier y[j] free. Pivoting on that column first can resolve
        // a different gate voltage by cancellation. Put these multipliers
        // last, leaving every equation and the requested h order intact.
        let dim = columns / 2;
        let mut clamped = vec![false; dim];
        for (row, rhs, _) in &equations[..dim] {
            if *rhs == 0. && row.len() == 1 {
                let (&j, _) = row.first_key_value().unwrap();
                if j < dim {
                    clamped[j] = true;
                }
            }
        }
        let mut order: Vec<_> = (0..dim).collect();
        order.sort_by_key(|&j| clamped[j]);
        let mut y = vec![0; dim];
        for (i, j) in order.into_iter().enumerate() {
            y[j] = dim + i;
        }
        for (row, _, _) in &mut equations[..dim] {
            for (j, value) in row.split_off(&dim) {
                row.insert(y[j - dim], value);
            }
        }
        let mut h = solve_constraints(
            equations,
            columns,
            0..required,
            true,
            None,
            |rows, cols, needed, retry| ordered_solution(rows, cols, needed, retry, dim),
        )
        .map_err(|_| original)?;
        h.truncate(required);
        Ok(h)
    })
}

fn full_constrained_solution(
    equations: Vec<(BTreeMap<usize, f64>, f64, f64)>,
    columns: usize,
    required: std::ops::Range<usize>,
    verify: bool,
    jump_kcl: Option<JumpKcl<'_>>,
) -> Result<Vec<f64>> {
    let eliminate = if columns > ORDERED_CONSTRAINT_LIMIT {
        eliminate_markowitz
    } else {
        eliminate_ordered
    };
    solve_constraints(equations, columns, required, verify, jump_kcl, eliminate)
}

fn solve_constraints(
    equations: Vec<(BTreeMap<usize, f64>, f64, f64)>,
    columns: usize,
    required: std::ops::Range<usize>,
    verify: bool,
    jump_kcl: Option<JumpKcl<'_>>,
    eliminate: impl Fn(
        Vec<ConstraintRow>,
        Vec<Vec<usize>>,
        std::ops::Range<usize>,
        bool,
    ) -> Result<Vec<f64>>,
) -> Result<Vec<f64>> {
    let (mut original, mut col_rows) = compact_constraints(equations, columns);
    if original
        .iter()
        .any(|(row, _, _)| row.last().is_some_and(|&(k, _)| k >= columns))
    {
        return Err(error("constraint column out of bounds"));
    }

    if jump_kcl.is_some() {
        for row in differentiated_cutsets(&original, required.end)? {
            for &(j, _) in &row.0 {
                col_rows[j].push(original.len());
            }
            original.push(row);
        }
    }

    let index_rows = |rows: &[ConstraintRow]| {
        // Elimination consumes the index and may insert fill or leave stale entries.
        let mut col_rows = vec![Vec::new(); columns];
        for (id, (row, _, _)) in rows.iter().enumerate() {
            for &(j, _) in row {
                col_rows[j].push(id);
            }
        }
        col_rows
    };
    let incidence = || index_rows(&original);
    let residual = |original: &[ConstraintRow], x: &[f64]| {
        let mut rows = original.to_vec();
        for (row, rhs, _) in &mut rows {
            // Accumulate both the product error and the addition error
            // before solving for the correction in physical units.
            let (mut hi, mut lo) = (*rhs, 0.);
            for &(j, a) in row.iter() {
                let product = -a * x[j];
                let (sum, tail) = two_sum(hi, product);
                hi = sum;
                lo += tail + (-a).mul_add(x[j], -product);
            }
            *rhs = hi + lo;
        }
        rows
    };
    let (x, retry, scaled) = if jump_kcl
        .as_ref()
        .is_some_and(|k| k.mode == JumpSolve::Refined)
    {
        // A successful unscaled elimination may still have discarded a
        // femtofarad row. Use equilibrated pivots for refinement too.
        let mut x = equilibrated_jump(original.clone(), col_rows, required.end, false)?;
        for _ in 0..2 {
            let correction =
                equilibrated_jump(residual(&original, &x), incidence(), required.end, false)?;
            for (v, d) in x.iter_mut().zip(correction) {
                *v += d;
            }
        }
        // Repeating the same pivots can keep discarding the same
        // coupling charge. Try the alternate order on the residual,
        // including on the tangent used to approach the final bias.
        let mut err = constraint_error(&original, &x);
        if err > 0. {
            if let Ok(delta) =
                equilibrated_jump(residual(&original, &x), incidence(), required.end, true)
            {
                let y: Vec<_> = x.iter().zip(delta).map(|(v, d)| v + d).collect();
                let next = constraint_error(&original, &y);
                if next < err {
                    x = y;
                    err = next;
                }
            }
        }
        if !verify || err == 0. {
            return Ok(x);
        }
        (x, None, true)
    } else {
        // Keep the original pivot order and its exact bits whenever it succeeds.
        let first_solve = eliminate(original.clone(), col_rows, required.clone(), false);
        // A forward-biased junction can put a huge conductance in the
        // same KCL row as a femtofarad rate coefficient. Pivoting there
        // can lose a state constraint, even on a nominally full-rank
        // tangent. Retry with state-only laws ahead of mixed rows.
        // Leave genuine free states and incompatible rows to the usual
        // checks, including during the final unlimited restamp.
        let lost_state = || match &first_solve {
            Err(_) => true,
            Ok(x) => original.iter().any(|row| {
                row.0.last().is_some_and(|&(j, _)| j < required.end)
                    && constraint_error(std::slice::from_ref(row), x) > 0.
            }),
        };
        if jump_kcl.is_some() && lost_state() {
            if let Ok(y) = ordered_solution(
                original.clone(),
                incidence(),
                required.clone(),
                false,
                required.end,
            ) {
                if constraint_error(&original, &y) == 0. {
                    return Ok(y);
                }
            }
        }
        let scaled =
            first_solve.is_err() && jump_kcl.is_some() && columns > ORDERED_CONSTRAINT_LIMIT;
        let mut x = if scaled {
            let recovered = equilibrated_jump(original.clone(), incidence(), required.end, false)?;
            // Intermediate tangents can have conflicting right-hand sides. Keep
            // the recovered pivot order until Newton requests verification.
            if !verify {
                return Ok(recovered);
            }
            recovered
        } else {
            first_solve?
        };
        // Check all columns in the original units, including unrequested slopes.
        let first = constraint_error(&original, &x);
        if first == 0. {
            return Ok(x);
        }
        let retry = if scaled {
            equilibrated_jump(original.clone(), incidence(), required.end, true)
        } else {
            eliminate(original.clone(), incidence(), required.clone(), true)
        };
        if retry.as_ref().is_ok_and(|y| {
            let second = constraint_error(&original, y);
            second == 0. || (!verify && second < first)
        }) {
            return retry;
        }
        if !verify {
            return Ok(x);
        }
        if jump_kcl.is_none() {
            // In a transposed projection, cancellation between coupled fluxes
            // can leave tiny nonzero multipliers in a homogeneous rate block.
            // Refine only after both pivot orders failed verification. Keep
            // the original free-variable gauge and recheck every original row.
            for _ in 0..2 {
                let delta = eliminate(
                    residual(&original, &x),
                    incidence(),
                    required.clone(),
                    false,
                )?;
                for (v, d) in x.iter_mut().zip(delta) {
                    *v += d;
                }
                if constraint_error(&original, &x) == 0. {
                    return Ok(x);
                }
            }
        }
        (x, retry.ok(), scaled)
    };
    // A small state system can cross the sparse ordering threshold when
    // its rate columns are appended. Redundant gate-charge constraints
    // may then pivot before an exact KVL row. Retry in state order and
    // require every original equation to pass at its original tolerance.
    if jump_kcl.is_some()
        && columns > ORDERED_CONSTRAINT_LIMIT
        && required.end <= ORDERED_CONSTRAINT_LIMIT
    {
        for retry in [false, true] {
            if let Ok(y) = eliminate_ordered(original.clone(), incidence(), required.clone(), retry)
            {
                if constraint_error(&original, &y) == 0. {
                    return Ok(y);
                }
            }
        }
    }
    // Verification in original units failed. Only native electrical KCL rows have an
    // absolute tolerance in amperes. Check all other rows as before.
    if let Some(kcl) = jump_kcl.as_ref().filter(|kcl| !kcl.rows.is_empty()) {
        for &id in kcl.rows {
            let (row, _, floor) = &mut original[id];
            // On a high-impedance node, even a sub-pA residual can hide
            // a large voltage conflict. Rate columns have different units.
            let max_state_coeff = row
                .iter()
                .take_while(|&&(j, _)| j < required.end)
                .map(|&(_, value)| value.abs())
                .fold(0_f64, f64::max);
            let current_floor = if max_state_coeff > 0. {
                kcl.abstol.min(kcl.vntol * max_state_coeff)
            } else {
                kcl.abstol
            };
            *floor = floor.max(current_floor);
        }
        if constraint_error(&original, &x) == 0. {
            return Ok(x);
        }
        if let Some(y) = retry.filter(|y| constraint_error(&original, y) == 0.) {
            return Ok(y);
        }
    }
    // The first solve can have full rank but fail verification. Ordered
    // elimination can lose a winding balance against a large source slope,
    // and a Markowitz retry can leave only tiny rate terms in a charge row
    // after pivoting on conductance. Give these failures the same scaled
    // retry as a rank failure, checking every row in its original units.
    if jump_kcl.is_some() && !scaled {
        if let Ok(y) =
            equilibrated_jump(original.clone(), index_rows(&original), required.end, true)
        {
            if constraint_error(&original, &y) == 0. {
                return Ok(y);
            }
        }
    }
    // A small winding or charge equation can be lost beneath a much
    // larger pivot. Correct the residual in the original units and
    // accept only after checking every original row.
    if jump_kcl.is_some() && required.end <= ORDERED_CONSTRAINT_LIMIT {
        for alternate in [false, true] {
            let mut y = x.clone();
            for _ in 0..2 {
                let Ok(correction) = eliminate_ordered(
                    residual(&original, &y),
                    index_rows(&original),
                    required.clone(),
                    alternate,
                ) else {
                    break;
                };
                for (v, d) in y.iter_mut().zip(correction) {
                    *v += d;
                }
                if constraint_error(&original, &y) == 0. {
                    return Ok(y);
                }
            }
        }
    }
    Err(error("incompatible charge and algebraic constraints"))
}

// A conductance can cancel and leave a capacitance below the Markowitz
// row cutoff. Change rate units and equilibrate with exact powers of two
// for rank recovery or a failed residual check. Verify in the original units.
fn equilibrated_jump(
    mut rows: Vec<ConstraintRow>,
    col_rows: Vec<Vec<usize>>,
    n: usize,
    retry: bool,
) -> Result<Vec<f64>> {
    for (row, rhs, _) in &mut rows {
        let mut peak = 0_f64;
        for (j, value) in row.iter_mut() {
            if *j >= n {
                *value *= JUMP_RATE_SCALE;
            }
            peak = peak.max(value.abs());
        }
        if !peak.is_finite() {
            return Err(error("non-finite constraint coefficient"));
        }
        let divisor = row_divisor(peak);
        for (_, value) in row {
            *value /= divisor;
        }
        *rhs /= divisor;
    }
    let mut x = eliminate_markowitz(rows, col_rows, 0..n, retry)?;
    for rate in &mut x[n..] {
        *rate *= JUMP_RATE_SCALE;
    }
    if x.iter().any(|v| !v.is_finite()) {
        return Err(error("non-finite jump state or rate"));
    }
    Ok(x)
}

// Zero means every row passed the original tolerance comparison.
fn constraint_error(original: &[ConstraintRow], x: &[f64]) -> f64 {
    let mut worst = 0_f64;
    for (r, b, absolute_floor) in original {
        let residual = r.iter().map(|&(i, v)| v * x[i]).sum::<f64>() - b;
        let scale = b.abs() + r.iter().map(|&(i, v)| (v * x[i]).abs()).sum::<f64>();
        let tolerance = absolute_floor + 1e-10 * scale.max(1e-30);
        if !residual.is_finite() {
            return f64::INFINITY;
        }
        if residual.abs() > tolerance {
            worst = worst.max(residual.abs() / tolerance);
        }
    }
    worst
}

// A cutset is a combination of KCL rows in which all displacement
// currents and all non-winding terms cancel. Expose its derivative before
// solving for the state: a large free common-mode voltage rate can otherwise
// hide a violation of the combined equation in every individual residual.
fn differentiated_cutsets(rows: &[ConstraintRow], n: usize) -> Result<Vec<ConstraintRow>> {
    // In each fixed-charge MNA pair, match the stored flux to the rates
    // in KVL. The self-inductance is negative even for coupled windings.
    let mut winding = vec![false; n];
    for (i, [charge, (row, _, _)]) in rows.as_chunks::<2>().0.iter().take(n).enumerate() {
        let (state, rates) = row.split_at(row.partition_point(|&(j, _)| j < n));
        let stored = charge.0.iter().copied().take_while(|&(j, _)| j < n);
        let voltage = match state {
            [(_, a)] => a.abs() == 1.,
            [(_, a), (_, b)] => a.abs() == 1. && *a == -*b,
            _ => false,
        };
        winding[i] = voltage
            && rates.iter().any(|&(j, a)| j == n + i && a < 0.)
            && rates.iter().map(|&(j, a)| (j - n, a)).eq(stored);
    }
    if !winding.contains(&true) {
        return Ok(Vec::new());
    }
    reduce_cutsets(rows, &winding)
}

// solve_jump_trial replaces the first plate KCL by the group sum and
// appends its derivative. Recover the magnitude before that sum cancelled
// internal conductances. The other plates still carry their individual G
// rows, so the missing contribution is the sum less those retained rows.
fn seed_plate_peaks(
    rows: &[ConstraintRow],
    laws: &mut [ConstraintRow],
    incidence: &[Vec<usize>],
    position: &[usize],
    columns: &mut [CutsetColumn],
) {
    let n = incidence.len();
    if rows.len() <= 2 * n {
        return;
    }
    let pairs = rows.as_chunks::<2>().0;
    let mut seen = vec![false; n];
    for (i, [charge, (sum, _, _)]) in pairs.iter().take(n).enumerate() {
        if seen[i]
            || charge.0.last().is_none_or(|&(j, _)| j >= n)
            || sum.last().is_none_or(|&(j, _)| j >= n)
        {
            continue;
        }
        // Match the projected KCL exactly. In particular a voltage-source
        // law sharing a column must never inherit the conductance scale.
        let Some(candidates) = sum
            .iter()
            .map(|&(j, _)| &incidence[j])
            .min_by_key(|ids| ids.len())
        else {
            continue;
        };
        let Some(&id) = candidates.iter().rev().find(|&&id| {
            laws[id]
                .0
                .iter()
                .copied()
                .eq(sum.iter().map(|&(j, a)| (n + j, a)))
        }) else {
            continue;
        };
        let mut plates = vec![i];
        seen[i] = true;
        let mut retained = BTreeMap::<usize, (f64, CutsetPeak)>::new();
        while let Some(p) = plates.pop() {
            let [q, kcl] = &pairs[p];
            for &(j, _) in q.0.iter().take_while(|&&(j, _)| j < n) {
                if !seen[j] {
                    seen[j] = true;
                    plates.push(j);
                }
            }
            if p != i {
                for &(j, a) in kcl.0.iter().take_while(|&&(j, _)| j < n) {
                    // Scale first so opposing near-maximum stamps can be
                    // added in magnitude without overflowing.
                    let term = ROUND_OFF * a;
                    let (total, peak) = retained.entry(j).or_default();
                    *total += term;
                    peak.roundoff += term.abs();
                    peak.steps += 1;
                }
            }
        }
        laws[id].0.retain(|&(k, a)| {
            let j = k - n;
            if let (Some(col), Some(&(total, mut peak))) =
                (columns.get_mut(position[j]), retained.get(&j))
            {
                let net = ROUND_OFF * a;
                peak.roundoff += (net - total).abs();
                // Even an exact final subtraction can expose rounding
                // from parallel stamps in the individual plate rows.
                if a.abs() <= peak.stamp_bound(peak.steps - 1) {
                    return false;
                }
                if peak.roundoff > net.abs() {
                    col.peaks.insert(id, peak);
                }
            }
            true
        });
    }
}

fn reduce_cutsets(
    equations: impl AsRef<[ConstraintRow]>,
    winding: &[bool],
) -> Result<Vec<ConstraintRow>> {
    let rows = equations.as_ref();
    let n = winding.len();
    // Use the supplied rate laws only. A zero plate current at a corner
    // says nothing about its slope. Pure winding laws are already explicit.
    let mut laws = Vec::new();
    let mut incidence = vec![Vec::new(); n];
    let mut algebraic = vec![None; n];
    for (i, (row, rhs, floor)) in rows.iter().enumerate() {
        if row.first().is_some_and(|&(j, _)| j >= n) && row.iter().any(|&(j, _)| !winding[j - n]) {
            // An algebraic pair is the same law on rates and on states.
            // A projected plate derivative is appended after the pairs.
            if i < 2 * n
                && i % 2 == 0
                && rows.get(i + 1).is_some_and(|(state, _, _)| {
                    state
                        .iter()
                        .copied()
                        .eq(row.iter().map(|&(j, a)| (j - n, a)))
                })
            {
                algebraic[i / 2] = Some(laws.len());
            }
            for &(j, _) in row {
                incidence[j - n].push(laws.len());
            }
            laws.push((row.clone(), *rhs, *floor));
        }
    }
    // Take the Schur complement of the conductance block before touching
    // the plates. Pivoting each internal node on its own KCL keeps the
    // conductance multipliers bounded by one, even along a long chain.
    // Leave zero-diagonal laws (e.g. ideal sources) until after that block.
    let mut order: Vec<_> = (0..n)
        .filter(|&j| !incidence[j].is_empty() && !winding[j])
        .collect();
    order.sort_unstable_by_key(|&j| {
        let block = match algebraic[j] {
            Some(id) if incidence[j].binary_search(&id).is_ok() => 0,
            Some(_) => 1,
            None => 2,
        };
        (block, incidence[j].len(), j)
    });
    let first = order.len();
    order.extend((0..n).filter(|&j| !incidence[j].is_empty() && winding[j]));
    if first == order.len() || first == 0 {
        return Ok(Vec::new());
    }
    // The winding columns retain their relative order, so the final
    // rows map back to sorted rate columns without another permutation.
    let mut position = vec![0; n];
    for (k, &j) in order.iter().enumerate() {
        position[j] = k;
    }
    let mut internal: Vec<_> = order[..first]
        .iter()
        .map(|&j| CutsetColumn {
            kcl: algebraic[j],
            peaks: BTreeMap::new(),
        })
        .collect();
    seed_plate_peaks(rows, &mut laws, &incidence, &position, &mut internal);
    let columns = order
        .iter()
        .map(|&j| std::mem::take(&mut incidence[j]))
        .collect();
    for (row, _, _) in &mut laws {
        for (j, _) in row.iter_mut() {
            *j = position[*j - n];
        }
        row.sort_unstable_by_key(|&(j, _)| j);
    }
    let pivots = ordered_pivots(&mut laws, columns, false, 0, &mut internal, |_| {})?;
    let mut cuts = Vec::new();
    for (id, j, _) in pivots {
        if j >= first {
            let (mut row, rhs, floor) = std::mem::take(&mut laws[id]);
            for (j, _) in &mut row {
                *j = n + order[*j];
            }
            cuts.push((row, rhs, floor));
        }
    }
    Ok(cuts)
}

fn eliminate_ordered(
    rows: Vec<ConstraintRow>,
    col_rows: Vec<Vec<usize>>,
    required: std::ops::Range<usize>,
    retry: bool,
) -> Result<Vec<f64>> {
    ordered_solution(rows, col_rows, required, retry, 0)
}

fn ordered_solution(
    mut rows: Vec<ConstraintRow>,
    col_rows: Vec<Vec<usize>>,
    required: std::ops::Range<usize>,
    retry: bool,
    state_end: usize,
) -> Result<Vec<f64>> {
    let mut free = vec![Vec::new(); col_rows.len()];
    // A state-first retry can overturn a rank failure. Track roundoff
    // through elimination in both blocks: a spurious rate pivot can
    // conceal a free state just as a spurious state pivot can. Use the
    // cutset error bounds without giving any KCL row pivot priority.
    let mut bounds = Vec::new();
    if state_end != 0 {
        bounds.resize_with(col_rows.len(), CutsetColumn::default);
    }
    let pivots = ordered_pivots(&mut rows, col_rows, retry, state_end, &mut bounds, |j| {
        free[j].push((j, 1.))
    })?;
    constraint_back_substitution(&rows, &pivots, free)?.unique(required)
}

#[derive(Default)]
struct CutsetColumn {
    kcl: Option<usize>,
    peaks: BTreeMap<usize, CutsetPeak>,
}

// Fill carries the errors of earlier pivots without adding another leg
// to the original diagonal. Keep that absolute error separate.
#[derive(Clone, Copy, Default)]
struct CutsetPeak {
    roundoff: f64,
    steps: usize,
    inherited: f64,
}

impl CutsetPeak {
    fn new(value: f64) -> Self {
        Self {
            roundoff: ROUND_OFF * value.abs(),
            ..Self::default()
        }
    }

    fn stamp_bound(self, steps: usize) -> f64 {
        // Each addition can cost half an epsilon on the original scale.
        // Steps count neighbours, so allow at least 64 epsilons for
        // parallel elements accumulated into the same matrix entries.
        self.roundoff * (0.5 * steps as f64).max(64.)
    }

    fn bound(self) -> f64 {
        self.stamp_bound(self.steps) + self.inherited
    }

    fn update(&mut self, from: Self, weight: f64, error: f64) {
        let carry = if self.roundoff != 0. && from.roundoff != 0. {
            // Either row can carry the original diagonal after a pivot
            // tie. Keep its scale when removing another stamped leg.
            self.roundoff = self.roundoff.max(weight * from.roundoff);
            self.steps = self.steps.max(from.steps) + 1;
            from.inherited
        } else {
            // A fill entry has no original stamp. Transfer its absolute
            // error without counting another addition to the diagonal.
            from.bound()
        };
        self.inherited += weight * carry + error;
    }
}

fn ordered_pivots(
    rows: &mut [ConstraintRow],
    mut col_rows: Vec<Vec<usize>>,
    retry: bool,
    state_end: usize,
    internal: &mut [CutsetColumn],
    mut free: impl FnMut(usize),
) -> Result<Vec<ConstraintPivot>> {
    let columns = col_rows.len();
    // A singleton created by elimination can amplify the preceding
    // cancellation at every stage of a capacitive ladder.
    let orig_singleton = retry.then(|| rows.iter().map(|r| r.0.len() == 1).collect::<Vec<_>>());
    // The index uses stable row IDs. Pivot ties follow the last slot in
    // the current permutation, including all preceding pivot swaps.
    let mut order: Vec<_> = (0..rows.len()).collect();
    let mut pos = order.clone();
    let mut seen_stamp = vec![0_u32; rows.len()];
    let mut stamp = 0_u32;
    let mut scratch = Vec::new();
    let mut pivots = vec![];
    for j in 0..columns {
        let start = pivots.len();
        // Cancellation leaves stale IDs, and reinsertion can duplicate them.
        // All earlier columns have been eliminated from every active row.
        // Reserve zero for unseen rows, including after a stamp reset.
        if stamp == u32::MAX {
            seen_stamp.fill(0);
            stamp = 0;
        }
        stamp += 1;
        let mut incident = std::mem::take(&mut col_rows[j]);
        incident.retain(|&id| {
            if pos[id] < start || seen_stamp[id] == stamp {
                return false;
            }
            seen_stamp[id] = stamp;
            rows[id].0.first().is_some_and(|&(c, _)| c == j)
        });
        let kcl = internal.get(j).and_then(|col| col.kcl);
        let candidate = incident
            .iter()
            .map(|&id| {
                // A one-variable constraint fixes this state exactly. Pivot
                // it before a larger KCL coefficient, or back substitution
                // can recover a zero charge by cancelling noisy currents.
                let r = &rows[id].0;
                let singleton =
                    r.len() == 1 && orig_singleton.as_ref().is_none_or(|initial| initial[id]);
                (
                    id,
                    (kcl == Some(id), singleton, r.last().unwrap().0 < state_end),
                    r[0].1.abs(),
                )
            })
            .max_by(|a, b| {
                a.1.cmp(&b.1)
                    .then_with(|| a.2.total_cmp(&b.2))
                    .then_with(|| pos[a.0].cmp(&pos[b.0]))
            });
        let Some((pivot_id, _, _)) = candidate else {
            free(j);
            continue;
        };
        let p = pos[pivot_id];
        pos.swap(order[start], pivot_id);
        order.swap(start, p);
        let (r, b, floor) = std::mem::take(&mut rows[pivot_id]);
        let d = r[0].1;
        pivot(d)?;
        // Fill can inherit an earlier cancellation even if the last
        // subtraction did not shrink both operands. Such a pivot cannot
        // establish uniqueness on a state-first retry.
        if state_end != 0
            && internal[j]
                .peaks
                .get(&pivot_id)
                .is_some_and(|p| d.abs() <= p.bound())
        {
            return Err(error("underdetermined jump state"));
        }
        for id in incident {
            if id == pivot_id {
                continue;
            }
            let (other, rhs, _) = &mut rows[id];
            let v = other[0].1;
            let m = v / d;
            // For z = old - (v/d)*a, errors in v and d enter with weights
            // |a/d| and |m*a/d|, both at most one in the conductance
            // block. An untouched KCL diagonal already sums its legs.
            let multiplier_error = internal.get(j).map_or(0., |col| {
                let diagonal = if kcl == Some(pivot_id) {
                    CutsetPeak::new(d).bound()
                } else {
                    0.
                };
                let ed = col.peaks.get(&pivot_id).map_or(diagonal, |p| p.bound());
                let ev = col.peaks.get(&id).map_or(0., |p| p.bound());
                (ev + m.abs() * ed).min(v.abs()) / d.abs()
            });
            *rhs -= m * b;
            // Copy untouched entries verbatim. Only pivot columns take
            // part in the subtraction, with +0 as the old value for fill.
            scratch.clear();
            let mut tail = other[1..].iter().copied().peekable();
            for &(k, a) in &r[1..] {
                while let Some(entry) = tail.next_if(|&(c, _)| c < k) {
                    scratch.push(entry);
                }
                let previous = tail.next_if(|&(c, _)| c == k);
                let old = previous.map_or(0., |(_, v)| v);
                let change = m * a;
                let z = old - change;
                // On a state-first retry keep every nonzero remainder and
                // its bound until pivot selection, in both blocks. Dropping
                // one can turn a coupled row into a false singleton.
                if z == 0. || (state_end == 0 && z.abs() <= 2. * ROUND_OFF * old.abs()) {
                    if let Some(col) = internal.get_mut(k) {
                        col.peaks.remove(&id);
                    }
                    continue;
                }
                if let Some(col) = internal.get_mut(k) {
                    let from = col
                        .peaks
                        .get(&pivot_id)
                        .copied()
                        .unwrap_or(CutsetPeak::new(a));
                    let mut peak = col.peaks.remove(&id).unwrap_or(CutsetPeak::new(old));
                    peak.update(from, m.abs(), a.abs() * multiplier_error);
                    // A small fill or a surviving weak coupling is not a
                    // cancellation unless the result shrank below both terms.
                    if state_end == 0
                        && z.abs() < old.abs()
                        && z.abs() < change.abs()
                        && z.abs() <= peak.bound()
                    {
                        continue;
                    }
                    col.peaks.insert(id, peak);
                }
                scratch.push((k, z));
                if previous.is_none() && k < columns {
                    col_rows[k].push(id);
                }
            }
            scratch.extend(tail);
            std::mem::swap(other, &mut scratch);
        }
        rows[pivot_id] = (r, b, floor);
        pivots.push((pivot_id, j, d));
    }
    Ok(pivots)
}

type DegreeHeap = BinaryHeap<Reverse<(usize, usize)>>;

// Entries can become current again after fill or cancellation. Equal keys
// pop consecutively, so keep just one copy of each of the six minima.
fn minimum_degrees(
    heap: &mut DegreeHeap,
    current: impl Fn(usize, usize) -> bool,
) -> impl Iterator<Item = usize> {
    let mut minima = [Reverse((0, 0)); 6];
    let mut count = 0;
    while count < minima.len() {
        let Some(key @ Reverse((degree, id))) = heap.pop() else {
            break;
        };
        if current(degree, id) && (count == 0 || minima[count - 1] != key) {
            minima[count] = key;
            count += 1;
        }
    }
    heap.extend(&minima[..count]);
    minima.into_iter().take(count).map(|Reverse((_, id))| id)
}

struct Markowitz {
    retry: bool,
    active_row: Vec<bool>,
    active_col: Vec<bool>,
    // Incidence lists may contain stale or repeated IDs. Degrees count
    // exactly the live entries, independently of those lists.
    col_rows: Vec<Vec<usize>>,
    col_deg: Vec<usize>,
    row_max: Vec<f64>,
    init_row_max: Vec<f64>,
    singletons_row: Vec<usize>,
    singletons_col: Vec<usize>,
    row_heap: DegreeHeap,
    col_heap: DegreeHeap,
}

impl Markowitz {
    fn new(rows: &[ConstraintRow], col_rows: Vec<Vec<usize>>) -> Self {
        let mut state = Self {
            retry: false,
            active_row: vec![false; rows.len()],
            active_col: vec![true; col_rows.len()],
            col_deg: col_rows.iter().map(Vec::len).collect(),
            col_rows,
            row_max: vec![0.; rows.len()],
            init_row_max: Vec::new(),
            singletons_row: Vec::new(),
            singletons_col: Vec::new(),
            row_heap: DegreeHeap::new(),
            col_heap: DegreeHeap::new(),
        };
        for (id, (row, _, _)) in rows.iter().enumerate() {
            state.update_row(id, row);
        }
        state.init_row_max = state.row_max.clone();
        for j in 0..state.col_deg.len() {
            state.update_column(j);
        }
        state
    }

    fn update_row(&mut self, id: usize, row: &[(usize, f64)]) {
        self.active_row[id] = !row.is_empty();
        if row.is_empty() {
            return;
        }
        if !self.retry && row.len() == 1 {
            self.singletons_row.push(id);
        }
        // Cache this for column searches through high-degree hub rows.
        let max = row.iter().fold(0_f64, |m, &(_, v)| m.max(v.abs()));
        // Retire cancellation immediately on retry so it cannot set a
        // column maximum or inflate a degree in the next pivot search.
        if self.retry
            && self.init_row_max[id].is_finite()
            && max <= MARKOWITZ_ROW_TOL * self.init_row_max[id]
        {
            self.deactivate_row(id, row);
            return;
        }
        if max < self.row_max[id] {
            // A previously rejected leaf can now meet the threshold.
            for &(k, v) in row {
                if self.col_deg[k] == 1 && v.abs() >= 0.1 * max {
                    self.singletons_col.push(k);
                }
            }
        }
        self.row_max[id] = max;
        if !self.retry {
            self.row_heap.push(Reverse((row.len(), id)));
        }
    }

    fn update_column(&mut self, j: usize) {
        let degree = self.col_deg[j];
        if degree == 1 {
            self.singletons_col.push(j);
        }
        if degree > 0 {
            self.col_heap.push(Reverse((degree, j)));
        }
    }

    fn entry(&self, rows: &[ConstraintRow], id: usize, j: usize) -> Option<f64> {
        if !self.active_row[id] {
            return None;
        }
        let row = &rows[id].0;
        let i = row.binary_search_by_key(&j, |p| p.0).ok()?;
        Some(row[i].1)
    }

    fn deactivate_row(&mut self, id: usize, row: &[(usize, f64)]) {
        self.active_row[id] = false;
        for &(j, _) in row {
            self.col_deg[j] -= 1;
            if self.active_col[j] {
                self.update_column(j);
            }
        }
    }

    fn select(&mut self, rows: &[ConstraintRow]) -> Option<ConstraintPivot> {
        while let Some(pivot @ (id, _, d)) = self.candidate(rows) {
            // A large pivot relative to the remaining row can still be
            // just the rounding error of a dependent equation.
            if !d.is_finite()
                || !self.init_row_max[id].is_finite()
                || self.row_max[id] > MARKOWITZ_ROW_TOL * self.init_row_max[id]
            {
                return Some(pivot);
            }
            self.deactivate_row(id, &rows[id].0);
        }
        None
    }

    fn candidate(&mut self, rows: &[ConstraintRow]) -> Option<ConstraintPivot> {
        // Fix single-variable constraints before KCL, even if the KCL
        // coefficient is larger. Pop the last initial singleton first.
        while let Some(id) = self.singletons_row.pop() {
            if self.active_row[id] && rows[id].0.len() == 1 {
                let (j, v) = rows[id].0[0];
                if self.active_col[j] {
                    return Some((id, j, v));
                }
            }
        }
        while let Some(j) = self.singletons_col.pop() {
            if !self.active_col[j] || self.col_deg[j] != 1 {
                continue;
            }
            for &id in &self.col_rows[j] {
                if let Some(v) = self.entry(rows, id, j) {
                    if v.abs() >= 0.1 * self.row_max[id] {
                        return Some((id, j, v));
                    }
                    break;
                }
            }
        }

        if self.retry {
            // Only a column maximum bounds all elimination multipliers by
            // one. Among equal maxima prefer less fill, then stable IDs.
            let columns = minimum_degrees(&mut self.col_heap, |n, j| {
                self.active_col[j] && self.col_deg[j] == n
            });
            let (_, j, id, v) = columns
                .filter_map(|j| {
                    self.col_rows[j]
                        .iter()
                        .filter_map(|&id| {
                            let v = self.entry(rows, id, j)?;
                            let score = (rows[id].0.len() - 1) * (self.col_deg[j] - 1);
                            Some((score, j, id, v))
                        })
                        .max_by(|a, b| {
                            a.3.abs()
                                .total_cmp(&b.3.abs())
                                .then_with(|| (b.0, b.2).cmp(&(a.0, a.2)))
                        })
                })
                .min_by_key(|&(score, j, id, _)| (score, j, id))?;
            // A weak rate pivot can mix a large current into a small KCL
            // row. A singleton column updates no other row, so keep it.
            // For a shared column, try a rook pivot in the same row.
            // Check tied maxima in column order and avoid dense hubs.
            let peak = self.row_max[id];
            if self.col_deg[j] > 1 && peak.is_finite() && v.abs() < 0.1 * peak {
                if let Some(&(k, a)) = rows[id].0.iter().find(|&&(k, a)| {
                    a.abs() == peak
                        && self.active_col[k]
                        && self.col_deg[k] <= 4 * self.col_deg[j]
                        && self.col_rows[k]
                            .iter()
                            .filter_map(|&r| self.entry(rows, r, k))
                            .all(|w| w.abs() <= peak)
                }) {
                    return Some((id, k, a));
                }
            }
            return Some((id, j, v));
        }

        let row_ids = minimum_degrees(&mut self.row_heap, |n, id| {
            self.active_row[id] && rows[id].0.len() == n
        });
        let columns = minimum_degrees(&mut self.col_heap, |n, j| {
            self.active_col[j] && self.col_deg[j] == n
        });
        let mut best = None;
        let mut consider = |id: usize, j: usize, v: f64| {
            let max = self.row_max[id];
            if v.abs() >= 0.1 * max {
                let score = (rows[id].0.len() - 1) * (self.col_deg[j] - 1);
                let ratio = v.abs() / max;
                if best.is_none_or(|(s, r, c, i, _)| {
                    score
                        .cmp(&s)
                        .then_with(|| ratio.total_cmp(&r).reverse())
                        .then_with(|| (j, id).cmp(&(c, i)))
                        .is_lt()
                }) {
                    best = Some((score, ratio, j, id, v));
                }
            }
        };
        // Every entry of a live row belongs to a live column. In the
        // opposite direction, always check the stale incidence lists.
        for id in row_ids {
            for &(j, v) in &rows[id].0 {
                consider(id, j, v);
            }
        }
        for j in columns {
            for &id in &self.col_rows[j] {
                if let Some(v) = self.entry(rows, id, j) {
                    consider(id, j, v);
                }
            }
        }
        if let Some((_, _, j, id, v)) = best {
            return Some((id, j, v));
        }

        // A finite nonempty row always offers its maximum. Keep the
        // exhaustive fallback so invalid pivots still reach pivot().
        let entries = rows
            .iter()
            .enumerate()
            .filter(|(id, _)| self.active_row[*id])
            .flat_map(|(id, (row, _, _))| row.iter().map(move |&(j, v)| (id, j, v)));
        for threshold in [0.1, 1e-6] {
            if let Some(p) = entries
                .clone()
                .find(|&(id, _, v)| v.abs() >= threshold * self.row_max[id])
            {
                return Some(p);
            }
        }
        entries.max_by(|a, b| a.2.abs().total_cmp(&b.2.abs()))
    }

    fn eliminate(&mut self, rows: &mut [ConstraintRow]) -> Result<Vec<ConstraintPivot>> {
        let mut pivots = Vec::new();
        let mut scratch = Vec::new();
        let mut seen_stamp = vec![0_u32; rows.len()];
        let mut stamp = 0_u32;
        while let Some((pivot_id, j, d)) = self.select(rows) {
            pivot(d)?;
            self.active_col[j] = false;
            let (r, b, floor) = std::mem::take(&mut rows[pivot_id]);
            self.deactivate_row(pivot_id, &r);
            if stamp == u32::MAX {
                seen_stamp.fill(0);
                stamp = 0;
            }
            stamp += 1;
            for id in std::mem::take(&mut self.col_rows[j]) {
                if seen_stamp[id] == stamp {
                    continue;
                }
                seen_stamp[id] = stamp;
                let Some(v) = self.entry(rows, id, j) else {
                    continue;
                };
                self.col_deg[j] -= 1;
                let (other, rhs, _) = &mut rows[id];
                let m = v / d;
                *rhs -= m * b;
                scratch.clear();
                let mut tail = other.iter().copied().filter(|&(k, _)| k != j).peekable();
                for &(k, a) in &r {
                    if k == j {
                        continue;
                    }
                    while let Some(entry) = tail.next_if(|&(c, _)| c < k) {
                        scratch.push(entry);
                    }
                    let previous = tail.next_if(|&(c, _)| c == k);
                    let old = previous.map_or(0., |(_, v)| v);
                    let z = old - m * a;
                    if z.abs() <= 2. * ROUND_OFF * old.abs() {
                        if previous.is_some() {
                            self.col_deg[k] -= 1;
                            self.update_column(k);
                        }
                    } else {
                        scratch.push((k, z));
                        if previous.is_none() {
                            self.col_deg[k] += 1;
                            self.col_rows[k].push(id);
                            self.update_column(k);
                        }
                    }
                }
                scratch.extend(tail);
                std::mem::swap(other, &mut scratch);
                // Alternating hub and leaf updates can otherwise leave a
                // hub-sized allocation attached to every tiny pivot row.
                if other.capacity() > 4 * other.len().max(16) {
                    other.shrink_to_fit();
                }
                self.update_row(id, other);
            }
            debug_assert_eq!(self.col_deg[j], 0);
            rows[pivot_id] = (r, b, floor);
            pivots.push((pivot_id, j, d));
        }
        Ok(pivots)
    }
}

fn eliminate_markowitz(
    rows: Vec<ConstraintRow>,
    col_rows: Vec<Vec<usize>>,
    required: std::ops::Range<usize>,
    retry: bool,
) -> Result<Vec<f64>> {
    markowitz_solution(rows, col_rows, retry)?.unique(required)
}

struct ConstraintSolution {
    x: Vec<f64>,
    free: Vec<Vec<(usize, f64)>>,
}

impl ConstraintSolution {
    fn unique(self, required: std::ops::Range<usize>) -> Result<Vec<f64>> {
        if self.free[required].iter().any(|f| !f.is_empty()) {
            return Err(error("underdetermined jump state"));
        }
        Ok(self.x)
    }
}

// Column k of the returned matrix is the null vector with free coordinate
// k set to one. Pivot columns are empty. Check each direction against the
// original rows before using it as an impulse in the jump linearization.
pub(crate) fn jump_nullspace(p: &Matrix) -> Result<Matrix> {
    let equations = p
        .rows()
        .map(|row| (row.iter().copied().collect(), 0., 0.))
        .collect();
    let (rows, col_rows) = compact_constraints(equations, p.dim());
    let free = markowitz_solution(rows, col_rows, false)?.free;
    if free.iter().all(Vec::is_empty) {
        return Err(error("no free jump rates"));
    }
    for row in p.rows() {
        if free_coefficients(row, &free)
            .values()
            .any(|&(sum, scale)| !scale.is_finite() || sum.abs() > MARKOWITZ_ROW_TOL * scale)
        {
            return Err(error("unresolved jump nullspace"));
        }
    }
    Ok(Matrix {
        rows: free,
        flat: None,
    })
}

// Coefficients and absolute scales of the free variables in a row.
fn free_coefficients(
    row: &[(usize, f64)],
    free: &[Vec<(usize, f64)>],
) -> BTreeMap<usize, (f64, f64)> {
    let mut coefficients = BTreeMap::new();
    for &(k, v) in row {
        for &(gauge, weight) in &free[k] {
            let (sum, scale) = coefficients.entry(gauge).or_insert((0., 0.));
            *sum += v * weight;
            *scale += (v * weight).abs();
        }
    }
    coefficients
}

fn markowitz_solution(
    mut rows: Vec<ConstraintRow>,
    col_rows: Vec<Vec<usize>>,
    retry: bool,
) -> Result<ConstraintSolution> {
    let columns = col_rows.len();
    // A state coefficient can be smaller than the cancellation threshold
    // in every equation that contains it (e.g. unit state, 2^50 slope).
    // Change units for those columns before measuring row rank. Powers of
    // two preserve the low bits that distinguish nearly equal slopes.
    let mut divisors = vec![0_f64; columns];
    for (row, _, _) in &rows {
        let peak = row.iter().map(|&(_, v)| v.abs()).fold(0., f64::max);
        for &(j, v) in row {
            divisors[j] = divisors[j].max(v.abs() / peak);
        }
    }
    for d in &mut divisors {
        *d = if *d <= MARKOWITZ_ROW_TOL {
            row_divisor(*d)
        } else {
            1.
        };
    }
    let scaled = divisors.iter().any(|&d| d != 1.);
    if scaled {
        for (row, _, _) in &mut rows {
            for (j, v) in row {
                *v /= divisors[*j];
            }
        }
    }
    let mut state = Markowitz::new(&rows, col_rows);
    // Both passes peel initial singleton rows, but only the first pass
    // gives priority to new singletons produced by elimination.
    state.retry = retry;
    let mut pivots = state.eliminate(&mut rows)?;
    let mut free = vec![Vec::new(); columns];
    for (k, &active) in state.active_col.iter().enumerate() {
        if active {
            free[k].push((k, 1.));
        }
    }
    drop(state);
    // Back-substitute and verify in the original units.
    if scaled {
        for (id, j, pivot) in &mut pivots {
            *pivot *= divisors[*j];
            for (k, v) in &mut rows[*id].0 {
                *v *= divisors[*k];
            }
        }
    }
    constraint_back_substitution(&rows, &pivots, free)
}

fn constraint_back_substitution(
    rows: &[ConstraintRow],
    pivots: &[ConstraintPivot],
    mut free: Vec<Vec<(usize, f64)>>,
) -> Result<ConstraintSolution> {
    let mut x = vec![0.; free.len()];
    // Track the coefficient of each free variable. A state may depend on
    // several slopes whose free parts cancel (e.g. the shared flux rate
    // of perfectly coupled windings), even though neither slope is unique.
    for &(id, j, d) in pivots.iter().rev() {
        let (r, b, _) = &rows[id];
        // A Markowitz pivot may be anywhere in its sorted row.
        let tail = r.iter().filter(|&&(k, _)| k != j);
        if tail.clone().any(|&(k, _)| !free[k].is_empty()) {
            // The pivot has no free coefficients yet.
            for (gauge, (sum, scale)) in free_coefficients(r, &free) {
                if !scale.is_finite() {
                    return Err(error("non-finite constraint coefficient"));
                }
                if sum.abs() > ROUND_OFF * scale {
                    free[j].push((gauge, -sum / d));
                }
            }
        }
        x[j] = (b - tail.map(|&(k, v)| x[k] * v).sum::<f64>()) / d;
    }
    Ok(ConstraintSolution { x, free })
}

#[cfg(test)]
mod jump_tests;

#[cfg(test)]
#[path = "linear_worker_tests.rs"]
mod worker_tests;

#[cfg(test)]
mod markowitz_jump_tests {
    use super::*;

    // Two charge constraints set voltages near 1 V and 1 nV. Eliminating
    // their shared rate first mixes a 1 mA current into a 1 pA KCL row.
    fn gate_jump(n: usize, verify: bool, charge: f64) -> Result<[f64; 3]> {
        let mut equations = vec![
            (
                BTreeMap::from([(0, 1e-15), (1, -1e-15)]),
                9.99999999e-16,
                0.,
            ),
            (BTreeMap::from([(0, 1e-15), (1, 1e-15)]), charge, 0.),
            (BTreeMap::from([(0, 1e-3), (n, 1e-15)]), 1e-3, 0.),
            (BTreeMap::from([(1, 1e-3), (n, 5e-16)]), 1e-12, 0.),
        ];
        equations.extend((2..n).map(|i| (BTreeMap::from([(i, 1.)]), 0., 0.)));
        let x = jump_state_and_rates(
            equations,
            n,
            verify,
            &[2, 3],
            1e-20,
            1e-6,
            JumpSolve::Strict,
        )?;
        Ok([x[0], x[1], x[n]])
    }

    #[test]
    fn state_first_retry_rejects_floating_rc_common_mode() {
        // Both C and G annihilate [1, 1, 1]. The zero state has zero
        // residual, even if cancellation produces a spurious third pivot.
        assert_floating_rc_rejected([[11., -2., -9.], [-2., 2., 0.], [-9., 0., 9.]]);
    }

    #[test]
    fn state_first_retry_rejects_floating_rc_after_diagonal_cancellation() {
        // Removing A from A+1 leaves a unit diagonal within the stamp
        // error bound. Dropping it makes the -1 look like a singleton.
        for exponent in 46..=50 {
            let a = 2_f64.powi(exponent);
            assert_floating_rc_rejected([[a, -a, 0.], [-a, a + 1., -1.], [0., -1., 1.]]);
        }
    }

    fn assert_floating_rc_rejected(c: [[f64; 3]; 3]) {
        let g = [[1., 0., -1.], [0., 1., -1.], [-1., -1., 2.]];
        let mut rows = Vec::new();
        for (charge, conductance) in c.into_iter().zip(g) {
            let charge = charge.map(|v| v * 2_f64.powi(-50));
            let kcl = conductance.into_iter().chain(charge);
            rows.push((charge.into_iter().enumerate().collect(), 0., 0.));
            rows.push((kcl.enumerate().collect(), 0., 0.));
        }
        for verify in [false, true] {
            let err = jump_state_and_rates(
                rows.clone(),
                3,
                verify,
                &[1, 3, 5],
                1e-12,
                1e-6,
                JumpSolve::Strict,
            )
            .unwrap_err();
            assert!(
                err.to_string().contains("underdetermined jump state"),
                "{err}"
            );
        }
    }

    #[test]
    fn small_jump_refinement_recovers_the_weak_row_and_rejects_conflicts() -> Result<()> {
        // The first two constraints mix a unit state with two 10 fA
        // currents. Subtracting the large terms loses the current sum.
        let mut rows = vec![
            (BTreeMap::from([(0, 0.1), (2, 0.1)]), 0.100000000000001, 0.),
            (BTreeMap::from([(1, 0.1), (2, 1e-12)]), 1.001e-12, 0.),
            (BTreeMap::from([(0, 1.), (1, 1.)]), 2e-14, 0.),
        ];
        let solve = |rows| jump_state_and_rates(rows, 3, true, &[], 0., 0., JumpSolve::Strict);
        let x = solve(rows.clone())?;
        assert!((x[0] + x[1] - 2e-14).abs() < 1e-24);
        assert_eq!(x[2], 1.);
        rows.push((rows[2].0.clone(), 3e-14, 0.));
        assert!(solve(rows).is_err());
        Ok(())
    }

    #[test]
    fn small_kcl_matches_ordered_jump_before_and_after_verification() -> Result<()> {
        let charge = 1.000000001e-15;
        let reference = gate_jump(32, true, charge)?;
        assert!((1e-3 * reference[1] + 5e-16 * reference[2] - 1e-12).abs() < 2e-22);
        // Cross the sparse cutoff, then the limit for the ordered fallback.
        for n in [33, 65] {
            for verify in [false, true] {
                assert_eq!(gate_jump(n, verify, charge)?, reference);
            }
        }
        Ok(())
    }

    #[test]
    fn retry_keeps_separate_rate_columns_for_grounded_capacitors() -> Result<()> {
        let n = 2;
        let equations = vec![
            (BTreeMap::from([(0, 1e-15)]), 1e-15, 0.),
            (BTreeMap::from([(1, 1e-15)]), 1e-24, 0.),
            (
                BTreeMap::from([(0, 1e-3), (1, 2e-3), (n, 1e-15)]),
                1e-3 + 2e-12,
                0.,
            ),
            (BTreeMap::from([(1, 1e-3), (n + 1, 1e-15)]), 1e-12, 0.),
        ];
        let (mut rows, col_rows) = compact_constraints(equations, 2 * n);
        let mut state = Markowitz::new(&rows, col_rows);
        state.retry = true;
        // Start after the initial singleton pass. Charge rows that become
        // singletons during a retry compete with the two rate columns.
        state.singletons_row.clear();
        let pivots = state.eliminate(&mut rows)?;
        let x = constraint_back_substitution(&rows, &pivots, vec![vec![]; 2 * n])?.unique(0..n)?;
        // The resistor alone should carry 1 pA. A spurious capacitor
        // current can mask most of its error in the full KCL residual.
        let imbalance = 1e-3_f64.mul_add(x[1], -1e-12);
        let residual = imbalance + 1e-15 * x[n + 1];
        assert!(imbalance.abs() < 1e-27, "resistor imbalance {imbalance:e}");
        assert!(residual.abs() < 1e-27, "small KCL residual {residual:e}");
        Ok(())
    }

    #[test]
    fn retry_tries_both_tied_conductances() {
        // The rate column has the lowest fill score. Only the negative
        // conductance in its pivot row is also a column maximum.
        let pivot = |a, active| {
            let equations = vec![
                (BTreeMap::from([(0, 1.), (1, a), (2, 1e-12)]), 0., 0.),
                (BTreeMap::from([(0, 2.), (1, -0.5), (2, 5e-13)]), 0., 0.),
                (BTreeMap::from([(0, 1.), (1, 0.5)]), 0., 0.),
            ];
            let (rows, col_rows) = compact_constraints(equations, 3);
            let mut state = Markowitz::new(&rows, col_rows);
            state.retry = true;
            state.active_col[1] = active;
            state.select(&rows)
        };
        assert_eq!(pivot(-1., true), Some((0, 1, -1.)));
        assert_eq!(pivot(-1., false), Some((0, 2, 1e-12)));
        assert_eq!(pivot(f64::NEG_INFINITY, true), Some((0, 2, 1e-12)));
    }

    #[test]
    fn sparse_retry_rejects_conflicting_gate_charge() {
        assert_eq!(
            gate_jump(65, true, 1.1e-15).unwrap_err(),
            error("incompatible charge and algebraic constraints")
        );
    }

    #[test]
    fn switch_jump_with_tight_kcl_preserves_static_mos_chain() -> Result<()> {
        use crate::{parse_netlist, Config, Method, Simulator};
        use std::fmt::Write;

        // 58 stages put even the state block beyond the ordered fallback.
        // Tight ABSTOL exposes cancellation otherwise masked by the KCL floor.
        let mut deck = String::from(
            "* Switch jump alongside a static MOS chain
             .options abstol=1e-20
             .model nn nmos level=1 vto=0.4 kp=100u cgso=1e-10 cgdo=1e-10
             .model pp pmos level=1 vto=-0.4 kp=100u cgso=1e-10 cgdo=1e-10
             VDD vdd 0 1.2\nVI n0 0 0\n",
        );
        for i in 0..58 {
            let j = i + 1;
            writeln!(deck, "MP{i} n{j} n{i} vdd vdd pp w=2u l=0.2u").unwrap();
            writeln!(deck, "MN{i} n{j} n{i} 0 0 nn w=1u l=0.2u").unwrap();
        }
        deck.push_str(
            ".model sw sw vt=0.5 vh=0 ron=100 roff=1e6
             VE e 0 pulse(1 0 2n 10p 10p 20n 50n)
             SF vdd f e 0 sw\nRF f 0 10k",
        );
        let circuit = parse_netlist(&deck)?;
        assert_eq!(circuit.current_tolerance(), 1e-20);
        let f = circuit.node("f").unwrap();
        let out = circuit.node("n58").unwrap();
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::SpiceTrap,
                initial_step: 5e-13,
                max_step: 50e-12,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.clone(), config, vec![], true)?;
            let initial = sim.voltage(out);
            let mut trace = Vec::new();
            while sim.time < 5e-9 {
                let (step, _) = sim.step(5e-9)?;
                sim.recycle_step(step);
                trace.push(sim.time.to_bits());
                trace.extend(sim.x.iter().map(|v| v.to_bits()));
            }
            assert!((sim.voltage(out) - initial).abs() < 1e-9);
            assert!((sim.voltage(f) - 1.2 / 101.).abs() < 1e-15);
            Ok((sim.trajectory_digest().unwrap(), trace))
        };
        let reference = run(1)?;
        assert_eq!(run(4)?, reference);
        assert_eq!(run(8)?, reference);
        Ok(())
    }
}

#[cfg(test)]
mod precision_tests {
    use super::*;
    use crate::sparse_lu::{max_abs, same_stamp};
    use crate::{CircuitBuilder, Config, Method, Mos1, MosType, Simulator, Source, GROUND};
    use PrecisionPolicy::{Fp64, MixedPx};
    use PxDecision::{FallbackFp64, GmresIr, Ir};

    #[test]
    fn default_csc_matches_existing_lu_and_only_mixed_logs_rhs_decisions() -> Result<()> {
        assert_eq!(PrecisionPolicy::default(), Fp64);
        let (p, a) = CscPattern::try_from_triplets::<true>(
            2,
            &[(0, 0, 3.1), (0, 1, 0.47), (1, 0, -2.), (1, 1, 1.3)],
        )?;
        let mut baseline =
            LinearLu::factor_csc_with_ordering_policy(&p, &a, 1, OrderingPolicy::default())?;
        let mut solver = SparseLinearSolver::factor_csc(&p, &a, 1, PrecisionPolicy::default())?;
        let b = [-2.5, 3.7];
        assert!(same_stamp(&solver.solve(&b)?, &baseline.solve(&b)?));
        assert!(same_stamp(
            &solver.solve_transpose(&b)?,
            &baseline.solve_transpose(&b)?
        ));
        assert!(solver.decision_log().is_empty());
        assert_eq!(solver.last_px_report(), None);

        let b: Vec<_> = (0..14).map(|i| 2_f64.powi(980 - 150 * i)).collect();
        let mut a = Matrix::new(b.len());
        for i in 0..b.len() {
            a.add(i, i, 1.);
        }
        let mut px = SparseLinearSolver::factor(&a, 1, MixedPx)?;
        let unit = vec![1.; b.len()];
        assert_eq!(px.solve(&unit)?, unit);
        assert!(px.solve_transpose(&[]).is_err());
        assert_eq!(px.solve_transpose(&b)?, b);
        assert!(px.solve(&vec![f64::NAN; b.len()]).is_err());
        assert_eq!(px.solve_transpose(&unit)?, unit);
        let expected = [Ir, FallbackFp64(PxFallback::ResidualGate), Ir];
        assert_eq!(px.decision_log(), expected);
        assert_eq!(px.take_decision_log(), expected);
        assert!(px.decision_log().is_empty());
        Ok(())
    }

    #[test]
    fn mixed_px_nonlinear_mna_sequence_certifies_forward_and_adjoint() -> Result<()> {
        // A switching CMOS inverter drives a diode and a distributed RC load.
        // The supply feed and the feedback path span seven conductance decades.
        let mut builder = CircuitBuilder::new();
        let rail = builder.node("rail");
        let vdd = builder.node("vdd");
        let gate = builder.node("in");
        let out = builder.node("out");
        builder.voltage(rail, GROUND, Source::Dc(1.1));
        builder.voltage(
            gate,
            GROUND,
            Source::Pwl(vec![(0., 0.1), (6e-10, 1.), (1.2e-9, 0.1)]),
        );
        builder.resistor(rail, vdd, 1.);
        builder.mos1(Mos1::new(MosType::Pmos, out, gate, vdd, vdd));
        builder.mos1(Mos1::new(MosType::Nmos, out, gate, GROUND, GROUND));
        let mut tap = out;
        for i in 0..32 {
            let node = builder.node(&format!("tap{i}"));
            builder.resistor(tap, node, 2e3 * (1 + i % 4) as f64);
            builder.capacitor(node, GROUND, 1e-14);
            if i == 0 {
                builder.diode(node, GROUND, 1e-14, 0.026);
            }
            tap = node;
        }
        builder.resistor(tap, out, 1e7);
        let config = Config {
            backend: Backend::Sparse,
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: 2.5e-11,
            max_step: 2.5e-11,
            ..Config::default()
        };
        let mut sim = Simulator::new(builder.build()?, config, vec![], true)?;
        let mut trace = PxDecisionLog::new();
        let mut worst_error = [0_f64; 2];
        let mut worst_relative = [0_f64; 2];
        let mut gain = (f64::INFINITY, f64::NEG_INFINITY);
        for _ in 0..48 {
            let (step, _) = sim.step(1.3e-9)?;
            // First backward Euler Newton correction from the preceding
            // accepted state. At this predictor the charge difference is zero.
            let (mut a, c) = sim.circuit.transient_jacobians(step.end, &step.first)?;
            let gm = a.get(out.0, gate.0);
            gain = (gain.0.min(gm), gain.1.max(gm));
            let ratio = (a.get(rail.0, vdd.0) / a.get(tap.0, out.0)).abs();
            assert!(ratio.is_finite() && ratio >= 1e6);
            a.add_scaled(&c, 1. / (step.end - step.start));
            let mut rhs = sim.circuit.flow(step.end, &step.first)?;
            for v in &mut rhs {
                *v = -*v;
            }
            let mut selector = vec![0.; a.dim()];
            selector[tap.0] = 1.;
            let at = a.transpose()?;
            let mut baseline = LinearLu::factor(&a, &Backend::Sparse, 1)?;
            let mut fp64 = SparseLinearSolver::factor(&a, 1, PrecisionPolicy::default())?;
            let mut px = SparseLinearSolver::factor(&a, 1, MixedPx)?;
            let mut replay = SparseLinearSolver::factor(&a, 8, MixedPx)?;
            for (i, (op, b)) in [(&a, &rhs), (&at, &selector)].into_iter().enumerate() {
                let (reference, direct, x, repeated) = if i == 0 {
                    (
                        baseline.solve(b)?,
                        fp64.solve(b)?,
                        px.solve(b)?,
                        replay.solve(b)?,
                    )
                } else {
                    (
                        baseline.solve_transpose(b)?,
                        fp64.solve_transpose(b)?,
                        px.solve_transpose(b)?,
                        replay.solve_transpose(b)?,
                    )
                };
                assert!(same_stamp(&reference, &direct));
                assert!(same_stamp(&x, &repeated));
                let report = px.last_px_report().unwrap();
                assert_eq!(report, replay.last_px_report().unwrap());
                assert_eq!(px.decision_log()[i], report.decision);
                let omega = op.backward_error(&x, b);
                let delta = max_abs(0., x.iter().zip(&direct).map(|(x, y)| x - y));
                let relative = delta / max_abs(0., direct.into_iter());
                worst_error[i] = worst_error[i].max(omega).max(report.omega);
                worst_relative[i] = worst_relative[i].max(relative);
                assert!(
                    omega <= 1e-12 && report.omega <= 1e-12 && relative <= 1e-12,
                    "t={} transpose={} {report:?} omega={omega:e} relative={relative:e}",
                    step.end,
                    i == 1
                );
            }
            assert!(fp64.decision_log().is_empty());
            assert_eq!(px.decision_log(), replay.decision_log());
            trace.extend(px.take_decision_log());
        }
        assert!(gain.1 - gain.0 > 1e-5);
        let (steps, tail) = trace.as_chunks::<2>();
        assert!(tail.is_empty());
        assert_eq!(steps.len(), 48);
        assert!(trace.iter().all(|d| matches!(d, Ir | GmresIr)));
        for i in 0..2 {
            let count = |decision| steps.iter().filter(|pair| pair[i] == decision).count();
            eprintln!(
                "MNA transpose={} IR={} GMRES-IR={} steps=48 max omega={:e} max relative={:e}",
                i == 1,
                count(Ir),
                count(GmresIr),
                worst_error[i],
                worst_relative[i]
            );
        }
        Ok(())
    }
}

#[cfg(test)]
mod ordering_tests {
    use super::*;
    use OrderingPolicy::*;

    #[test]
    fn forced_nd_solves_unsorted_asymmetric_csc() -> Result<()> {
        let a = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![1, 0, 1, 0],
        };
        let v = [4., 1., 1., 3.];
        let factor = |w| LinearLu::factor_csc_with_ordering_policy(&a, &v, w, NestedDissection);
        assert!(factor(0).is_err());
        let mut lu = factor(1)?;
        assert_eq!(lu.ordering_selection().chosen, NestedDissection);
        assert!(lu.solve(&[1.]).is_err());
        assert!(lu.solve_transpose(&[f64::NAN, 1.]).is_err());
        for x in [lu.solve(&[5., -2.])?, lu.solve_transpose(&[7., -1.])?] {
            assert!((x[0] + 1.).abs() < 1e-13 && (x[1] - 2.).abs() < 1e-13);
        }
        Ok(())
    }

    #[test]
    fn auto_pex_mesh_numeric_fill_and_worker_bits() -> Result<()> {
        for (w, layers, percent) in [(64, 1, 20), (14, 14, 40)] {
            let plane = w * w;
            let n = plane * layers;
            let mut m = Matrix::new(n);
            for j in 0..n {
                let (x, y, below) = (j % w, j / w % w, j >= plane);
                m.add(j, j, 0.5);
                // In-plane tracks, fringe coupling and the five nearest traces below.
                for (present, stride, g) in [
                    (x > 0, 1, 1.),
                    (y > 0, w, 0.25),
                    (y > 0 && x > 0, w + 1, 0.0625),
                    (y > 0 && x + 1 < w, w - 1, 0.0625),
                    (layers == 1 && y > 1, 2 * w, 0.03125),
                    (below, plane, 0.25),
                    (below && x > 0, plane + 1, 0.0625),
                    (below && x + 1 < w, plane - 1, 0.0625),
                    (below && y > 0, plane + w, 0.0625),
                    (below && y + 1 < w, plane - w, 0.0625),
                ] {
                    if present {
                        let i = j - stride;
                        m.add(j, j, g);
                        m.add(i, i, g);
                        m.add(i, j, -g);
                        m.add(j, i, -g);
                    }
                }
            }
            let a = CscPattern::from_matrix(&m)?.pattern;
            let v = Csc::from(&m).values;
            let exact: Vec<_> = (0..n).map(|i| (i % 37) as f64 / 32. - 0.5).collect();
            let b = m.product(&exact);
            let factor = |w, p| LinearLu::factor_csc_with_ordering_policy(&a, &v, w, p);
            let nnz = |s: LuStats| s.nnz_l + s.nnz_u;
            let mut amd = factor(1, AmdDefault)?;
            assert_eq!(amd.ordering_selection().chosen, AmdDefault);
            let baseline = nnz(amd.stats());
            let reference = amd.solve(&b)?;
            assert!((0..n).all(|i| (reference[i] - exact[i]).abs() < 1e-13));
            let run = |workers| -> Result<_> {
                let mut lu = factor(workers, AutoPex)?;
                let choice = lu.ordering_selection();
                let actual = nnz(lu.stats());
                assert_eq!(choice.chosen, NestedDissection);
                assert_eq!(choice.amd_nnz, Some(baseline - n));
                assert_eq!(choice.nd_nnz, Some(actual - n));
                assert!(100 * actual <= (100 - percent) * baseline);
                let mut x = lu.solve(&b)?;
                let errors = x.iter().zip(&reference).map(|(x, y)| (x - y).abs());
                let error = errors.fold(0., f64::max);
                eprintln!("{n} rows {workers}T {baseline} -> {actual}, max error {error:e}");
                assert!(error < 1e-13);
                lu.backend.pack(&mut x);
                let bits = x.into_iter().map(f64::to_bits).collect::<Vec<_>>();
                Ok((choice.fill_reduction.to_bits(), lu.stats(), bits))
            };
            let serial = run(1)?;
            assert_eq!(serial, run(4)?);
            assert_eq!(serial, run(8)?);
        }
        Ok(())
    }
}

#[cfg(test)]
#[test]
fn reduced_clones_share_cold_schedule_and_rail_segments() -> Result<()> {
    let n = 2051;
    let mut a = Matrix::new(n);
    for i in 0..n {
        a.add(i, i, 2.);
        if i != 0 {
            a.add(0, i, -0.125);
        }
    }
    a.freeze();
    let values = Csc::from(&a).values;
    let plan = ReducedPlan::analyze(&a)?;
    assert_eq!(plan.slots.residual_segments.len(), 9);
    let clone = plan.clone();
    assert!(Arc::ptr_eq(&plan.slots, &clone.slots));
    assert!(Arc::ptr_eq(&plan.schedule, &clone.schedule));
    assert!(plan.schedule.get().is_none());
    let run = |p: &ReducedPlan, threads| -> Result<_> {
        let mut f = p.factorization(&a, threads)?;
        let lu = f.sparse_numeric().unwrap();
        lu.factor_csc(&values)?;
        let x = lu.solve_csc(&a, &values, &vec![0.3; n], threads)?;
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    std::thread::scope(|scope| {
        let other = scope.spawn(|| run(&clone, 4));
        assert_eq!(run(&plan, 1)?, other.join().unwrap()?);
        Ok(())
    })
}

#[cfg(test)]
mod backward_error_tests {
    use super::*;

    #[test]
    fn two_prod_err_matches_fma_bits_across_all_exponent_pairs() {
        let check = |a: f64, x: f64| {
            let p = a * x;
            assert_eq!(
                two_prod_err(a, x, p).to_bits(),
                a.mul_add(x, -p).to_bits(),
                "a={a:e}, x={x:e}, p={p:e}"
            );
        };
        // Sweep every pair of binary64 exponent fields with deterministic
        // signs and significands, including products that round to 0 or inf.
        let mut seed = 0x7d13_0426_85cf_213b_u64;
        let mut operand = |exp: u64| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            f64::from_bits((seed & !(0x7ff << 52)) | (exp << 52))
        };
        for ea in 0..=0x7ff {
            for ex in 0..=0x7ff {
                check(operand(ea), operand(ex));
            }
        }

        let mut edges = vec![0., f64::from_bits(1), f64::MAX, f64::INFINITY, f64::NAN];
        for e in [
            -1022, -969, -968, -480, -459, 0, 459, 460, 480, 994, 995, 1023,
        ] {
            let v = 2_f64.powi(e);
            let tie = v + v * 2_f64.powi(-26);
            for center in [v, tie] {
                edges.extend([center.next_down(), center, center.next_up()]);
            }
        }
        for &a in &edges {
            for &x in &edges {
                for a in [a, -a] {
                    for x in [x, -x] {
                        check(a, x);
                    }
                }
            }
        }
    }

    #[test]
    fn packed_residual_and_trial_match_full_measurement_bits() {
        // Include empty rows, both sides of the short-row cutoff, and
        // coefficients unrelated to the stored values of the matrix.
        let n = 2 * DENSE_MAX + 1;
        let mut a = Matrix::new(n);
        let mut weights = Vec::new();
        let x: Vec<_> = (0..n).map(|j| 0.13 * j as f64 - 2.7).collect();
        for i in 0..n {
            for j in 0..i {
                a.add(i, j, 1.);
                weights.push(((i + 13 * j) % 17) as f64 * 0.1 - 0.7);
            }
        }
        let tau = 256. * f64::EPSILON;
        for frozen in [false, true] {
            if frozen {
                a.freeze();
            }
            for factor in [f64::MIN_POSITIVE, ETA_FLOOR, 1., 1e300, f64::MAX] {
                let values: Vec<_> = weights.iter().map(|w| w * factor).collect();
                for perturbation in [0., tau, 4. * tau] {
                    let mut b = vec![0.; n];
                    let mut coefficients = values.iter();
                    for (i, row) in a.rows().enumerate() {
                        for (&(j, _), &weight) in row.iter().zip(&mut coefficients) {
                            let term = weight * x[j];
                            b[i] += term + perturbation * term.abs();
                        }
                    }
                    let mut expected = vec![0.; n];
                    let check = a.residual_check(&x, &b, Some(&mut expected), |k, _| values[k], 1);
                    let mut r = vec![f64::NAN; n];
                    let eta = a.compensated_residual_values(&values, &x, &b, &mut r);
                    assert_eq!(eta.to_bits(), check.eta.to_bits());
                    for (actual, expected) in r.iter().zip(expected) {
                        assert_eq!(actual.to_bits(), expected.to_bits());
                    }
                    assert_eq!(a.compensated_error_exceeds(&values, &x, &b, tau), eta > tau);
                }
            }
        }
    }

    #[test]
    fn packed_long_rows_cannot_hide_a_compensated_failure() {
        let mut a = Matrix::new(4097);
        for i in 0..2 {
            a.add(i, 0, 1.);
            for j in 1..a.dim() {
                a.add(i, j, 2_f64.powi(-54));
            }
        }
        for i in 2..a.dim() {
            a.add(i, i, 1.);
        }
        let values: Vec<_> = a.rows().flatten().map(|&(_, v)| v).collect();
        let x = vec![1.; a.dim()];
        let mut b = vec![1.; a.dim()];
        let tau = 256. * f64::EPSILON;
        // The ordinary dot products both round to one. Only the first
        // row fails that screen, but only the second fails with compensation.
        assert_eq!(a.backward_error(&x, &b), 0.);
        let mut residual = vec![0.; a.dim()];
        assert!(a.compensated_residual(&x, &b, &mut residual) > tau);
        assert_eq!(residual[1], -2_f64.powi(-42));
        b[0] += 2_f64.powi(-42);
        assert!(a.backward_error_exceeds(&values, &x, &b, tau));
    }

    #[test]
    fn combined_residual_preserves_whole_block_decisions_and_every_row_bit() {
        let n = 6132;
        let mut a = Matrix::new(n);
        let tiny = f64::EPSILON / 4.;
        let tau = 256. * f64::EPSILON;
        for i in [0, n - 1] {
            for j in 0..3 {
                a.add(i, j, 1.);
            }
        }
        for i in 1..n - 1 {
            a.add(i, i, 1.);
        }
        a.freeze();
        let mut values = vec![1.; n + 4];
        for i in [0, n + 1] {
            values[i..i + 3].copy_from_slice(&[1., tiny, -1.]);
        }
        let x = vec![1.; n];
        let mut b = x.clone();
        let mut reference = vec![0.; n];
        // The first row can fail the compensated test alone. The very
        // last row can fail the ordinary screen alone. Neither mandates
        // a correction by itself, but together they do.
        for first in [0., -2. * tau] {
            for last in [0., 2. * tau + tiny] {
                b[0] = first;
                b[n - 1] = last;
                let exceeds = a.backward_error_exceeds(&values, &x, &b, tau);
                assert_eq!(exceeds, first != 0. && last != 0.);
                let eta = a.compensated_residual_values(&values, &x, &b, &mut reference);
                for workers in [1, 4, 8, 20] {
                    let mut r = vec![f64::NAN; n];
                    let (failed, measured) =
                        a.interior_residual(&values, &x, &b, &mut r, Some(tau), workers);
                    assert_eq!(failed && measured > tau, exceeds);
                    assert_eq!(measured.to_bits(), eta.to_bits());
                    assert!(r
                        .iter()
                        .zip(&reference)
                        .all(|(a, b)| a.to_bits() == b.to_bits()));
                    assert_eq!(
                        a.interior_screen_failed::<true>(&values, &x, &b, tau, workers),
                        eta > tau
                    );
                }
            }
        }
    }

    #[test]
    fn packed_short_row_failure_rechecks_earlier_rows_with_compensation() {
        let mut a = Matrix::new(3);
        for i in 0..2 {
            for j in 0..3 {
                a.add(i, j, 1.);
            }
        }
        // Both dot products lose the middle term. Row 0 only passes
        // the plain test and row 1 only passes the compensated test.
        let tiny = f64::EPSILON / 4.;
        let values = [1., tiny, -1., 1., tiny, -1.];
        let tau = 256. * f64::EPSILON;
        let b = [-2. * tau, 2. * tau + tiny, 0.];
        for frozen in [false, true] {
            if frozen {
                a.freeze();
            }
            assert!(a.backward_error_exceeds(&values, &[1.; 3], &b, tau));
        }
    }

    #[test]
    fn packed_retry_recovers_product_roundoff_and_checks_later_rows() {
        let mut a = Matrix::new(3);
        a.add(0, 0, 7.);
        for j in 0..3 {
            a.add(1, j, 8.);
        }
        a.add(2, 2, 9.);
        // The middle dot product is exactly (1+e)(1-e) - 1 + e² = 0.
        // Its rounded first product loses the bit needed for cancellation.
        let e = f64::EPSILON;
        let values = [2., 1. + e, -1., e * e, 1.];
        let x = [1. - e, 1., 1.];
        for frozen in [false, true] {
            if frozen {
                a.freeze();
            }
            let mut b = [2. * x[0], 0., 1.];
            assert!(a.backward_error_values(&values, &x, &b) > 0.);
            assert_eq!(
                a.compensated_residual_values(&values, &x, &b, &mut [0.; 3]),
                0.
            );
            assert!(!a.backward_error_exceeds(&values, &x, &b, 0.));
            b[2] = 1_f64.next_up();
            assert!(a.backward_error_exceeds(&values, &x, &b, 0.));
        }
    }

    #[test]
    fn packed_retry_uses_the_quotient_for_extreme_limits() {
        let mut a = Matrix::new(3);
        for j in 0..3 {
            a.add(0, j, 1.);
        }
        a.freeze();
        let exceeds = |v: [f64; 3], tau| a.backward_error_exceeds(&v, &[1.; 3], &[0.; 3], tau);
        let tiny = f64::from_bits(1);
        assert!(!exceeds([tiny, 0., 0.], 0.));
        // The scale rounds to two. Division by two rounds ties to even.
        assert!(!exceeds([1., -1., tiny], 0.));
        assert!(!exceeds([1., -1., 2. * tiny], tiny));
        assert!(exceeds([1., -1., 3. * tiny], tiny));
        assert!(exceeds([0.25, -0.25, tiny], tiny)); // tau * scale underflows
        assert!(!exceeds([f64::MAX, 0., 0.], 2.)); // tau * scale overflows
        assert!(exceeds([f64::MAX, -f64::MAX, 0.], 2.)); // scale itself overflows
        assert!(exceeds([0.; 3], -tiny));
    }

    #[test]
    fn packed_screen_matches_division_at_the_limit() {
        let mut a = Matrix::new(2);
        a.add(0, 0, 7.);
        a.add(1, 1, 8.);
        let x = [1., 1.];
        let tau = 256. * f64::EPSILON;
        for frozen in [false, true] {
            if frozen {
                a.freeze();
            }
            for s in [ETA_FLOOR, 1., 2_f64.powi(1000)] {
                // At the middle value r = 2*s*tau and scale = 2*s.
                let center = s * (1. - tau);
                let b = [3., s * (1. + tau)];
                for v in [center.next_down(), center, center.next_up()] {
                    let values = [3., v];
                    let eta = a.backward_error_values(&values, &x, &b);
                    assert_eq!(eta > tau, v < center);
                    for limit in [tau, eta.next_down(), eta, eta.next_up()] {
                        assert_eq!(
                            a.backward_error_exceeds(&values, &x, &b, limit),
                            eta > limit
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn packed_screen_respects_the_floor_and_rejects_nonfinite_data() {
        let mut a = Matrix::new(2);
        a.add(1, 1, 1.);
        a.freeze();
        let exceeds =
            |v, x: [f64; 2], b| a.backward_error_exceeds(&[v], &x, &[0., b], f64::EPSILON);
        assert!(!exceeds(0., [0., 1.], ETA_FLOOR));
        assert!(exceeds(0., [0., 1.], ETA_FLOOR.next_up()));
        assert!(exceeds(f64::MAX, [0., 1.], f64::MAX)); // scale overflows
        assert!(exceeds(f64::MAX, [0., 2.], 0.));
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(exceeds(bad, [0.; 2], 0.));
            assert!(exceeds(1., [bad, 0.], 0.)); // unused column
            assert!(exceeds(1., [0.; 2], bad));
            assert!(a.backward_error_exceeds(&[1.], &[0.; 2], &[0.; 2], bad));
        }
    }
}

#[cfg(test)]
mod subnormal_tests {
    use super::*;
    use crate::{Circuit, CircuitBuilder, Config, Method, Node, Simulator, GROUND};

    fn verify(a: &Matrix, b: &[f64; 2], x: &[f64; 2]) -> Result<[f64; 2]> {
        let mut r = [0.; 2];
        check_reference(
            a,
            b,
            x,
            &mut r,
            &[Reference::Ordinary; 2],
            true,
            RankPolicy::Strict,
            1,
        )?;
        Ok(r)
    }

    #[test]
    fn rounded_rl_current_passes_the_scaled_residual_check() -> Result<()> {
        // After the pulse, eliminate the grounded source. At h = 1 ns
        // the trap companion has 2L/h = 2000 ohms. In units of 2^-1074
        // the exact voltage and current are 31000/3 and -31/3.
        let mut a = Matrix::new(2);
        a.replace_row(0, vec![(0, 0.001), (1, 1.)]);
        a.replace_row(1, vec![(0, 1.), (1, -2000.)]);
        let q = f64::from_bits(1);
        let b = [0., 31000. * q];
        let x = [10333. * q, -10. * q];
        assert_eq!(verify(&a, &b, &x)?, [0., 667. * q]);
        let err = verify(&a, &b, &[x[0], -11. * q]).unwrap_err();
        assert!(err.to_string().contains("scaled residual check"));
        Ok(())
    }

    #[test]
    fn lifted_products_recover_a_subnormal_kcl_balance() -> Result<()> {
        // Each product in the first row rounds to zero before summation.
        let mut a = Matrix::new(2);
        a.replace_row(0, vec![(0, 0.5), (1, 0.5)]);
        a.add(1, 1, 1.);
        let q = f64::from_bits(1);
        assert_eq!(verify(&a, &[q, q], &[q, q])?, [q, 0.]);
        Ok(())
    }

    #[test]
    fn subnormal_roundoff_cannot_hide_bad_rows_or_rank_loss() {
        let q = f64::from_bits(1);
        let mut a = Matrix::new(2);
        a.add(0, 0, 1.);
        a.add(1, 1, 0.001);
        // The small coefficient in row 1 cannot give the identity row
        // any extra allowance. Its product is exact even at one quantum.
        let err = verify(&a, &[10. * q, 0.], &[9. * q, 0.]).unwrap_err();
        assert!(err.to_string().contains("scaled residual check"));
        let err = verify(&a, &[1., 0.], &[0.99, 0.]).unwrap_err();
        assert!(err.to_string().contains("backward error check"));

        // Both rows are within the rounding bound, but not independent.
        for i in 0..2 {
            a.replace_row(i, vec![(0, 1.), (1, -2000.)]);
        }
        let err = verify(&a, &[31000. * q; 2], &[10333. * q, -10. * q]).unwrap_err();
        assert!(err.to_string().contains("singular matrix block"));
    }

    // Compare every accepted time and every unknown, including signed zeros.
    fn decay_trace(
        circuit: &Circuit,
        probe: Node,
        step: f64,
        stop: f64,
        method: Method,
        ax: bool,
    ) -> Result<Vec<f64>> {
        let mut runs = Vec::new();
        for osdi_workers in [1, 4, 8] {
            let mut c = circuit.worker_clone()?;
            if ax {
                c.set_reduced_preset(Some(crate::ReducedPreset::Ax));
            }
            let config = Config {
                method,
                osdi_workers,
                initial_step: step * 0.01,
                max_step: step,
                atol: CircuitBuilder::DEFAULT_NEWTON_TOLERANCES[2],
                reduced_newton: ax,
                reduced_step_control: ax,
                step_ladder: ax,
                chord_depth: if ax { 3 } else { 1 },
                ..Config::default()
            };
            runs.push(Simulator::new(c, config, vec![], true)?);
        }
        let mut trace = Vec::new();
        while runs[0].time < stop {
            for sim in &mut runs {
                sim.step(stop)?;
            }
            let first = &runs[0];
            assert!(all_finite(&first.x));
            for sim in &runs[1..] {
                assert_eq!(sim.time.to_bits(), first.time.to_bits());
                assert!(sim
                    .x
                    .iter()
                    .map(|v| v.to_bits())
                    .eq(first.x.iter().map(|v| v.to_bits())));
            }
            trace.push(first.voltage(probe));
        }
        assert_eq!(runs[0].time, stop);
        Ok(trace)
    }

    #[test]
    fn rl_pulse_decay_across_integrators() -> Result<()> {
        let c = crate::parse_netlist("V1 a 0 PULSE(0 1 0 1n 1n 10n)\nR1 a b 1k\nL1 b 0 1u")?;
        let l1 = c.branch("l1").unwrap();
        for (method, ax) in [
            (Method::SpiceTrap, false), // default and cx
            (Method::SpiceTrap, true),
            (Method::Gear2, false),
            (Method::BackwardEuler, false),
            (Method::TrBdf2, false),
        ] {
            let current = decay_trace(&c, l1, 1e-9, 1e-6, method, ax)?;
            let peak = current.iter().copied().fold(0., f64::max);
            assert!((peak - 1e-3).abs() < 1e-7);
            assert!(current.last().unwrap().abs() < 1e-300);
            if method == Method::SpiceTrap {
                assert!(current.iter().any(|v| v.is_subnormal()));
                assert_eq!(*current.last().unwrap(), 0.);
            }
        }
        Ok(())
    }

    #[test]
    fn cccs_and_poly_vcvs_return_to_zero_without_storage() -> Result<()> {
        use crate::{DeviceEval, EvalFlags, EvalPoint, LocalStamp, PulseWaveform, Source};

        // The CLI expands EP ep 0 POLY(2) a 0 b 0 0 .3 .2 .1 into
        // this voltage law and its two control derivatives.
        struct Poly([Node; 3]);
        impl DeviceEval for Poly {
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn is_time_invariant(&self) -> bool {
                true
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn resist_entry(&self, row: usize, col: usize) -> bool {
                row == 0 && col != 0
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
                let (a, b) = (p.x[1], p.x[2]);
                s.f[0] = -(0.3 * a + (0.2 * b + 0.1 * (a * a)));
                s.jf[1] = -(0.3 + 0.2 * a);
                s.jf[2] = -0.2;
                EvalFlags::default()
            }
        }

        let mut builder = CircuitBuilder::new();
        let a = builder.node("a");
        let pulse =
            PulseWaveform::from_spice(&[0., 1., 1e-6, 0.1e-6, 0.2e-6, 2e-6, 5e-6], 50e-9, 10e-6)?;
        let v1 = builder.voltage(a, GROUND, Source::Pulse(pulse));
        let [c, b, d, e, ep] = ["c", "b", "d", "e", "ep"].map(|n| builder.node(n));
        builder.resistor(c, b, 100.);
        builder.resistor(d, c, 1000.);
        builder.resistor(e, d, 100.);
        builder.resistor(e, GROUND, 10000.);
        builder.vccs(e, GROUND, v1, GROUND, 0.1); // F1 e 0 V1 0.1
        let row = builder.dependent_voltage("ep", ep, GROUND)?;
        builder.device(Box::new(Poly([row, a, b])));
        builder.resistor(ep, e, 1000.);
        let circuit = builder.build()?;
        let trace = decay_trace(&circuit, ep, 50e-9, 10e-6, Method::SpiceTrap, false)?;
        let peak = trace.iter().copied().fold(0., f64::max);
        assert!((peak - 22. / 45.).abs() < 1e-12);
        assert!(trace.last().unwrap().abs() < f64::MIN_POSITIVE);
        Ok(())
    }
}
