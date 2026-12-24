//! Sparse assembly, pivoted direct solves and bordered block elimination.
mod partition;
pub(crate) use partition::partition_candidate;
mod transpose;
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

// Independent tests within each group let the compiler check several
// entries per branch without changing any floating-point operations.
#[inline]
pub(crate) fn all_finite(values: &[f64]) -> bool {
    let (groups, tail) = values.as_chunks::<4>();
    groups
        .iter()
        .all(|&[a, b, c, d]| a.is_finite() & b.is_finite() & c.is_finite() & d.is_finite())
        && tail.iter().all(|v| v.is_finite())
}

// Error-free sum of two binary64 values (in the absence of overflow).
pub(crate) fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let bb = sum - a;
    (sum, (a - (sum - bb)) + (b - bb))
}

fn subtract_product(sum: &mut f64, tail: &mut f64, a: f64, x: f64) -> f64 {
    let term = -a * x;
    let (next, low) = two_sum(*sum, term);
    *tail += low + (-a).mul_add(x, -term);
    *sum = next;
    term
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
        let r = &mut self.rows[i];
        match r.binary_search_by_key(&j, |p| p.0) {
            Ok(k) => r[k].1 += v,
            Err(k) => r.insert(k, (j, v)),
        }
    }
    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.row(i)
            .binary_search_by_key(&j, |p| p.0)
            .map_or(0., |k| self.row(i)[k].1)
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
            entries => entries.iter().map(term).sum(),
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
    pub fn backward_error(&self, x: &[f64], b: &[f64]) -> f64 {
        self.residual_check(x, b, None, |_, v| v, 1).eta
    }

    pub(crate) fn backward_error_values(&self, values: &[f64], x: &[f64], b: &[f64]) -> f64 {
        self.residual_check(x, b, None, |s, _| values[s], 1).eta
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
    pub(crate) fn compensated_residual(&self, x: &[f64], b: &[f64], residual: &mut [f64]) {
        self.residual_check(x, b, Some(residual), |_, v| v, 1);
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
                for i in start..end {
                    let row = self.row(i);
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
                            break;
                        }
                        if scale == 0. {
                            // Every rounded term was zero. Its FMA remainder also
                            // rounds to zero, even for a product halfway to minsub.
                            continue;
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
                            break;
                        }
                        // Use the same monotone scaling and the same global RHS maximum
                        // as ResidualCheck, including division for extreme exponents.
                        let scaling = RowScale::from_max(f64::from_bits(max));
                        check.scaled_residual = check.scaled_residual.max(scaling.apply(upper));
                        check.scaled_rhs = check.scaled_rhs.max(scaling.apply(b[i].abs()));
                        continue;
                    }
                    let mut scale = b[i].abs();
                    let mut max = 0_f64;
                    if residual.is_some() || SCREEN {
                        let mut sum = b[i];
                        let mut tail = 0.;
                        for &(j, stored) in row {
                            let a = value(slot, stored);
                            slot += 1;
                            max = max.max(a.abs());
                            scale += subtract_product(&mut sum, &mut tail, a, x[j]).abs();
                        }
                        let r = sum + tail;
                        if let Some(dst) = residual.as_deref_mut() {
                            dst[i - start] = r;
                        }
                        check.row(b[i], r, scale, max, 0);
                    } else {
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
                }
                check
            };
        // Keep small transient systems on the caller. Large live DC
        // checks can partition complete rows without changing any dot product.
        const PARTS: usize = 64;
        let workers = workers_for(workers.min(PARTS), n, 1024);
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

// A rank-loss screen independent of the size of any RHS. Allow a
// guard band around the n*eps numerical rank threshold for elimination
// growth. Large residuals always trigger verification independently.
pub(crate) fn rank_threshold(n: usize) -> f64 {
    64. * n as f64 * f64::EPSILON
}

// A Schur pivot can lose half its significant bits to cancellation
// even above the numerical rank threshold. Verify throughout that
// range and retain the dimension-dependent guard for large systems.
pub(crate) fn schur_warning_threshold(n: usize) -> f64 {
    (2. * rank_threshold(n)).max(f64::EPSILON.sqrt())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RankPolicy {
    Strict,
    // The nonlinear solver independently checks KCL at the accepted state.
    NonlinearNewton,
    // Same rank rules, but allow a finite CSC correction to go straight
    // to the nonlinear loop after the matrix-dependent checks.
    InteriorNewton,
}

pub(crate) const RELATIVE_LIMIT: f64 = 1e-2;
pub(crate) const BACKWARD_LIMIT: f64 = 1e-10;
// Below this scale even an epsilon-sized perturbation can be subnormal.
// Ignore only the componentwise ratio, never the row-scaled residual.
pub(crate) const ETA_FLOOR: f64 = f64::MIN_POSITIVE / f64::EPSILON;

// A row divisor can round a nonzero residual or RHS to zero. Preserve a
// nonzero signal for refinement. The final check lifts tiny systems below.
pub(crate) fn scaled_magnitude(value: f64, scaled: f64) -> f64 {
    if scaled == 0. && value != 0. {
        f64::from_bits(1)
    } else {
        scaled
    }
}

impl ResidualCheck {
    fn row(&mut self, b: f64, r: f64, scale: f64, max: f64, rounded_ops: usize) {
        if !r.is_finite() || !scale.is_finite() {
            self.eta = f64::INFINITY;
            return;
        }
        if scale > ETA_FLOOR {
            self.eta = self.eta.max(r.abs() / scale);
        }
        let scaling = RowScale::from_max(max);
        // An ordinary dot product may round the entire residual away. If
        // its error bound matters, repeat with compensation before deciding.
        let bound = rounded_ops as f64 * f64::EPSILON * scale;
        let upper = r.abs() + bound;
        self.scaled_residual = self
            .scaled_residual
            .max(scaled_magnitude(upper, scaling.apply(upper)));
        self.scaled_rhs = self
            .scaled_rhs
            .max(scaled_magnitude(b, scaling.apply(b.abs())));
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

// Screen every shunt that reference restoration can recover.
fn weak_shunt_limit(peak: f64) -> f64 {
    f64::EPSILON.sqrt() * peak
}

fn strong_branch(v: f64, di: f64, dj: f64) -> bool {
    -v > f64::EPSILON.sqrt() * di.max(dj)
}

// Screen A * 1 in original units, using the same strong paths as
// restore_reference. An unrelated shunt or MNA constraint cannot ground
// this component. The live verification checks reciprocity exactly.
pub(crate) fn weak_reference_warning<R>(
    row: impl Fn(usize) -> R,
    diagonal: &mut [f64],
    queue: &mut [f64],
) -> bool
where
    R: Iterator<Item = (usize, f64)>,
{
    visit_weak_islands(row, diagonal, queue, |_| true)
}

// The two numeric work arrays are also available on the allocation-free
// sparse refinement path. Keep unvisited positive diagonals in the first
// and the current island's row indices in the second.
fn visit_weak_islands<R>(
    row: impl Fn(usize) -> R,
    diagonal: &mut [f64],
    queue: &mut [f64],
    visit: impl FnMut(&[f64]) -> bool,
) -> bool
where
    R: Iterator<Item = (usize, f64)>,
{
    for (i, d) in diagonal.iter_mut().enumerate() {
        *d = row(i).find(|&(j, _)| i == j).map_or(0., |(_, v)| v);
    }
    visit_components(row, diagonal, queue, visit)
}

fn visit_components<R>(
    row: impl Fn(usize) -> R,
    diagonal: &mut [f64],
    queue: &mut [f64],
    mut visit: impl FnMut(&[f64]) -> bool,
) -> bool
where
    R: Iterator<Item = (usize, f64)>,
{
    for root in 0..diagonal.len() {
        if diagonal[root] <= 0. {
            continue;
        }
        queue[0] = root as f64;
        diagonal[root] = -diagonal[root];
        let mut len = 1;
        let mut peak = 0_f64;
        let mut shunt = 0_f64;
        let mut next = 0;
        while next < len {
            let i = queue[next] as usize;
            next += 1;
            let d = -diagonal[i];
            let mut branches = 0.;
            for (j, v) in row(i) {
                if i == j {
                    continue;
                }
                if v > 0. {
                    shunt = f64::INFINITY;
                }
                branches -= v;
                if diagonal[j] > 0. && strong_branch(v, d, diagonal[j]) {
                    diagonal[j] = -diagonal[j];
                    queue[len] = j as f64;
                    len += 1;
                }
            }
            peak = peak.max(d);
            shunt = shunt.max((d - branches).abs());
        }
        if len > 1 && shunt <= weak_shunt_limit(peak) && visit(&queue[..len]) {
            return true;
        }
    }
    false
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
    let eligible = crate::sparse_lu::reciprocal_rows(a);
    let mut referenced = vec![Reference::Ordinary; a.dim()];
    let mut island = Vec::new();
    let mut component = vec![usize::MAX; a.dim()];
    visit_weak_islands(
        |i| a.row(i).iter().copied(),
        &mut vec![0.; a.dim()],
        &mut vec![0.; a.dim()],
        |rows| {
            // Test eligibility on the whole component. Skipping a loaded
            // node during traversal could turn a strong edge into a cut.
            if rows.iter().any(|&i| !eligible[i as usize]) {
                return false;
            }
            island.clear();
            island.extend(rows.iter().map(|&i| (i as usize, 0.)));
            let root = island[0].0;
            for &(i, _) in &island {
                component[i] = root;
            }
            // A single common shift cannot repair a second near-null mode
            // across a weak tie. A strong parallel path keeps both ends in
            // the same component and allows normal reference restoration.
            let cut = island
                .iter()
                .any(|&(i, _)| a.row(i).iter().any(|&(j, _)| component[j] != root));
            if cut {
                for &(i, _) in &island {
                    referenced[i] = Reference::WeakTie(root);
                }
            } else {
                restore_island(a, b, x, &mut island, &mut referenced);
            }
            false
        },
    );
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

fn check_live_rank(live: &Matrix) -> Result<()> {
    let zero = vec![0.; live.dim()];
    let refs = restore_reference(live, &zero, &mut vec![0.; live.dim()]);
    crate::sparse_lu::verify_blocks(live, &zero, &zero, &zero, &refs, true, RankPolicy::Strict)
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
        let mut rhs = 0_f64;
        let mut residual = 0_f64;
        for (i, row) in live.rows().enumerate() {
            let d = row_divisor(row.iter().map(|&(_, a)| a.abs()).fold(0., f64::max));
            rhs = rhs.max((b[i].abs() * LIFT) / d);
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
    let mut lu = Lu::sparse(&live, 1)?;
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
    measure: impl Fn(&[f64], &mut [f64]) -> ResidualCheck,
    mut solve: impl FnMut(&[f64], Vec<f64>) -> Result<Vec<f64>>,
) -> Result<(ResidualCheck, Option<Vec<f64>>)> {
    let Refinement {
        residual,
        candidate,
    } = scratch;
    residual.resize(x.len(), 0.);
    let mut best = measure(x, residual);
    for step in 0..2 {
        let retry = force_first && step == 0 && best.eta > 0.;
        if !best.eta.is_finite() || !(retry || best.refine()) {
            break;
        }
        *candidate = solve(residual, std::mem::take(candidate))?;
        for (v, &old) in candidate.iter_mut().zip(x.iter()) {
            *v += old;
        }
        let next = measure(candidate, residual);
        if next.score() >= best.score() || !next.eta.is_finite() {
            return Ok((
                best,
                (retry && next.score() <= 1.).then(|| std::mem::take(candidate)),
            ));
        }
        std::mem::swap(x, candidate);
        best = next;
    }
    Ok((best, None))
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

// 2^ilogb(max) shifts only the exponent and is representable even when
// its reciprocal would overflow. Empty rows are checked without scaling.
pub(crate) fn row_divisor(max: f64) -> f64 {
    if max == 0. {
        return 1.;
    }
    let bits = max.to_bits();
    f64::from_bits(if max.is_subnormal() {
        1 << bits.ilog2()
    } else {
        bits & (0x7ff << 52)
    })
}

// A positive power of two and its reciprocal must both be normal.
// In particular, exponent 2046 would encode the reciprocal as zero.
enum RowScale {
    Multiply(f64),
    Divide(f64),
}

impl RowScale {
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

    fn new(divisor: f64) -> Self {
        let bits = divisor.to_bits();
        let exp = bits >> 52;
        if (1..=2045).contains(&exp) && bits == exp << 52 {
            Self::Multiply(f64::from_bits((2046 - exp) << 52))
        } else {
            Self::Divide(divisor)
        }
    }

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
            let max = r.iter().fold(0_f64, |m, &(_, v)| m.max(v.abs()));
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
                for j in 0..n {
                    lu.swap(k * n + j, p * n + j)
                }
            }
            for i in k + 1..n {
                let m = lu[i * n + k] / lu[k * n + k];
                lu[i * n + k] = m;
                for j in k + 1..n {
                    lu[i * n + j] -= m * lu[k * n + j]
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
                for j in i + 1..n {
                    work[i] -= lu[j * n + i] * work[j];
                }
                x[self.piv[i]] = work[i];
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
            for j in 0..i {
                x[i] -= lu[i * n + j] * x[j]
            }
        }
        for i in (0..n).rev() {
            for j in i + 1..n {
                x[i] -= lu[i * n + j] * x[j]
            }
            x[i] /= lu[i * n + i]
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

/// Compressed sparse column storage; row indices in each column are sorted.
#[derive(Clone, Debug)]
pub struct Csc {
    pub offsets: Vec<usize>,
    pub row_indices: Vec<usize>,
    pub values: Vec<f64>,
}
impl From<&Matrix> for Csc {
    fn from(a: &Matrix) -> Self {
        let mut offsets = vec![0; a.dim() + 1];
        for row in a.rows() {
            for &(j, _) in row {
                offsets[j + 1] += 1
            }
        }
        for j in 0..a.dim() {
            offsets[j + 1] += offsets[j]
        }
        let mut next = offsets.clone();
        let mut row_indices = vec![0; a.nnz()];
        let mut values = vec![0.; a.nnz()];
        for (i, row) in a.rows().enumerate() {
            for &(j, v) in row {
                let k = next[j];
                next[j] += 1;
                row_indices[k] = i;
                values[k] = v
            }
        }
        Self {
            offsets,
            row_indices,
            values,
        }
    }
}
#[cfg(test)]
thread_local! {
    pub(crate) static SPARSE_ANALYSES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

#[derive(Debug)]
struct SparseSlots {
    pattern: CscPattern,
    csr_to_csc: Vec<usize>,
    csc_to_csr: Vec<usize>,
    // Small reduced systems repeatedly check live CSC coefficients in
    // CSR order. Bind both gather indices in one compact stream.
    residual_slots: Vec<[u16; 2]>,
    diagonal: Vec<usize>,
}

impl SparseSlots {
    fn gather(&self, a: &Matrix, values: &mut [f64]) -> bool {
        let pattern = &self.pattern;
        if a.dim() != pattern.n || a.nnz() != self.csr_to_csc.len() {
            return false;
        }
        let mut slots = self.csr_to_csc.iter();
        for (i, row) in a.rows().enumerate() {
            for &(j, v) in row {
                let dst = *slots.next().unwrap();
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

    fn analyze(a: &Matrix, reduced: bool) -> Result<Arc<Self>> {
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
        let diagonal = (0..a.dim())
            .map(|j| {
                (pattern.col_ptr[j]..pattern.col_ptr[j + 1])
                    .find(|&s| pattern.row_idx[s] == j)
                    .unwrap_or(usize::MAX)
            })
            .collect();
        let residual_slots = if reduced && a.dim() <= 4096 && csr_to_csc.len() <= u16::MAX as usize
        {
            csr_to_csc
                .iter()
                .zip(a.rows().flatten())
                .map(|(&s, &(j, _))| [s as u16, j as u16])
                .collect()
        } else {
            Vec::new()
        };
        Ok(Arc::new(Self {
            pattern,
            csr_to_csc,
            csc_to_csr,
            residual_slots,
            diagonal,
        }))
    }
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
        let slots = SparseSlots::analyze(a, false)?;
        let symbolic = HelixLu::newton_plan(&slots.pattern)?;
        Ok(Self { slots, symbolic })
    }
}

// Both Schur levels need CSC indices, but a successful second reduction
// never needs the first level's LU schedule. Share even a failed analysis
// across workers while keeping pivot decisions and numeric storage private.
#[derive(Debug)]
pub(crate) struct ReducedPlan {
    slots: Arc<SparseSlots>,
    schedule: OnceLock<Result<NewtonPlan>>,
}

impl ReducedPlan {
    pub(crate) fn analyze(a: &Matrix) -> Result<Self> {
        Ok(Self {
            slots: SparseSlots::analyze(a, true)?,
            schedule: OnceLock::new(),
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
#[derive(Default)]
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
pub struct SparseFactor {
    backend: HelixLu,
    jacobian: crate::sparse_lu::JacobianChanges,
    // Only matrix-dependent checks can be reused for another RHS.
    // Keep the CSR rank and weak-reference flags separate because
    // they trigger different refinement policies.
    row_warnings: Option<(bool, bool)>,
    csc_warning: Option<bool>,
    // The same Schur factor can be checked with different cancellation
    // bounds on a chord. Keep the exact scales with its inverse norm.
    schur_scales: Vec<f64>,
    schur_inverse: Option<f64>,
    // Interior Newton can swap its output buffer before strict endpoint
    // verification. Retain the exact RHS and unrefined correction together.
    csc_candidate: Vec<f64>,
    reach: crate::sparse_lu::Reach,
    refinement: Refinement,
    work: Vec<f64>,
    chunk_errors: Vec<ResidualCheck>,
    map: FactorMap,
    changed_columns: Vec<usize>,
    long_rows: Vec<(usize, std::ops::Range<usize>)>,
    residual_segments: Vec<(std::ops::Range<usize>, [f64; 3])>,
    values: Vec<f64>,
}

// Keep the per-row dot product in the solver loop, even when that loop
// also supports segmented reductions of long supply rails.
#[inline(always)]
fn csc_row_sum(
    terms: impl Iterator<Item = (usize, usize)>,
    values: &[f64],
    x: &[f64],
    mut scale: f64,
) -> [f64; 3] {
    let mut ax = 0.;
    // Nonnegative finite binary64 values have the same integer ordering.
    // Non-finite terms fail the residual check below.
    let mut max = 0_u64;
    for (slot, j) in terms {
        let a = values[slot];
        max = max.max(a.abs().to_bits());
        let term = a * x[j];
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

impl SparseFactor {
    pub fn analyze(a: &Matrix) -> Result<Self> {
        Self::analyze_limited(a, usize::MAX)
    }

    fn analyze_limited(a: &Matrix, limit: usize) -> Result<Self> {
        let slots = SparseSlots::analyze(a, false)?;
        let mut values = vec![0.; a.nnz()];
        for ((_, v), &dst) in a.rows().flatten().zip(&slots.csr_to_csc) {
            values[dst] = *v;
        }
        let backend = HelixLu::analyze_limited(&slots.pattern, Some(&values), 1, None, limit)?;
        Ok(Self::new(a, slots, backend, values, true))
    }

    /// Recompute weighted matching and scaling, reusing only an identical
    /// ordered pattern and matching from this slot.
    pub fn analyze_with(a: &Matrix, slot: &mut PlanSlot) -> Result<Self> {
        let mut values = vec![0.; a.nnz()];
        if !slot
            .slots
            .as_ref()
            .is_some_and(|map| map.gather(a, &mut values))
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
        Ok(Self::new(a, slots, backend, values, true))
    }

    fn new(
        a: &Matrix,
        slots: Arc<SparseSlots>,
        backend: HelixLu,
        values: Vec<f64>,
        numeric_matching: bool,
    ) -> Self {
        // Split long rail rows once. Their dot products and absolute scales use
        // identical segment boundaries for all worker counts.
        let mut long_rows = Vec::new();
        let mut residual_segments = Vec::new();
        let mut offset = 0;
        for (i, row) in a.rows().enumerate() {
            let end = offset + row.len();
            if row.len() >= 2048 {
                let first = residual_segments.len();
                for k in (offset..end).step_by(256) {
                    residual_segments.push((k..end.min(k + 256), [0.; 3]));
                }
                long_rows.push((i, first..residual_segments.len()));
            }
            offset = end;
        }
        Self {
            row_warnings: None,
            csc_warning: None,
            schur_scales: Vec::new(),
            schur_inverse: None,
            csc_candidate: Vec::with_capacity(if numeric_matching { 0 } else { 2 * a.dim() }),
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
            long_rows,
            residual_segments,
            backend,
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

    // Only for a numeric factor of this workspace's frozen pattern.
    pub(crate) fn same_values(&self, a: &Matrix) -> bool {
        self.backend.is_valid()
            && a.dim() == self.map.plan.pattern.n
            && a.nnz() == self.values.len()
            && a.flat
                .as_ref()
                .unwrap()
                .entries
                .iter()
                .zip(&self.map.plan.csr_to_csc)
                .all(|((_, v), &s)| v.to_bits() == self.values[s].to_bits())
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

    pub(crate) fn reuse_stage(&self, k: f64, values: &[f64], iter: usize) -> bool {
        let matched = self.jacobian.same_k(k) && self.backend.matches_unscaled(values, iter);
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
        if !self.map.plan.gather(a, &mut self.values) {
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
                for s in range[0]..range[1] {
                    let v = entries[self.map.plan.csc_to_csr[s]].1;
                    changed |= self.values[s].to_bits() != v.to_bits();
                    self.values[s] = v;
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
        for (dst, &src) in self.values[start..]
            .iter_mut()
            .zip(&self.map.plan.csc_to_csr[start..])
        {
            *dst = entries[src].1;
        }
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
                self.backend.update(iter, None, |s| v[s])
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
            if self.solve_csc_trial(a, csc, b, workers, x)? {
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
        self.csc_candidate.clear();
        self.certify_csc_existing(a, csc, b, workers, x, policy)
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
    ) -> Result<bool> {
        self.csc_candidate.clear();
        x.resize(b.len(), 0.);
        self.backend
            .solve_activity(b, x, &mut self.work, &mut self.reach);
        if !self.check_csc_warning(a, csc) && all_finite(x) {
            return Ok(true);
        }
        self.certify_csc_existing(a, csc, b, workers, x, RankPolicy::InteriorNewton)?;
        Ok(false)
    }

    fn check_csc_warning(&mut self, a: &Matrix, csc: &[f64]) -> bool {
        let flat = a.flat.as_ref().unwrap();
        // The caller keeps the CSC stamp fixed until the next numeric
        // update. In particular an unlimited residual pass changes only b.
        *self.csc_warning.get_or_insert_with(|| {
            // Successful LU already requires finite coefficients and pivots.
            if self.backend.rank_warning(a.dim()) {
                return true;
            }
            let mut peak = 0_f64;
            for (d, &s) in self.work.iter_mut().zip(&self.map.plan.diagonal) {
                *d = csc.get(s).copied().unwrap_or(0.);
                peak = peak.max(*d);
            }
            if self.map.plan.rooted_columns(flat, csc, &self.work, peak) {
                return false;
            }
            let p = &self.map.plan.pattern;
            // The candidate is live now. Borrow the unused refinement
            // buffer for the component queue instead.
            self.refinement.candidate.resize(a.dim(), 0.);
            visit_components(
                |j| (p.col_ptr[j]..p.col_ptr[j + 1]).map(|s| (p.row_idx[s], csc[s])),
                &mut self.work,
                &mut self.refinement.candidate,
                |_| true,
            )
        })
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
        if !self.backend.is_valid() {
            return Err(error(
                "CSC certification requires a successful factorization",
            ));
        }
        if b.len() != a.dim()
            || a.dim() != self.map.plan.pattern.n
            || x.len() != b.len()
            || csc.len() != self.map.plan.pattern.row_idx.len()
        {
            return Err(error("wrong CSC correction dimensions"));
        }
        let flat = a.flat.as_ref().unwrap();
        let warning = self.check_csc_warning(a, csc);
        #[cfg(any(test, feature = "profiling-counters"))]
        let residual = crate::profiling::Phase::Residual.enter();
        let map = &self.map.plan.csr_to_csc;
        let pairs = &self.map.plan.residual_slots;
        let sum = |slots: std::ops::Range<usize>, scale: f64| {
            if !pairs.is_empty() {
                let terms = pairs[slots].iter().map(|&[s, j]| (s as usize, j as usize));
                csc_row_sum(terms, csc, x, scale)
            } else {
                let indices = &map[slots.clone()];
                let row = &flat.entries[slots];
                let terms = indices.iter().zip(row).map(|(&s, &(j, _))| (s, j));
                csc_row_sum(terms, csc, x, scale)
            }
        };
        // With no segmented rails and a single lane the chunk maxima
        // are identical to one ordered pass, including the finite gate.
        let check = if self.long_rows.is_empty()
            && b.len() <= 4096
            && workers_for(workers, flat.entries.len(), 3 * CHUNK_CSC) == 1
        {
            let mut check = ResidualCheck::default();
            for (offsets, &rhs) in flat.offsets.windows(2).zip(b) {
                let row = offsets[0]..offsets[1];
                let len = row.len();
                let [ax, scale, max] = sum(row, rhs.abs());
                check.row(rhs, rhs - ax, scale, max, len + 1);
            }
            if !check.eta.is_finite() {
                return Err(error("non-finite CSC residual"));
            }
            check
        } else {
            Self::segmented_check(
                flat,
                b,
                workers,
                sum,
                &mut self.residual_segments,
                &mut self.chunk_errors,
                &self.long_rows,
            )?
        };
        #[cfg(any(test, feature = "profiling-counters"))]
        drop(residual);
        if check.refine() || warning {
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
                    return Ok(());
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
                return Ok(());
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
        }
        Ok(())
    }

    fn segmented_check(
        flat: &FlatRows,
        b: &[f64],
        workers: usize,
        sum: impl Fn(std::ops::Range<usize>, f64) -> [f64; 3] + Sync,
        segments: &mut [(std::ops::Range<usize>, [f64; 3])],
        errors: &mut [ResidualCheck],
        long_rows: &[(usize, std::ops::Range<usize>)],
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
        parallel(segments, workers, 2, |_, (range, v)| {
            *v = sum(range.clone(), 0.);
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
                    let k = long_rows.binary_search_by_key(&i, |r| r.0).unwrap();
                    let parts = &segments[long_rows[k].1.clone()];
                    parts
                        .iter()
                        .fold([0., rhs.abs(), 0_f64], |[ax, scale, max], (_, v)| {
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

    pub fn solve(&self, rhs: &mut [f64], work: &mut [f64]) {
        self.backend.solve(rhs, work)
    }

    /// Solve Aᵀ x = b in place with the current sparse LU.
    pub fn solve_transpose(&self, rhs: &mut [f64], work: &mut [f64]) {
        self.backend.solve_transpose(rhs, work)
    }

    pub(crate) fn set_workers(&mut self, workers: usize) {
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
        let mut pivot = a.get(rail, rail);
        let mut rail_scale = pivot.abs();
        let mut leaves = Vec::with_capacity(n);
        for (i, row) in a.rows().enumerate() {
            if i == rail {
                leaves.push((0., 0., 0.));
                continue;
            }
            if row.len() != 2 || a.row(rail)[i].0 != i {
                return None;
            }
            let diag = a.get(i, i);
            let upper = a.get(i, rail);
            let lower = a.row(rail)[i].1;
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
        let mut factor = SparseFactor::analyze_limited(a, limit)?;
        factor.backend.set_workers(workers);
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

// Budget lanes from the actual work in this pass. Require two full
// grains before waking even one helper, regardless of the configured cap.
pub(crate) fn workers_for(budget: usize, work: usize, grain: usize) -> usize {
    budget.min(work / grain).max(1)
}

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
        let factor = SparseFactor::new(a, plan.slots.clone(), backend, vec![0.; a.nnz()], false);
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
                let coupling: Vec<_> = a
                    .row(rail)
                    .iter()
                    .copied()
                    .filter(|&(i, v)| i != rail && v != 0.)
                    .collect();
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
                let connected = (0..a.dim())
                    .filter(|&i| i != rail && a.get(i, rail) != 0.)
                    .count()
                    + coupling
                        .iter()
                        .filter(|&&(i, _)| a.get(i, rail) == 0.)
                        .count();
                return Ok(Factors::Star(Star {
                    rail,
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
        let mut blocks: Vec<_> = (0..groups.len()).map(|_| None).collect();
        m.worker_wait += parallel(
            &mut blocks,
            workers,
            if automatic { 1 } else { 4 },
            |p, out| {
                let ids = &groups[p];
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
                    ids: ids.clone(),
                    rank_warning: lu.schur_warning(a.dim()),
                    solution: Vec::new(),
                    lu,
                    response,
                    coupling: vec![],
                });
                Ok(())
            },
        )?;
        let mut blocks: Vec<_> = blocks.into_iter().flatten().collect();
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
                // Borrow the solution as the component queue
                // before loading the RHS. Only the first solve of a stamp
                // needs the weak-reference check.
                x.resize(b.len(), 0.);
                if f.row_warnings.is_none() {
                    let rank = f.backend.rank_warning(a.dim());
                    let weak = !rank
                        && weak_reference_warning(
                            |i| a.row(i).iter().copied(),
                            &mut f.work,
                            &mut x,
                        );
                    f.row_warnings = Some((rank, weak));
                }
                f.backend
                    .solve_activity(b, &mut x, &mut f.work, &mut f.reach);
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
            let weak = !rank
                && if let Factors::Bordered(f) = &mut self.factors {
                    *f.weak_reference.get_or_insert_with(|| {
                        weak_reference_warning(row, &mut vec![0.; n], &mut vec![0.; n])
                    })
                } else if n <= DENSE_MAX {
                    weak_reference_warning(row, &mut scratch[..n], &mut [0.; DENSE_MAX])
                } else {
                    weak_reference_warning(row, &mut vec![0.; n], &mut vec![0.; n])
                };
            (rank, weak)
        };
        let dense = self.is_dense();
        let sparse = matches!(self.factors, Factors::Direct(Lu::Sparse(_)));
        let workers = self.workers;
        let healthy = (dense || sparse) && !warning && !weak_reference;
        let trial = policy == RankPolicy::NonlinearNewton && a.gmin_trial(b, &x, healthy);
        if trial
            || (PRESCREEN
                && healthy
                && x.iter().all(|v| v.is_finite())
                && a.residual_passes(&x, b, workers))
        {
            let mut m = self.metrics;
            m.rail_solve = start.elapsed();
            return Ok((x, m));
        }
        // Check dense solutions against the original stamp and RHS. A rounded
        // dot product can hide the entire residual of a cancelling KCL row.
        let mut residual =
            a.measure_rows::<false>(&x, b, dense.then_some(&mut scratch), |_, v| v, workers);
        // Schur cancellation can leave a small backward error but a
        // resolvable voltage offset. Try a compensated correction first.
        let schur = matches!(
            self.factors,
            Factors::Bordered(_) | Factors::Star(_) | Factors::Direct(Lu::Star(_))
        );
        let refine = weak_reference || (warning && schur);
        let mut alternate = None;
        let needs_refinement = residual.refine() || refine;
        // Temporarily move the buffers out so correction solves can borrow
        // the factor. Keep them across RHS changes and dense refactors.
        let mut refinement = if needs_refinement || warning {
            self.refinement().map(std::mem::take).unwrap_or_default()
        } else {
            Refinement::default()
        };
        if needs_refinement {
            (residual, alternate) = refine_solution(
                &mut x,
                &mut refinement,
                refine,
                |x, r| a.measure_rows::<false>(x, b, Some(r), |_, v| v, workers),
                |r, buffer| self.apply_into(a, r, buffer),
            )?;
        }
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

pub fn solve(a: &Matrix, b: &[f64], backend: &Backend) -> Result<(Vec<f64>, Metrics)> {
    if a.dim() != b.len() {
        return Err(error("matrix/rhs dimension mismatch"));
    }
    Factorization::new(a, backend)?.solve(a, b)
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum JumpSolve {
    Strict,
    Refined,
}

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
    let (mut original, col_rows) = compact_constraints(equations, columns);
    if original
        .iter()
        .any(|(row, _, _)| row.last().is_some_and(|&(k, _)| k >= columns))
    {
        return Err(error("constraint column out of bounds"));
    }

    let incidence = || {
        // Elimination consumes the index and may insert fill or leave stale entries.
        let mut col_rows = vec![Vec::new(); columns];
        for (id, (row, _, _)) in original.iter().enumerate() {
            for &(j, _) in row {
                col_rows[j].push(id);
            }
        }
        col_rows
    };
    let (x, retry) = if jump_kcl
        .as_ref()
        .is_some_and(|k| k.mode == JumpSolve::Refined)
    {
        // A successful unscaled elimination may still have discarded a
        // femtofarad row. Use equilibrated pivots for all three solves.
        let mut x = equilibrated_jump(original.clone(), col_rows, required.end, false)?;
        for _ in 0..2 {
            let mut residual = original.clone();
            for (row, rhs, _) in &mut residual {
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
            let correction = equilibrated_jump(residual, incidence(), required.end, false)?;
            for (v, d) in x.iter_mut().zip(correction) {
                *v += d;
            }
        }
        if !verify || constraint_error(&original, &x) == 0. {
            return Ok(x);
        }
        (x, None)
    } else {
        // Keep the original pivot order and its exact bits whenever it succeeds.
        let first_solve = eliminate(original.clone(), col_rows, required.clone(), false);
        let scaled =
            first_solve.is_err() && jump_kcl.is_some() && columns > ORDERED_CONSTRAINT_LIMIT;
        let x = if scaled {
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
        (x, retry.ok())
    };
    // Verification in original units failed. Only native electrical KCL rows have an
    // absolute tolerance in amperes. Check all other rows as before.
    if let Some(kcl) = jump_kcl.filter(|kcl| !kcl.rows.is_empty()) {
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
    Err(error("incompatible charge and algebraic constraints"))
}

// A conductance can cancel and leave a capacitance below the Markowitz
// row cutoff. Change rate units and equilibrate with exact powers of two
// only after rank recovery failed. Verification still uses the original rows.
fn equilibrated_jump(
    mut rows: Vec<ConstraintRow>,
    col_rows: Vec<Vec<usize>>,
    n: usize,
    retry: bool,
) -> Result<Vec<f64>> {
    const RATE_SCALE: f64 = (1_u64 << 40) as f64;
    for (row, rhs, _) in &mut rows {
        let mut peak = 0_f64;
        for (j, value) in row.iter_mut() {
            if *j >= n {
                *value *= RATE_SCALE;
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
        *rate *= RATE_SCALE;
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

fn eliminate_ordered(
    mut rows: Vec<ConstraintRow>,
    mut col_rows: Vec<Vec<usize>>,
    required: std::ops::Range<usize>,
    retry: bool,
) -> Result<Vec<f64>> {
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
    let mut free = vec![Vec::<(usize, f64)>::new(); columns];
    for (j, dependencies) in free.iter_mut().enumerate() {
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
        let candidate = incident
            .iter()
            .map(|&id| {
                // A one-variable constraint fixes this state exactly. Pivot
                // it before a larger KCL coefficient, or back substitution
                // can recover a zero charge by cancelling noisy currents.
                let r = &rows[id].0;
                let singleton =
                    r.len() == 1 && orig_singleton.as_ref().is_none_or(|initial| initial[id]);
                (id, singleton, r[0].1.abs())
            })
            .max_by(|a, b| {
                a.1.cmp(&b.1)
                    .then_with(|| a.2.total_cmp(&b.2))
                    .then_with(|| pos[a.0].cmp(&pos[b.0]))
            });
        let Some((pivot_id, _, _)) = candidate else {
            dependencies.push((j, 1.));
            continue;
        };
        let p = pos[pivot_id];
        pos.swap(order[start], pivot_id);
        order.swap(start, p);
        let (r, b, floor) = std::mem::take(&mut rows[pivot_id]);
        let d = r[0].1;
        pivot(d)?;
        for id in incident {
            if id == pivot_id {
                continue;
            }
            let (other, rhs, _) = &mut rows[id];
            let v = other[0].1;
            let m = v / d;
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
                let z = old - m * a;
                if z.abs() <= 2. * ROUND_OFF * old.abs() {
                    continue;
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
    constraint_back_substitution(&rows, &pivots, free, required)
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
            return columns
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
                .min_by_key(|&(score, j, id, _)| (score, j, id))
                .map(|(_, j, id, v)| (id, j, v));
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
    mut rows: Vec<ConstraintRow>,
    col_rows: Vec<Vec<usize>>,
    required: std::ops::Range<usize>,
    retry: bool,
) -> Result<Vec<f64>> {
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
    constraint_back_substitution(&rows, &pivots, free, required)
}

fn constraint_back_substitution(
    rows: &[ConstraintRow],
    pivots: &[ConstraintPivot],
    mut free: Vec<Vec<(usize, f64)>>,
    required: std::ops::Range<usize>,
) -> Result<Vec<f64>> {
    let mut x = vec![0.; free.len()];
    // Track the coefficient of each free variable. A state may depend on
    // several slopes whose free parts cancel (e.g. the shared flux rate
    // of perfectly coupled windings), even though neither slope is unique.
    for &(id, j, d) in pivots.iter().rev() {
        let (r, b, _) = &rows[id];
        // A Markowitz pivot may be anywhere in its sorted row.
        let tail = r.iter().filter(|&&(k, _)| k != j);
        if tail.clone().any(|&(k, _)| !free[k].is_empty()) {
            let mut coefficients = BTreeMap::new();
            for &(k, v) in tail.clone() {
                for &(gauge, weight) in &free[k] {
                    let (sum, scale) = coefficients.entry(gauge).or_insert((0., 0.));
                    *sum -= v * weight;
                    *scale += (v * weight).abs();
                }
            }
            for (gauge, (sum, scale)) in coefficients {
                if !scale.is_finite() {
                    return Err(error("non-finite constraint coefficient"));
                }
                if sum.abs() > ROUND_OFF * scale {
                    free[j].push((gauge, sum / d));
                }
            }
        }
        x[j] = (b - tail.map(|&(k, v)| x[k] * v).sum::<f64>()) / d;
    }
    if free[required].iter().any(|f| !f.is_empty()) {
        return Err(error("underdetermined jump state"));
    }
    Ok(x)
}

#[cfg(test)]
mod worker_tests {
    use super::*;

    #[test]
    fn dominant_step_matches_guarded_lu_under_row_permutation() -> Result<()> {
        for n in 1..=8 {
            let mut a = Matrix::new(n);
            for i in 0..n {
                let col = n - i - 1;
                a.add(i, col, if i % 2 == 0 { 2. } else { -0.5 });
                if n > 1 {
                    a.add(i, (col + 1) % n, -0.03125);
                }
            }
            a.freeze();
            let dense = Dense::factor(&a, false)?;
            for b in [vec![-0.; n], (1..=n).map(|i| i as f64).collect()] {
                let mut x = Vec::new();
                let metrics = a.dominant_step(&b, &mut x).unwrap();
                assert_eq!(
                    metrics.factor_nnz,
                    dense.lu.iter().filter(|&&v| v != 0.).count()
                );
                let expected = dense.solve_into(&b, vec![]);
                assert!(x
                    .iter()
                    .zip(expected)
                    .all(|(v, w)| v.to_bits() == w.to_bits()));
            }
        }
        Ok(())
    }

    #[test]
    fn dominant_step_defers_uncertain_rank_and_pivot_order() {
        let mut x = vec![42.];
        // Dependent and nearly dependent rows, repeated dominant
        // column, tied unscaled pivot, singular row, invalid input.
        for rows in [
            [[1., -1.], [-1., 1.]],
            [[1., -1.], [-1., 1_f64.next_up()]],
            [[1., 0.], [1., 0.125]],
            [[1., 0.], [1., 8.]],
            [[1., 0.], [0., 0.]],
            [[1., f64::NAN], [0., 1.]],
        ] {
            let mut a = Matrix::new(2);
            for (i, row) in rows.into_iter().enumerate() {
                for (j, value) in row.into_iter().enumerate() {
                    a.add(i, j, value);
                }
            }
            assert!(a.dominant_step(&[0., 0.], &mut x).is_none());
            assert_eq!(x, [42.]);
        }
    }

    #[test]
    fn dense_tied_last_pivot_replays_after_scratch_reuse() -> Result<()> {
        let n = DENSE_MAX;
        let mut a = Matrix::new(n);
        for i in 0..n {
            a.add(i, i, 1.);
        }
        a.add(1, 0, -1.);
        a.add(2, 0, 1.);
        a.add(0, 1, 1.);
        a.add(0, 2, -1.);
        let mut b = vec![-0.; n];
        b[0] = 1.;
        let apply = |f: &Dense| {
            assert_eq!(f.piv[0], 2);
            f.solve_into(&b, vec![])
                .into_iter()
                .map(f64::to_bits)
                .collect::<Vec<_>>()
        };
        let mut f = Dense::factor(&a, false)?;
        let expected = apply(&f);
        f.refactor(&a, DenseOrder::Guarded)?;
        assert_eq!(apply(&f), expected);
        let fresh = f.factor_ordered(&a, DenseOrder::Guarded)?;
        assert_eq!(apply(&fresh), expected);
        Ok(())
    }

    fn constrained_solution_markowitz(
        equations: Vec<(BTreeMap<usize, f64>, f64, f64)>,
        columns: usize,
        required: std::ops::Range<usize>,
        verify: bool,
    ) -> Result<Vec<f64>> {
        let x = solve_constraints(
            equations,
            columns,
            required.clone(),
            verify,
            None,
            eliminate_markowitz,
        )?;
        Ok(x[required].to_vec())
    }

    // Keep the original map-based solver as a bitwise reference.
    fn reference_constrained_solution(
        mut equations: Vec<(BTreeMap<usize, f64>, f64, f64)>,
        columns: usize,
        required: std::ops::Range<usize>,
        verify: bool,
    ) -> Result<Vec<f64>> {
        // Structural zeros must not hide one-variable equations.
        for (row, _, _) in &mut equations {
            row.retain(|_, v| *v != 0.);
        }
        // Redundant nonlinear constraints need only agree at the root. Intermediate
        // Newton tangents can intersect different right-hand sides.
        let original = verify.then(|| equations.clone());
        // Allow one epsilon per cancelling term. A wider band can erase
        // a resolved unit difference between coefficients near 2^50.
        const ROUND_OFF: f64 = f64::EPSILON;
        let mut pivots = vec![];
        let mut free = vec![Vec::<(usize, f64)>::new(); columns];
        for (j, dependencies) in free.iter_mut().enumerate() {
            let start = pivots.len();
            let p = equations[start..]
                .iter()
                .enumerate()
                .filter_map(|(i, (r, _, _))| {
                    // A one-variable constraint fixes this state exactly. Pivot
                    // it before a larger KCL coefficient, or back substitution
                    // can recover a zero charge by cancelling noisy currents.
                    r.get(&j).map(|v| (start + i, r.len() == 1, v.abs()))
                })
                .max_by(|a, b| a.1.cmp(&b.1).then_with(|| a.2.total_cmp(&b.2)));
            let Some((p, _, _)) = p else {
                dependencies.push((j, 1.));
                continue;
            };
            equations.swap(start, p);
            let (head, rest) = equations.split_at_mut(start + 1);
            let (r, b, _) = &head[start];
            let d = r[&j];
            pivot(d)?;
            for (other, rhs, _) in rest {
                if let Some(v) = other.remove(&j) {
                    let m = v / d;
                    *rhs -= m * b;
                    for (&k, &a) in r.range(j + 1..) {
                        let old = other.get(&k).copied().unwrap_or(0.);
                        let z = old - m * a;
                        if z.abs() <= 2. * ROUND_OFF * old.abs() {
                            other.remove(&k);
                        } else {
                            other.insert(k, z);
                        }
                    }
                }
            }
            pivots.push(j);
        }
        let mut x = vec![0.; columns];
        // Track the coefficient of each free variable. A state may depend on
        // several slopes whose free parts cancel (e.g. the shared flux rate
        // of perfectly coupled windings), even though neither slope is unique.
        for (i, &j) in pivots.iter().enumerate().rev() {
            let (r, b, _) = &equations[i];
            let mut coefficients = BTreeMap::new();
            for (&k, &v) in r.range(j + 1..) {
                for &(gauge, weight) in &free[k] {
                    let (sum, scale) = coefficients.entry(gauge).or_insert((0., 0.));
                    *sum -= v * weight;
                    *scale += (v * weight).abs();
                }
            }
            for (gauge, (sum, scale)) in coefficients {
                if !scale.is_finite() {
                    return Err(error("non-finite constraint coefficient"));
                }
                if sum.abs() > ROUND_OFF * scale {
                    free[j].push((gauge, sum / r[&j]));
                }
            }
            x[j] = (b - r.range(j + 1..).map(|(&k, v)| x[k] * v).sum::<f64>()) / r[&j];
        }
        if free[required.clone()].iter().any(|f| !f.is_empty()) {
            return Err(error("underdetermined jump state"));
        }
        for (r, b, absolute_floor) in original.into_iter().flatten() {
            let residual = r.iter().map(|(&i, v)| v * x[i]).sum::<f64>() - b;
            let scale = b.abs() + r.iter().map(|(&i, v)| (v * x[i]).abs()).sum::<f64>();
            if !residual.is_finite() || residual.abs() > absolute_floor + 1e-10 * scale.max(1e-30) {
                return Err(error("incompatible charge and algebraic constraints"));
            }
        }
        x.copy_within(required.clone(), 0);
        x.truncate(required.len());
        Ok(x)
    }

    fn check_constraints(
        equations: Vec<(BTreeMap<usize, f64>, f64, f64)>,
        columns: usize,
        required: std::ops::Range<usize>,
        verify: bool,
    ) -> Result<Vec<f64>> {
        let expected =
            reference_constrained_solution(equations.clone(), columns, required.clone(), verify);
        let bits = |x: Vec<f64>| x.into_iter().map(f64::to_bits).collect::<Vec<_>>();
        let markowitz =
            || constrained_solution_markowitz(equations.clone(), columns, required.clone(), verify);
        let first = markowitz();
        assert_eq!(first.clone().map(bits), markowitz().map(bits));
        match (&first, &expected) {
            (Ok(x), Ok(reference)) => {
                assert_eq!(x.len(), reference.len());
                for (a, b) in x.iter().zip(reference) {
                    assert!((a - b).abs() < 1e-12, "{a} vs {b}");
                }
            }
            _ => assert_eq!(first, expected),
        }
        let actual = constrained_solution(equations, columns, required, verify);
        assert_eq!(actual.clone().map(bits), expected.map(bits));
        actual
    }

    #[test]
    fn jump_rechecks_only_designated_kcl_rows_after_strict_verification() -> Result<()> {
        // The zero row has a tiny residual, independent of the pivot order.
        let equations = vec![
            (BTreeMap::from([(0, 1.)]), 1., 1e-26),
            (BTreeMap::new(), 1.6e-20, 1e-26),
        ];
        for (rows, abstol) in [(&[][..], 1e-12), (&[0], 1e-12), (&[1], 1e-21)] {
            assert!(jump_state_and_rates(
                equations.clone(),
                1,
                true,
                rows,
                abstol,
                1e-6,
                JumpSolve::Strict
            )
            .is_err());
        }
        let x = jump_state_and_rates(
            equations.clone(),
            1,
            true,
            &[1],
            1e-12,
            1e-6,
            JumpSolve::Strict,
        )?;
        assert_eq!(x, [1., 0.]);
        assert!(constrained_state_and_rates(equations, 1, true).is_err());
        Ok(())
    }

    #[test]
    fn jump_rejects_high_impedance_kcl_conflicts() {
        // The first row fixes x = 0, but the weak shunt requires x = sep.
        // Both conflicts produce only 1 pA of residual current.
        for (g, sep) in [(1e-12, 1.), (1e-9, 1e-3)] {
            let equations = vec![
                (BTreeMap::from([(0, 1.)]), 0., 1e-26),
                (BTreeMap::from([(0, g)]), g * sep, 1e-26),
            ];
            assert!(
                jump_state_and_rates(equations, 1, true, &[1], 1e-12, 1e-6, JumpSolve::Strict)
                    .is_err(),
                "g={g}, sep={sep}"
            );
        }
    }

    #[test]
    fn jump_kcl_cap_uses_voltage_tolerance_and_only_state_columns() {
        let solve = |g: f64, residual, vntol, mode| {
            let equations = vec![
                (BTreeMap::from([(0, 1.)]), 0., 1e-26),
                (BTreeMap::from([(1, 1.)]), 0., 1e-26),
                (BTreeMap::from([(0, -g), (1, 1e-3)]), residual, 1e-26),
            ];
            jump_state_and_rates(equations, 1, true, &[2], 1e-12, vntol, mode)
        };
        for mode in [JumpSolve::Strict, JumpSolve::Refined] {
            assert!(solve(1e-12, 1.6e-20, 1e-6, mode).is_ok());
            assert!(solve(1e-12, 2e-18, 1e-6, mode).is_err());
            assert!(solve(1e-12, 2e-18, 3e-6, mode).is_ok());
        }
        // With two conflicting singleton rate equations, the ordered
        // pivot fixes the rate at zero and leaves the residual on KCL.
        assert!(solve(0., 1e-13, 1e-6, JumpSolve::Strict).is_ok());
    }

    #[test]
    fn jump_current_floor_never_displaces_a_strict_retry() -> Result<()> {
        // The first pass finds y = 1. Its residual would fit the KCL floor,
        // but the alternate pivot order finds y = 2 within strict tolerances.
        let equations = vec![
            (BTreeMap::from([(0, 1.)]), 1., 0.),
            (BTreeMap::from([(0, 1.), (1, 1.)]), 2., 1.),
            (BTreeMap::from([(1, 2.), (2, 1.)]), 4., 0.),
            (BTreeMap::from([(1, 4.), (2, 1.)]), 8., 0.),
        ];
        for verify in [false, true] {
            let strict = constrained_state_and_rates(equations.clone(), 3, verify)?;
            assert_eq!(strict[1], 2.);
            let jump = jump_state_and_rates(
                equations.clone(),
                3,
                verify,
                &[2, 3],
                10.,
                10.,
                JumpSolve::Strict,
            )?;
            assert_eq!(jump, strict);
        }
        Ok(())
    }

    #[test]
    fn refined_jump_recovers_a_dropped_rate_after_strict_success() -> Result<()> {
        // x0 = 0 leaves a 1 fF coefficient next to a 1 S conductance.
        // Another rate can absorb the error, so the state remains unique.
        let n = 33;
        let mut equations: Vec<_> = (0..n)
            .map(|i| (BTreeMap::from([(i, 1.)]), 0., 0.))
            .collect();
        equations.push((BTreeMap::from([(0, 1.), (n, 1e-15)]), 2e-15, 0.));
        equations.push((BTreeMap::from([(n, 1.), (n + 1, 1.)]), 3., 0.));
        let strict = jump_state_and_rates(
            equations.clone(),
            n,
            false,
            &[],
            1e-12,
            1e-6,
            JumpSolve::Strict,
        )?;
        assert_ne!(strict[n], 2.);
        let refined =
            jump_state_and_rates(equations, n, true, &[], 1e-12, 1e-6, JumpSolve::Refined)?;
        assert_eq!((refined[n], refined[n + 1]), (2., 1.));
        Ok(())
    }

    #[test]
    fn jump_recovers_small_capacitance_and_restores_rate_units() -> Result<()> {
        // Fix x0, leaving only 1e-16 * x0' in the second row. The third
        // row prevents ordinary column scaling from protecting that pivot.
        let n = 33;
        let mut equations = vec![
            (BTreeMap::from([(0, 1.)]), 0., 0.),
            (BTreeMap::from([(0, 1e3), (n, 1e-16)]), 2e-16, 0.),
            (BTreeMap::from([(1, 1.), (n, 1.)]), 3., 0.),
        ];
        equations.extend((2..n).map(|i| (BTreeMap::from([(i, 1.)]), 0., 0.)));
        assert_eq!(
            constrained_state_and_rates(equations.clone(), n, true).unwrap_err(),
            error("underdetermined jump state")
        );
        for verify in [false, true] {
            let x = jump_state_and_rates(
                equations.clone(),
                n,
                verify,
                &[],
                1e-12,
                1e-6,
                JumpSolve::Strict,
            )?;
            assert_eq!((x[1], x[n]), (1., 2.));
        }
        Ok(())
    }

    #[test]
    fn constraint_rejects_out_of_bounds_columns_before_elimination() {
        for columns in [64, 65] {
            for verify in [false, true] {
                let equations = vec![(BTreeMap::from([(0, 1.), (columns, -1.)]), 0., 0.)];
                assert_eq!(
                    constrained_solution(equations, columns, 0..1, verify).unwrap_err(),
                    error("constraint column out of bounds")
                );
            }
        }
    }

    #[test]
    fn constraint_newton_retry_minimizes_worst_normalized_residual() -> Result<()> {
        // Eliminating x creates y = 1. The retry instead solves the last
        // two rows for y = 2. Both answers violate at least one equation.
        for columns in [64, 65] {
            for (floor_y, floor_z, expected) in [(0.01, 0., 2.), (0., 0.01, 1.)] {
                let equations = vec![
                    (BTreeMap::from([(0, 1.)]), 1., 0.),
                    (BTreeMap::from([(0, 1.), (1, 1.)]), 2., floor_y),
                    (BTreeMap::from([(1, 2.), (2, 1.)]), 4., floor_z),
                    (BTreeMap::from([(1, 4.), (2, 1.)]), 8., floor_z),
                ];
                assert_eq!(
                    constrained_solution(equations.clone(), columns, 1..2, false)?,
                    [expected]
                );
                assert_eq!(
                    constrained_solution(equations, columns, 1..2, true).unwrap_err(),
                    error("incompatible charge and algebraic constraints")
                );
            }
        }
        Ok(())
    }

    #[test]
    fn constraint_pivots_preserve_singletons_signed_zero_and_slot_ties() -> Result<()> {
        let equations = vec![
            (BTreeMap::from([(0, 1e4), (1, -1.)]), 1., 0.),
            (BTreeMap::from([(0, 1.), (1, -0.), (2, 0.)]), 1e-20, 0.),
            (BTreeMap::from([(2, -2.)]), 0., 0.),
        ];
        for x in [
            check_constraints(equations.clone(), 3, 0..3, true)?,
            constrained_solution_markowitz(equations, 3, 0..3, true)?,
        ] {
            assert_eq!(x[0].to_bits(), 1e-20_f64.to_bits());
            assert_eq!(x[2].to_bits(), (-0.0_f64).to_bits());
        }

        // The column 0 swap puts row 0 last. Pivoting row 1 instead
        // would recover x[1] as 7 * 0.2 - 1, with different low bits.
        let equations = vec![
            (BTreeMap::from([(1, 1.), (2, 3.)]), 1., 0.),
            (BTreeMap::from([(1, -1.), (2, 7.)]), 1., 0.),
            (BTreeMap::from([(0, 1.)]), 4., 0.),
        ];
        for columns in [3, 64] {
            let x = check_constraints(equations.clone(), columns, 1..3, true)?;
            assert_eq!(x[0].to_bits(), (1.0_f64 - 3. * 0.2).to_bits());
        }
        let x = constrained_solution(equations.clone(), 65, 1..3, true)?;
        assert_eq!(
            x,
            constrained_solution_markowitz(equations, 65, 1..3, true)?
        );
        Ok(())
    }

    #[test]
    fn constraint_fill_and_reinsertion_eliminate_each_row_once() -> Result<()> {
        // In row 0, pivot 0 cancels column 2, then pivot 1 restores it
        // and introduces column 3. The singleton pivot 2 must update row
        // 0 only once, leaving the only remaining entry in column 3.
        let equations = vec![
            (BTreeMap::from([(0, 1.), (1, 1.), (2, 1.)]), 6., 0.),
            (BTreeMap::from([(0, 2.), (2, 2.)]), 8., 0.),
            (BTreeMap::from([(1, 2.), (2, 2.), (3, 2.)]), 18., 0.),
            (BTreeMap::from([(2, 1.)]), 3., 0.),
            // This cancellation leaves a stale entry for an empty row.
            (BTreeMap::from([(0, 1.), (2, 1.)]), 4., 0.),
        ];
        for verify in [false, true] {
            let x = check_constraints(equations.clone(), 4, 0..4, verify)?;
            assert_eq!(x, [1., 2., 3., 4.]);
        }
        Ok(())
    }

    #[test]
    fn constraint_markowitz_reinserts_cancelled_entry() -> Result<()> {
        // With no initial singletons, the first two pivots cancel and
        // reinsert (3, 2). The third pivot must visit row 3 exactly once.
        let equations = vec![
            (BTreeMap::from([(0, 1.), (2, 1.)]), 4., 0.),
            (BTreeMap::from([(1, 1.), (2, 1.)]), 5., 0.),
            (BTreeMap::from([(2, 1.), (3, 1.)]), 7., 0.),
            (
                BTreeMap::from([(0, 1.), (1, 1.), (2, 1.), (3, 1.)]),
                10.,
                0.,
            ),
        ];
        let (mut rows, col_rows) = compact_constraints(equations.clone(), 4);
        let mut state = Markowitz::new(&rows, col_rows);
        let pivots = state.eliminate(&mut rows)?;
        assert_eq!(&pivots[..3], &[(0, 0, 1.), (1, 1, 1.), (2, 2, 1.)]);
        assert_eq!(state.col_deg, [0; 4]);
        assert_eq!(
            check_constraints(equations, 4, 0..4, true)?,
            [1., 2., 3., 4.]
        );
        Ok(())
    }

    #[test]
    fn constraint_markowitz_preserves_unit_differences_in_large_slopes() {
        let m = 2_f64.powi(50);
        // In both systems the unit difference leaves x dependent on a free slope.
        for equations in [
            vec![
                (BTreeMap::from([(0, 8.), (1, m), (2, m + 1.)]), 8., 0.),
                (BTreeMap::from([(1, m), (2, m)]), 0., 0.),
            ],
            vec![
                (BTreeMap::from([(0, 1024.), (1, 1.), (2, m)]), 3., 0.),
                (BTreeMap::from([(0, 2048.), (1, 1.), (2, m + 1.)]), 5., 0.),
            ],
        ] {
            assert_eq!(
                check_constraints(equations, 80, 0..1, true).unwrap_err(),
                error("underdetermined jump state")
            );
        }
    }

    #[test]
    fn constraint_markowitz_rejects_roundoff_pivot_in_dependent_block() {
        let equations = [[3., -1., -2.], [4., -1., -3.], [3., -2., -1.]]
            .into_iter()
            .map(|row| (row.into_iter().enumerate().collect(), 0., 0.))
            .collect();
        // The common offset is free. Only the three block columns are required.
        assert_eq!(
            check_constraints(equations, 80, 0..3, true).unwrap_err(),
            error("underdetermined jump state")
        );
    }

    #[test]
    fn constraint_markowitz_retires_a_cancelled_row_before_its_singleton_pivot() -> Result<()> {
        // This difference survives the entry cutoff but the whole row
        // has fallen below the threshold relative to its initial norm.
        let equations = vec![
            (BTreeMap::from([(0, 1.), (1, 1.)]), 0., 0.),
            (BTreeMap::from([(0, 1.), (1, 1. + 8. * ROUND_OFF)]), 0., 0.),
        ];
        let (mut rows, col_rows) = compact_constraints(equations, 2);
        let mut state = Markowitz::new(&rows, col_rows);
        assert_eq!(state.eliminate(&mut rows)?, [(0, 0, 1.)]);
        assert_eq!(state.active_row, [false, false]);
        assert_eq!(state.active_col, [false, true]);
        assert_eq!(state.col_deg, [0, 0]);
        Ok(())
    }

    #[test]
    fn constraint_markowitz_rejects_weak_leaves_and_pivots() -> Result<()> {
        let tiny = 2_f64.powi(-44);
        let mut equations = vec![(BTreeMap::from([(0, tiny), (1, 1.)]), 2. + tiny, 0.)];
        // The only singleton column is too weak to peel.
        equations.push((BTreeMap::from([(1, 1.), (2, 1.)]), 5., 0.));
        equations.push((BTreeMap::from([(1, 1.), (2, -1.)]), -1., 0.));
        let (rows, col_rows) = compact_constraints(equations.clone(), 3);
        assert_eq!(
            Markowitz::new(&rows, col_rows).select(&rows),
            Some((1, 2, 1.))
        );
        assert_eq!(check_constraints(equations, 3, 0..3, true)?, [1., 2., 3.]);

        // Near-singular block with equal structural scores. Pivot on
        // column 1 first and recover the small difference exactly.
        let equations = vec![
            (BTreeMap::from([(0, tiny), (1, 1.)]), 2. + tiny, 0.),
            (
                BTreeMap::from([(0, 2. * tiny), (1, 1.)]),
                2. + 2. * tiny,
                0.,
            ),
        ];
        let (rows, col_rows) = compact_constraints(equations.clone(), 2);
        assert_eq!(
            Markowitz::new(&rows, col_rows).select(&rows),
            Some((0, 1, 1.))
        );
        assert_eq!(check_constraints(equations, 2, 0..2, true)?, [1., 2.]);
        Ok(())
    }

    #[test]
    fn constraint_gauges_and_verification_match_reference() -> Result<()> {
        // Two free gauges cancel in x[0], but x[1] still depends on both.
        let gauges = vec![
            (
                BTreeMap::from([(0, 1.), (1, -1.), (2, -2.), (3, 3.)]),
                0.,
                0.,
            ),
            (BTreeMap::from([(1, 1.), (2, 2.), (3, -3.)]), 5., 0.),
        ];
        assert_eq!(check_constraints(gauges.clone(), 4, 0..1, true)?, [5.]);
        assert_eq!(
            check_constraints(gauges, 4, 1..2, false).unwrap_err(),
            error("underdetermined jump state")
        );
        let mut conflicting = vec![
            (BTreeMap::from([(0, 1.)]), 1., 0.),
            (BTreeMap::from([(0, 1.)]), 2., 0.),
        ];
        assert_eq!(
            check_constraints(conflicting.clone(), 1, 0..1, true).unwrap_err(),
            error("incompatible charge and algebraic constraints")
        );
        assert_eq!(
            check_constraints(conflicting.clone(), 1, 0..1, false)?,
            [2.]
        );
        conflicting[0].2 = 1.;
        assert_eq!(check_constraints(conflicting, 1, 0..1, true)?, [2.]);
        Ok(())
    }

    #[test]
    fn constraint_independent_solves_match_reference_at_one_and_twenty_workers() -> Result<()> {
        // Dispatch independent systems through the worker pool. Rotate
        // the rows to exercise different pivot swaps with the same sparsity.
        let run = |workers| -> Result<_> {
            let mut results = vec![Vec::new(); 40];
            parallel(&mut results, workers, 1, |i, bits| {
                let n = 23;
                let mut equations = Vec::new();
                for j in 0..n {
                    let row = BTreeMap::from([
                        (j, 4.5),
                        ((j + 1) % n, -1.1),
                        ((j + 7) % n, 0.3),
                        ((j + 13) % n, -0.5),
                    ]);
                    equations.push((row, (i + j + 1) as f64 / 7., 0.));
                }
                equations.rotate_left(i % n);
                let x = check_constraints(equations, n, 0..n, true)?;
                *bits = x.into_iter().map(f64::to_bits).collect();
                Ok(())
            })?;
            Ok(results)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn constraint_sparse_rectangular_8000_columns() -> Result<()> {
        // Each column has just three incident rows, even though a full
        // scan would visit thousands of unrelated equations per pivot.
        let columns = 8000;
        let half = columns / 2;
        let mut equations = Vec::with_capacity(3 * half);
        for j in 0..half {
            let k = j + half;
            equations.push((BTreeMap::from([(j, 2.), (k, 1.)]), 4., 0.));
            equations.push((BTreeMap::from([(j, 1.), (k, -1.)]), -1., 0.));
            equations.push((BTreeMap::from([(j, 1.), (k, 0.5)]), 2., 0.));
        }
        let x = constrained_solution(equations, columns, 0..columns, true)?;
        assert_eq!(x.len(), columns);
        assert!(x[..half].iter().all(|&v| v == 1.));
        assert!(x[half..].iter().all(|&v| v == 2.));
        Ok(())
    }

    #[test]
    fn constraint_markowitz_capacitive_dac_hubs() -> Result<()> {
        let columns = 20_000;
        let mut cap = Matrix::new(columns);
        for j in 0..columns {
            cap.add(j, j, 2.);
        }
        let mut couple = |a, b, c: f64| {
            cap.add(a, a, c);
            cap.add(b, b, c);
            cap.add(a, b, -c);
            cap.add(b, a, -c);
        };
        couple(0, 1, 0.5);
        // Each hub drives 1000 leaf pairs. Cross-couple the two banks
        // and extend the leaves with short chains of parasitic nodes.
        for i in 0..1000 {
            let a = 2 + 4 * i;
            couple(0, a, 1.);
            couple(a, a + 1, 0.5);
            couple(1, a + 2, 1.);
            couple(a + 2, a + 3, 0.5);
            couple(a + 1, a + 3, 0.25);
        }
        for j in 4002..columns {
            couple(j - 4000, j, 0.25);
        }
        let expected: Vec<_> = (0..columns).map(|j| (j % 31) as f64 / 16. - 1.).collect();
        let equations: Vec<_> = cap
            .rows()
            .zip(cap.product(&expected))
            .map(|(row, b)| (row.iter().copied().collect(), b, 1e-12))
            .collect();
        let (mut rows, col_rows) = compact_constraints(equations.clone(), columns);
        assert!(col_rows[0].len() > 1000 && col_rows[1].len() > 1000);
        let pivots = Markowitz::new(&rows, col_rows).eliminate(&mut rows)?;
        assert_eq!(pivots.len(), columns);
        let total_entries_remaining: usize = rows.iter().map(|r| r.0.len()).sum();
        assert!(
            total_entries_remaining < 200_000,
            "{total_entries_remaining}"
        );
        let retained_slots: usize = rows.iter().map(|r| r.0.capacity()).sum();
        assert!(retained_slots < 400_000, "{retained_slots}");
        let x = constrained_solution(equations, columns, 0..columns, true)?;
        assert_eq!(x.len(), columns);
        let max_abs_err = x
            .iter()
            .zip(expected)
            .map(|(a, b)| (a - b).abs())
            .fold(0_f64, f64::max);
        assert!(max_abs_err < 1e-10, "{max_abs_err}");
        Ok(())
    }

    #[test]
    fn jump_requires_unique_states_but_allows_free_slopes() -> Result<()> {
        // x = u + 2v and u + 2v = 3 fix x without fixing u or v.
        let solve = |weight: f64| {
            check_constraints(
                vec![
                    (BTreeMap::from([(0, 1.), (1, -1.), (2, -weight)]), 0., 0.),
                    (BTreeMap::from([(1, 1.), (2, 2.)]), 3., 0.),
                ],
                3,
                0..1,
                true,
            )
        };
        assert_eq!(solve(2.)?, [3.]);
        assert!(solve(2.001).is_err());
        Ok(())
    }

    #[test]
    fn jump_keeps_unit_dependence_next_to_large_slope_coefficients() -> Result<()> {
        let m = 2_f64.powi(50);
        for delta in [0., 1.] {
            // Both systems leave x = 3 + delta*v with v free. The first
            // subtracts the large terms in back substitution, the second
            // during elimination of u.
            let back = check_constraints(
                vec![
                    (BTreeMap::from([(0, 1.), (1, -1.), (2, -m - delta)]), 0., 0.),
                    (BTreeMap::from([(1, 1.), (2, m)]), 3., 0.),
                ],
                3,
                0..1,
                true,
            );
            let forward = check_constraints(
                vec![
                    (BTreeMap::from([(0, 1.), (1, 1.), (2, m)]), 3., 0.),
                    (BTreeMap::from([(0, 1.), (2, m + delta)]), 0., 0.),
                ],
                3,
                1..2,
                true,
            );
            for result in [back, forward] {
                if delta == 0. {
                    assert_eq!(result?, [3.]);
                } else {
                    assert!(result.unwrap_err().to_string().contains("underdetermined"));
                }
            }
        }
        Ok(())
    }

    fn assert_inconsistent<const N: usize>(rows: [[f64; N]; N], b: [f64; N]) {
        let mut a = Matrix::new(N);
        for (i, row) in rows.iter().enumerate() {
            for (j, &v) in row.iter().enumerate() {
                a.add(i, j, v);
            }
        }
        a.freeze();
        let csc = Csc::from(&a);
        use crate::sparse_lu::{GpLu, SparseLuBackend};
        let pattern = CscPattern::from_matrix(&a).unwrap().pattern;
        let mut lu = GpLu::analyze(&pattern).unwrap();
        if lu.factor(&csc.values).is_ok() {
            let eta = lu.solve_with_refinement(
                &pattern,
                &csc.values,
                &b,
                &mut [0.; N],
                &mut [0.; N],
                &mut [0.; N],
            );
            assert!(eta.is_infinite());
        }
        for workers in [1, 20] {
            for (backend, scaled) in [
                (Backend::Auto, false),
                (Backend::Auto, true),
                (Backend::Sparse, true),
            ] {
                let err = Factorization::with_pivoting(&a, &backend, workers, scaled)
                    .and_then(|mut f| f.solve(&a, &b))
                    .unwrap_err();
                assert!(err.to_string().contains("singular"), "{backend:?}: {err}");
            }
            let mut f = SparseFactor::analyze(&a).unwrap();
            let err = f
                .factor_csc(&csc.values)
                .and_then(|()| f.solve_csc(&a, &csc.values, &b, workers))
                .unwrap_err();
            assert!(err.to_string().contains("singular"), "{err}");
        }
    }

    #[test]
    fn many_opposite_leaf_updates_trigger_both_star_checks() -> Result<()> {
        let mut a = Matrix::new(33);
        let tiny = 2_f64.powi(-39);
        a.add(0, 0, tiny);
        for i in 1..33 {
            a.add(i, i, 1.);
            a.add(0, i, 1.);
            a.add(i, 0, if i <= 16 { 1. } else { -1. });
        }
        assert!(tiny > rank_threshold(a.dim()));
        let direct = Lu::new(&a, true)?;
        assert!(matches!(direct, Lu::Star(_)) && direct.rank_warning(a.dim()));
        for num_workers in [1, 20] {
            let f = Factorization::new(
                &a,
                &Backend::Schur {
                    border: vec![0],
                    num_workers,
                },
            )?;
            let Factors::Star(star) = f.factors else {
                panic!("expected a Schur star")
            };
            assert!(star.pivot.abs() <= rank_threshold(a.dim()) * star.rail_scale);
        }
        Ok(())
    }

    #[test]
    fn star_tracks_cancellation_inside_a_port() -> Result<()> {
        let mut a = Matrix::new(3);
        a.add(0, 0, f64::EPSILON);
        a.add(0, 1, 1.);
        for j in 0..3 {
            a.add(1, j, 1.);
        }
        a.add(2, 0, 1.);
        a.add(2, 2, 1.);
        let f = Factorization::new(
            &a,
            &Backend::Schur {
                border: vec![0],
                num_workers: 20,
            },
        )?;
        let Factors::Star(star) = f.factors else {
            panic!("expected a Schur star");
        };
        assert_eq!(star.aggregates[0].value, 0.);
        assert!(star.rail_scale >= 2.);
        Ok(())
    }

    #[test]
    fn bordered_detects_cancelled_column_with_intact_rows() -> Result<()> {
        // Eliminating node 2 leaves [[tiny, 1], [0, 2]]. Both rows and
        // the small interface LU clear their individual rank screens.
        let mut a = Matrix::new(64);
        let tiny = 2_f64.powi(-41);
        a.add(0, 0, 1. + tiny);
        a.add(0, 1, 1.);
        a.add(1, 0, 1.);
        a.add(1, 1, 2.);
        a.add(0, 2, 1.);
        a.add(1, 2, 1.);
        a.add(2, 0, 1.);
        for i in 2..a.dim() {
            a.add(i, i, 1.);
        }
        for num_workers in [1, 20] {
            let f = Factorization::new(
                &a,
                &Backend::Schur {
                    border: vec![0, 1],
                    num_workers,
                },
            )?;
            let Factors::Bordered(f) = f.factors else {
                panic!("expected a bordered factor")
            };
            assert!(!f.interface.rank_warning(f.border.len()));
            assert!(f.rank_warning);
        }
        Ok(())
    }

    fn weakly_grounded_pair_with_load() -> Matrix {
        let mut a = Matrix::new(3);
        a.add(0, 0, 3.);
        a.add(0, 1, -3.);
        a.add(1, 0, -3.);
        a.add(1, 1, 3. + 2_f64.powi(-51));
        a.add(2, 0, -1.);
        a.add(2, 2, 1.);
        a.freeze();
        a
    }

    #[test]
    fn one_way_load_prevents_weak_reference_exemption() -> Result<()> {
        let a = weakly_grounded_pair_with_load();
        let b = [1., -1., 0.];
        // A common shift can satisfy the load and still pass the residual check.
        let mut shifted = [0.5, 1. / 6., 0.5];
        assert!(a.backward_error(&shifted, &b) <= f64::EPSILON);
        let err = verify_live(&a, &b, &mut shifted).unwrap_err();
        assert!(err.to_string().contains("singular"), "{err}");

        let run = |workers| -> Result<_> {
            let mut errors = Vec::new();
            let schur = (0..a.dim()).map(|i| Backend::Schur {
                border: vec![i],
                num_workers: workers,
            });
            for backend in [Backend::Auto, Backend::Sparse].into_iter().chain(schur) {
                let mut f = Factorization::with_workers(&a, &backend, workers)?;
                let err = f.solve(&a, &b).unwrap_err();
                assert!(err.to_string().contains("singular"), "{backend:?}: {err}");
                errors.push(err.to_string());
            }
            Ok(errors)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn reference_restoration_tracks_live_csc_couplings() -> Result<()> {
        let a = weakly_grounded_pair_with_load();
        let b = [1., -1., 0.];
        let run = |workers| -> Result<_> {
            let mut f = SparseFactor::analyze(&a)?;
            let mut values = Csc::from(&a).values;
            let load = f.csr_to_csc()[a.slot(2, 0)];
            values[load] = 0.;
            f.factor_csc(&values)?;
            let isolated = f.solve_csc(&a, &values, &b, workers)?;
            assert!((isolated[0] - 1. / 3.).abs() <= f64::EPSILON);
            assert_eq!(isolated[1..], [0., 0.]);

            values[load] = -1.;
            f.refactor_csc(&values)?;
            let err = f.solve_csc(&a, &values, &b, workers).unwrap_err();
            assert!(err.to_string().contains("singular"), "{err}");

            // With a strong shunt the same load needs no rank exemption.
            values[f.csr_to_csc()[a.slot(1, 1)]] = 4.;
            f.refactor_csc(&values)?;
            let loaded = f.solve_csc(&a, &values, &b, workers)?;
            for (&v, expected) in loaded.iter().zip([1. / 3., 0., 1. / 3.]) {
                assert!((v - expected).abs() <= f64::EPSILON, "{loaded:?}");
            }
            Ok(isolated
                .into_iter()
                .chain(loaded)
                .map(f64::to_bits)
                .collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    fn weak_pair_with_padding(n: usize, connect: bool) -> (Matrix, Vec<f64>) {
        let mut a = Matrix::new(n);
        let mut b = vec![1.; n];
        b[..3].copy_from_slice(&[0.7, -0.7, 0.3]);
        let t = 1e-9;
        a.add(0, 0, 3. + t);
        a.add(0, 1, -3.);
        a.add(1, 0, -3.);
        a.add(1, 1, 3.);
        a.add(0, 2, -t);
        a.add(2, 0, -t);
        a.add(2, 2, 1. + t);
        for i in 3..n {
            a.add(i, i, 1.);
            if connect {
                // Keep the 1 V loads in the same BTF block at fixed bias.
                a.add(i, i, 0.125);
                a.add(i, 2, -0.125);
                a.add(2, i, -0.125);
                a.add(2, 2, 0.125);
                b[i] += 0.125 * 0.7;
                b[2] -= 0.125 * 0.7;
            }
        }
        a.freeze();
        (a, b)
    }

    #[test]
    fn weak_tie_rank_is_independent_of_disconnected_padding() -> Result<()> {
        let (a, b) = weak_pair_with_padding(4096, false);
        let run = |workers| -> Result<_> {
            let mut f = Factorization::with_workers(&a, &Backend::Sparse, workers)?;
            let x = f.solve_checked(&a, &b)?.0;
            for (&v, expected) in x.iter().zip([0.3, 1. / 15., 0.3]) {
                assert!((v - expected).abs() < 1e-7, "{v}");
            }
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    fn permuted_weak_tie(p: [usize; 4], t: f64, s: f64) -> Matrix {
        let original = weak_tie_matrix(t, s);
        let mut a = Matrix::new(4);
        for (i, &row) in p.iter().enumerate() {
            for (j, &col) in p.iter().enumerate() {
                a.add(i, j, original.get(row, col));
            }
        }
        a.freeze();
        a
    }

    fn all_orders() -> impl Iterator<Item = [usize; 4]> {
        (0..4).flat_map(|i| {
            (0..4).filter(move |&j| j != i).flat_map(move |j| {
                (0..4)
                    .filter(move |&k| k != i && k != j)
                    .map(move |k| [i, j, k, 6 - i - j - k])
            })
        })
    }

    #[test]
    fn quiescent_weak_tie_is_independent_of_node_order() -> Result<()> {
        use crate::sparse_lu::{GpLu, SparseLuBackend};
        for p in all_orders() {
            let anchor = p.iter().position(|&i| i == 2).unwrap();
            for (t, s, drive) in [
                (1e-9, 1e-6, 0.7),
                (1e-9, 1e-7, 1.),
                (1e-9, 1e-7, 0.7),
                (1e-9, 1e-9, 1.),
                (1e-9, 1e-8, 0.7),
                (2_f64.powi(-30), 2_f64.powi(-23), 0.7),
                (2_f64.powi(-30), 2_f64.powi(-30), 0.7),
                (1e-9, 1e-9, 0.7),
            ] {
                let a = permuted_weak_tie(p, t, s);
                let b = p.map(|i| [0., 0., drive, -drive][i]);
                let expected = p.map(|i| [0., 0., 0., -drive / 3.][i]);
                let pattern = CscPattern::from_matrix(&a)?.pattern;
                let values = Csc::from(&a).values;
                let run = |num_workers| -> Result<_> {
                    let mut bits = Vec::new();
                    let mut check = |x: Vec<f64>| {
                        for (&actual, target) in x.iter().zip(expected) {
                            assert!((actual - target).abs() < 1e-12, "{p:?} {t:e} {s:e} {x:?}");
                        }
                        bits.extend(x.iter().map(|v| v.to_bits()));
                    };
                    for backend in [
                        Backend::Auto,
                        Backend::Sparse,
                        Backend::Schur {
                            border: vec![anchor],
                            num_workers,
                        },
                    ] {
                        let mut f = Factorization::with_workers(&a, &backend, num_workers)?;
                        check(
                            f.solve_checked(&a, &b)
                                .unwrap_or_else(|e| panic!("{p:?} {t:e} {s:e} {backend:?} {e}"))
                                .0,
                        );
                    }
                    let mut lu = SparseFactor::analyze(&a)?;
                    lu.factor_csc(&values)?;
                    check(lu.solve_csc(&a, &values, &b, num_workers)?);
                    let mut gp = GpLu::analyze(&pattern)?;
                    gp.factor(&values)?;
                    let mut x = vec![0.; 4];
                    let eta = gp.solve_with_refinement(
                        &pattern,
                        &values,
                        &b,
                        &mut x,
                        &mut [0.; 4],
                        &mut [0.; 4],
                    );
                    assert!(eta <= BACKWARD_LIMIT, "{p:?} {t:e} {s:e} GP {x:?}");
                    check(x);
                    Ok(bits)
                };
                assert_eq!(run(1)?, run(20)?);
            }
        }
        Ok(())
    }

    #[test]
    fn panel_bdf_workspace_matches_fresh_solves_at_one_and_twenty_threads() -> Result<()> {
        // Enough independent two-column blocks for parallel panel updates.
        // Vary G + kC in one column, including two successive stamps that
        // need weighted matching and a return to independent column maxima.
        let n = 33 * 1024;
        let mut base = Matrix::new(n);
        for j in (0..n).step_by(2) {
            base.add(j, j, 4.);
            base.add(j + 1, j, 2.);
            base.add(j, j + 1, 1.);
            base.add(j + 1, j + 1, 4.);
        }
        base.freeze();
        let run = |workers, reuse| -> Result<Vec<u64>> {
            let mut a = base.clone();
            let mut f = Factorization::with_workers(&a, &Backend::Sparse, workers)?;
            let lu = f.sparse_numeric().unwrap();
            assert!(!lu.is_compact());
            let buffers = (
                lu.values.as_ptr(),
                lu.changed_columns.as_ptr(),
                lu.work.as_ptr(),
            );
            let mut rhs = vec![0.7; n];
            let mut x = Vec::new();
            let mut trace = Vec::new();
            for k in [3., 3.5, 1., 1.5, 4., 3.75] {
                *a.checked_entry_mut(0, 0).unwrap() = k;
                rhs[1] = -0.3 * k;
                if reuse {
                    let lu = f.sparse_numeric().unwrap();
                    let partial = lu.backend.can_refresh_columns();
                    assert!(lu.update_linear(&a)?);
                    assert_eq!(lu.backend.can_refresh_columns(), k >= 2.);
                    if partial {
                        assert_eq!(lu.changed_columns, [0]);
                    }
                    assert_eq!(
                        buffers,
                        (
                            lu.values.as_ptr(),
                            lu.changed_columns.as_ptr(),
                            lu.work.as_ptr()
                        )
                    );
                } else {
                    f = Factorization::with_workers(&a, &Backend::Sparse, workers)?;
                }
                x = f.solve_checked_into(&a, &rhs, x)?.0;
                trace.push(
                    f.sparse_numeric()
                        .unwrap()
                        .stats()
                        .min_pivot_ratio
                        .to_bits(),
                );
                trace.push(a.backward_error(&x, &rhs).to_bits());
                trace.extend(x.iter().map(|x| x.to_bits()));
            }
            Ok(trace)
        };
        let expected = run(1, false)?;
        assert_eq!(expected, run(20, false)?);
        assert_eq!(expected, run(1, true)?);
        assert_eq!(expected, run(20, true)?);
        Ok(())
    }

    #[test]
    fn block_slot_checks_structure_and_matching_but_refreshes_scales() -> Result<()> {
        let mut slot = PlanSlot::default();
        for (columns, values, hit) in [
            ([0, 1, 0, 1], [4., 1., 1., 5.], false),
            ([0, 1, 0, 1], [9., 2., 1., 3.], true),
            ([0, 1, 0, 1], [1., 9., 4., 1.], false),
            ([0, 1, 0, 0], [1., 9., 4., 0.], false),
            ([1, 1, 0, 1], [0., 9., 4., 1.], false),
        ] {
            let mut a = Matrix::new(2);
            for (s, (j, v)) in columns.into_iter().zip(values).enumerate() {
                a.add(s / 2, j, v);
            }
            let previous = slot.symbolic.clone();
            let mut cached = SparseFactor::analyze_with(&a, &mut slot)?;
            assert_eq!(
                hit,
                previous.is_some_and(|p| Arc::ptr_eq(&p, slot.symbolic.as_ref().unwrap()))
            );
            let solve = |lu: &mut SparseFactor| -> Result<_> {
                lu.factor(&a)?;
                let mut x = [0.7, -0.3];
                lu.solve(&mut x, &mut [0.; 2]);
                Ok(x.map(f64::to_bits))
            };
            assert_eq!(solve(&mut cached)?, solve(&mut SparseFactor::analyze(&a)?)?);
        }
        Ok(())
    }

    #[test]
    fn compact_linear_refresh_rechecks_matching_and_reloads_after_failure() -> Result<()> {
        // The leading block is [[k, 1], [2, 4]]. Below k=2 the
        // independent column maxima no longer certify the diagonal.
        for n in [64, 65] {
            let mut a = Matrix::new(n);
            for i in 0..n {
                a.add(i, i, 4.);
            }
            a.add(0, 1, 1.);
            a.add(1, 0, 2.);
            a.freeze();
            let mut f = SparseFactor::analyze(&a)?;
            f.set_workers(20);
            assert!(f.is_compact());
            f.factor(&a)?;
            for k in [3., 3.5, 1., 4., 5.] {
                *a.checked_entry_mut(0, 0).unwrap() = k;
                let partial = f.backend.can_refresh_columns();
                assert!(f.update_linear(&a)?);
                if partial {
                    assert_eq!(f.changed_columns, [0]);
                }
                assert_eq!(f.backend.can_refresh_columns(), k >= 2.);
                let mut rhs = vec![1.; n];
                let (fresh, _) = solve(&a, &rhs, &Backend::Sparse)?;
                f.solve(&mut rhs, &mut vec![0.; n]);
                assert!(rhs
                    .iter()
                    .zip(fresh)
                    .all(|(x, y)| x.to_bits() == y.to_bits()));
            }
            // The optimal assignment swaps at k < 0.5. A rejected
            // rematch cannot hit, even with an identical raw stamp.
            *a.checked_entry_mut(0, 0).unwrap() = 0.25;
            assert!(!f.update_linear(&a)?);
            assert!(!f.same_values(&a));
            *a.checked_entry_mut(0, 0).unwrap() = 5.;
            assert!(f.update_linear(&a)?);
            assert_eq!(f.stats().factor_calls, 2);
            assert!(f.same_values(&a));
            f.invalidate_numeric();
            assert!(!f.same_values(&a));
        }
        Ok(())
    }

    #[test]
    fn linear_refactor_rechecks_weak_ties_after_a_strong_stamp() -> Result<()> {
        let strong = weak_tie_matrix(1., 1.);
        let weak = weak_tie_matrix(2_f64.powi(-30), 2_f64.powi(-23));
        let rhs = [0., 0., 0.7, -0.7];
        let mut f = Factorization::with_workers(&strong, &Backend::Sparse, 20)?;
        f.solve_checked(&strong, &rhs)?;
        for a in [&weak, &strong, &weak] {
            let sparse = f.sparse_numeric().unwrap();
            assert!(sparse.update_linear(a)?);
            let (x, _) = f.solve_checked(a, &rhs)?;
            let (fresh, _) = solve(a, &rhs, &Backend::Sparse)?;
            assert!(x.iter().zip(fresh).all(|(v, w)| v.to_bits() == w.to_bits()));
        }
        Ok(())
    }

    #[test]
    fn weak_tie_rejects_active_drift_and_floating_blocks_in_every_order() {
        let t = 2_f64.powi(-30);
        let s = 2_f64.powi(-23);
        let net = 2_f64.powi(-43);
        let wrong = (net / s) * (4. / 3.);
        for p in all_orders() {
            let a = permuted_weak_tie(p, t, s);
            let b = p.map(|i| [0., 0., -1024. + net, 1024.][i]);
            let mut x = p.map(|i| [wrong, wrong, wrong, wrong + 1024. / 3.][i]);
            assert!(verify_live(&a, &b, &mut x).is_err(), "{p:?}");
            for backend in [Backend::Auto, Backend::Sparse] {
                let (v, _) =
                    solve(&a, &b, &backend).unwrap_or_else(|e| panic!("{p:?} {backend:?} {e}"));
                for (i, &node) in p.iter().enumerate() {
                    if node != 3 {
                        assert!((v[i] - net / s).abs() < 1e-6 * net / s, "{p:?} {v:?}");
                    }
                }
            }
            let floating = permuted_weak_tie(p, t, 0.);
            assert!(
                verify_live(&floating, &[0.; 4], &mut [0.; 4]).is_err(),
                "{p:?}"
            );
            for backend in [Backend::Auto, Backend::Sparse] {
                assert!(solve(&floating, &[0.; 4], &backend).is_err(), "{p:?}");
            }
        }
    }

    #[test]
    fn weak_tie_follows_active_pair() -> Result<()> {
        let t = 2_f64.powi(-30);
        let s = 2_f64.powi(-23);
        let a = weak_tie_matrix(t, s);
        let net = 2_f64.powi(-43);
        // Summing KCL leaves s*x[2] = net. No current crosses the tie.
        let target = net / s;
        let b = [0., 0., -1024. + net, 1024.];
        let wrong = target * (4. / 3.);
        let mut x = [wrong, wrong, wrong, wrong + b[3] / 3.];
        let mut r = [0.; 4];
        assert!(a.residual_check(&x, &b, Some(&mut r), |_, v| v, 1).eta < REFINEMENT_GATE);
        assert_eq!(&r[..2], &[0., 0.]);
        assert_ne!(r[2] + r[3], 0.);
        assert!(verify_live(&a, &b, &mut x).is_err());

        use crate::sparse_lu::{GpLu, SparseLuBackend};
        let pattern = CscPattern::from_matrix(&a)?.pattern;
        let values = Csc::from(&a).values;
        let mut gp = GpLu::analyze(&pattern)?;
        gp.factor(&values)?;
        let run = |workers| -> Result<_> {
            let mut bits = Vec::new();
            // Moving the small net current between the two driven rows
            // changes whether refinement improves the backward error.
            for b in [
                b,
                [0., 0., 1024., -1024. + net],
                [0., 0., 1000., -1000. + net],
            ] {
                let mut check = |x: Vec<f64>| {
                    for v in &x[..3] {
                        assert!((v - target).abs() < 1e-6 * target, "{b:?} {x:?}");
                    }
                    bits.extend(x.into_iter().map(f64::to_bits));
                };
                for backend in [
                    Backend::Auto,
                    Backend::Sparse,
                    Backend::Schur {
                        border: vec![2],
                        num_workers: workers,
                    },
                ] {
                    let mut f = Factorization::with_workers(&a, &backend, workers)?;
                    check(f.solve_checked(&a, &b)?.0);
                }
                let mut lu = SparseFactor::analyze(&a)?;
                lu.factor_csc(&values)?;
                check(lu.solve_csc(&a, &values, &b, workers)?);
                let mut x = vec![0.; 4];
                let eta = gp.solve_with_refinement(
                    &pattern,
                    &values,
                    &b,
                    &mut x,
                    &mut [0.; 4],
                    &mut [0.; 4],
                );
                assert!(eta <= BACKWARD_LIMIT);
                check(x);
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn weak_tie_distinguishes_net_current_from_active_pair_roundoff() -> Result<()> {
        // Two islands follow opposite ends of a driven resistor. The
        // 256 V island must not set the relative tolerance of the 0 V one.
        let t = 2_f64.powi(-30);
        let s = 2_f64.powi(-23);
        let mut a = Matrix::new(6);
        for (i, j, g) in [(0, 1, 3.), (0, 2, t), (2, 3, 3.), (3, 4, t), (4, 5, 3.)] {
            a.add(i, i, g);
            a.add(j, j, g);
            a.add(i, j, -g);
            a.add(j, i, -g);
        }
        a.add(2, 2, s);
        a.freeze();
        // Only the first island sits at virtual ground. The second
        // must retain the full drop after a non-binary drive.
        for backend in [Backend::Auto, Backend::Sparse] {
            let (v, _) = solve(&a, &[0., 0., -0.7, 0.7, 0., 0.], &backend)?;
            for (&actual, target) in v.iter().zip([0., 0., 0., 0.7 / 3., 0.7 / 3., 0.7 / 3.]) {
                assert!((actual - target).abs() < 1e-12, "{backend:?} {v:?}");
            }
        }
        let mut x = [0., 0., 0., 256., 256., 256.];
        let ulp = 2_f64.powi(-43);
        // Equal and opposite residuals change only the resistor drop.
        let mut b = [0., 0., -768. - ulp, 768. + ulp, 0., 0.];
        verify_live(&a, &b, &mut x)?;
        // Leaving only row 3 in error shifts both references by ulp/s.
        // Neither the small island nor its immediate neighbor has a residual.
        b[2] = -768.;
        let mut residual = [0.; 6];
        a.residual_check(&x, &b, Some(&mut residual), |_, v| v, 1);
        assert_eq!(residual, [0., 0., 0., ulp, 0., 0.]);
        assert!(verify_live(&a, &b, &mut x).is_err());
        Ok(())
    }

    #[test]
    fn weak_tie_at_virtual_ground_survives_active_block_roundoff() -> Result<()> {
        let a = weak_tie_matrix(1e-9, 1.);
        let b = [0., 0., 0.7, -0.7];
        let expected = [0., 0., 0., -0.7 / 3.];
        let run = |num_workers| -> Result<_> {
            let mut bits = Vec::new();
            for backend in [
                Backend::Auto,
                Backend::Sparse,
                Backend::Schur {
                    border: vec![2],
                    num_workers,
                },
            ] {
                let mut f = Factorization::with_workers(&a, &backend, num_workers)?;
                let x = f.solve_checked(&a, &b)?.0;
                for (&v, target) in x.iter().zip(expected) {
                    assert!((v - target).abs() < 1e-14, "{x:?}");
                }
                bits.extend(x.into_iter().map(f64::to_bits));
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        // A tiny reference offset needs an absolute drift floor even
        // when propagating roundoff through the active pair.
        let mut near_zero = [1e-13, 1e-13, 1.2e-13, expected[3]];
        verify_live(&a, &b, &mut near_zero)?;
        Ok(())
    }

    #[test]
    fn weak_tie_drift_is_local_to_the_island() -> Result<()> {
        let (a, b) = weak_pair_with_padding(64, true);
        let mut x = vec![1.; a.dim()];
        x[..3].copy_from_slice(&[0.3, 1. / 15., 0.3]);
        verify_live(&a, &b, &mut x)?;
        x[0] += 0.01;
        x[1] += 0.01;
        assert!(a.backward_error(&x, &b) < BACKWARD_LIMIT);
        assert!(verify_live(&a, &b, &mut x).is_err());
        Ok(())
    }

    #[test]
    fn resolved_resistor_ties_survive_schur_warning() -> Result<()> {
        for t in [1e-7, 1e-8, 1e-9] {
            let mut a = Matrix::new(3);
            for (i, row) in [[3. + t, -3., -t], [-3., 3., 0.], [-t, 0., 1. + t]]
                .iter()
                .enumerate()
            {
                for (j, &v) in row.iter().enumerate() {
                    a.add(i, j, v);
                }
            }
            a.freeze();
            let b = [0.7, -0.7, 0.3];
            let run = |num_workers| -> Result<_> {
                let mut results = Vec::new();
                for backend in [
                    Backend::Auto,
                    Backend::Sparse,
                    Backend::Schur {
                        border: vec![2],
                        num_workers,
                    },
                ] {
                    let mut f = Factorization::with_workers(&a, &backend, num_workers)?;
                    results.push(f.solve_checked(&a, &b)?.0);
                }
                let mut sparse = SparseFactor::analyze(&a)?;
                let values = Csc::from(&a).values;
                sparse.factor_csc(&values)?;
                results.push(sparse.solve_csc(&a, &values, &b, num_workers)?);
                for x in &results {
                    for (&v, expected) in x.iter().zip([0.3, 1. / 15., 0.3]) {
                        assert!((v - expected).abs() < (1e-16 / t).max(2e-9), "{t:e} {x:?}");
                    }
                }
                Ok(results
                    .into_iter()
                    .flatten()
                    .map(f64::to_bits)
                    .collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(20)?);
            if t == 1e-9 {
                // Backward error alone misses a 10 mV common offset.
                let mut drifted = [0.31, 1. / 15. + 0.01, 0.3];
                assert!(a.backward_error(&drifted, &b) < BACKWARD_LIMIT);
                assert!(verify_live(&a, &b, &mut drifted).is_err());
            }
        }
        Ok(())
    }

    #[test]
    fn weak_tie_between_resistor_pairs_cannot_hide_local_offset() -> Result<()> {
        for power in [-47, -41, -40, -39] {
            let t = 2_f64.powi(power);
            check_weak_tie(t, t, 1.)?;
        }
        Ok(())
    }

    #[test]
    fn grounded_border_cannot_hide_a_weak_interior_reference() -> Result<()> {
        check_weak_tie(2_f64.powi(-41), 1., 1000.)?;
        check_weak_tie(2_f64.powi(-40), 1., 1000.)
    }

    #[test]
    fn sparse_schur_interface_checks_condition_above_pivot_cutoff() -> Result<()> {
        let n = DENSE_MAX + 2;
        let mut a = Matrix::new(n);
        // A well-grounded interior and a border containing a weak pair.
        // Neither interface row loses scale when forming the complement.
        for i in 0..n - 2 {
            a.add(i, i, 1.);
        }
        a.add(n - 2, n - 2, 3. + 2_f64.powi(-30));
        a.add(n - 2, n - 1, -3.);
        a.add(n - 1, n - 2, -3.);
        a.add(n - 1, n - 1, 3.);
        let mut b = vec![1.; n];
        b[n - 1] = -1.;
        let run = |num_workers| -> Result<_> {
            let backend = Backend::Schur {
                border: (1..n).collect(),
                num_workers,
            };
            let mut f = Factorization::new(&a, &backend)?;
            let Factors::Bordered(border) = &f.factors else {
                panic!("expected a Schur interface");
            };
            assert!(matches!(border.interface, Lu::Sparse(_)));
            assert!(!border.interface.rank_warning(n));
            assert!(border.rank_warning);
            let (x, _) = f.solve_checked(&a, &b)?;
            assert_eq!(x[n - 2], 0.);
            assert!((x[n - 1] + 1. / 3.).abs() < 1e-14);
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    fn weak_tie_matrix(t: f64, shunt: f64) -> Matrix {
        let mut a = Matrix::new(4);
        for (i, j, g) in [(0, 1, 3.), (2, 3, 3.), (0, 2, t)] {
            a.add(i, i, g);
            a.add(j, j, g);
            a.add(i, j, -g);
            a.add(j, i, -g);
        }
        a.add(2, 2, shunt);
        a.freeze();
        a
    }

    fn check_weak_tie(t: f64, shunt: f64, drive: f64) -> Result<()> {
        let a = weak_tie_matrix(t, shunt);
        let run = |num_workers| -> Result<_> {
            let mut errors = vec![];
            for border in [vec![2], vec![0, 1]] {
                let backend = Backend::Schur {
                    border,
                    num_workers,
                };
                let mut f = Factorization::with_workers(&a, &backend, num_workers)?;
                // The weak pair can be either an interior block or the interface.
                assert!(matches!(&f.factors, Factors::Bordered(b) if b.rank_warning));
                let err = f.solve(&a, &[drive, -drive, 1., -1.]).unwrap_err();
                assert!(err.to_string().contains("singular"), "{err}");
                errors.push(err.to_string());
            }
            Ok(errors)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn grounded_resistor_at_binary64_frontier() -> Result<()> {
        for power in [-45, -51] {
            check_grounded_resistor(1, power)?;
        }
        assert_inconsistent([[3., -3.], [-3., 3.]], [1., -1. + f64::EPSILON]);
        Ok(())
    }

    #[test]
    fn resolved_shunt_above_rank_threshold_in_either_node_order() -> Result<()> {
        for ground in [0, 1] {
            check_grounded_resistor(ground, -43)?;
            check_grounded_resistor(ground, -42)?;
            check_grounded_resistor(ground, -41)?;
            check_grounded_resistor(ground, -30)?;
        }
        Ok(())
    }

    fn check_grounded_resistor(ground: usize, power: i32) -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 3.);
        a.add(0, 1, -3.);
        a.add(1, 0, -3.);
        a.add(1, 1, 3.);
        a.add(ground, ground, 2_f64.powi(power));
        a.freeze();
        let rhs = [1., -1.];
        let run = |workers| -> Result<_> {
            let mut results = vec![];
            for backend in [
                Backend::Auto,
                Backend::Sparse,
                Backend::Schur {
                    border: vec![0],
                    num_workers: workers,
                },
                Backend::Schur {
                    border: vec![1],
                    num_workers: workers,
                },
            ] {
                let mut f = Factorization::with_workers(&a, &backend, workers)?;
                // A fallback pivot order can hide a false rank rejection.
                results.push(f.solve_checked(&a, &rhs)?.0);
                results.push(f.solve(&a, &rhs)?.0);
            }
            let mut f = SparseFactor::analyze(&a)?;
            let csc = Csc::from(&a);
            f.factor_csc(&csc.values)?;
            results.push(f.solve_csc(&a, &csc.values, &rhs, workers)?);
            use crate::sparse_lu::{GpLu, SparseLuBackend};
            let pattern = CscPattern::from_matrix(&a)?.pattern;
            let mut gp = GpLu::analyze(&pattern)?;
            gp.factor(&csc.values)?;
            let mut x = vec![0.; 2];
            let eta = gp.solve_with_refinement(
                &pattern,
                &csc.values,
                &rhs,
                &mut x,
                &mut [0.; 2],
                &mut [0.; 2],
            );
            assert!(eta <= f64::EPSILON);
            results.push(x);
            for x in &results {
                assert!(
                    (x[0] - x[1] - 1. / 3.).abs() < 1e-12 && x[ground].abs() < 1e-12,
                    "{ground} {power} {x:?}"
                );
            }
            Ok(results
                .into_iter()
                .flatten()
                .map(f64::to_bits)
                .collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn strong_path_to_a_voltage_constraint_is_not_a_weak_tie() {
        let mut a = Matrix::new(4);
        for i in 0..2 {
            a.add(i, i, 3.);
            a.add(i, i + 1, -3.);
            a.add(i + 1, i, -3.);
            a.add(i + 1, i + 1, 3.);
        }
        a.add(2, 3, 1.);
        a.add(3, 2, 1.);
        let referenced = restore_reference(&a, &[0.; 4], &mut [0.; 4]);
        assert!(referenced.iter().all(|&r| r == Reference::Ordinary));
    }

    #[test]
    fn unrelated_shunt_or_mna_row_does_not_hide_weak_reference() -> Result<()> {
        use crate::sparse_lu::{GpLu, SparseLuBackend};
        for mna in [false, true] {
            let mut a = Matrix::new(if mna { 4 } else { 3 });
            a.add(0, 0, 3. + 1e-12);
            a.add(0, 1, -3.);
            a.add(1, 0, -3.);
            a.add(1, 1, 3.);
            a.add(2, 2, 1.);
            if mna {
                a.add(2, 3, 1.);
                a.add(3, 2, 1.);
            }
            a.freeze();
            let b = &[1., -1., 2., 3.][..a.dim()];
            let run = |workers| -> Result<_> {
                let mut results = vec![];
                for backend in [Backend::Auto, Backend::Sparse] {
                    let mut f = Factorization::with_workers(&a, &backend, workers)?;
                    results.push(f.solve_checked(&a, b)?.0);
                }
                let mut f = SparseFactor::analyze(&a)?;
                let values = Csc::from(&a).values;
                assert!(f.map.plan.pattern.weak_reference_warning(
                    &values,
                    &mut f.work,
                    &mut [0.; 4]
                ));
                f.factor_csc(&values)?;
                results.push(f.solve_csc(&a, &values, b, workers)?);
                let pattern = &f.map.plan.pattern;
                let mut gp = GpLu::analyze(pattern)?;
                gp.factor(&values)?;
                let mut x = vec![0.; a.dim()];
                let eta = gp.solve_with_refinement(
                    pattern,
                    &values,
                    b,
                    &mut x,
                    &mut f.work,
                    &mut vec![0.; a.dim()],
                );
                assert!(eta <= f64::EPSILON);
                results.push(x);
                for x in &results {
                    assert_eq!(x[0], 0., "{x:?}");
                    assert!((x[1] + 1. / 3.).abs() < 1e-14, "{x:?}");
                    assert_eq!(x[2], if mna { 3. } else { 2. });
                }
                Ok(results
                    .into_iter()
                    .flatten()
                    .map(f64::to_bits)
                    .collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }

    #[test]
    fn independent_weak_shunts_have_separate_references() -> Result<()> {
        let mut a = Matrix::new(5);
        for (i, g) in [(0, 3.), (2, 7.)] {
            a.add(i, i, g);
            a.add(i, i + 1, -g);
            a.add(i + 1, i, -g);
            a.add(i + 1, i + 1, g + 2_f64.powi(-45));
        }
        a.add(4, 4, 1.);
        for num_workers in [1, 20] {
            let backend = Backend::Schur {
                border: vec![0, 2],
                num_workers,
            };
            let (x, _) = solve(&a, &[1., -1., 1., -1., 42.], &backend)?;
            for (&v, target) in x.iter().zip([1. / 3., 0., 1. / 7., 0., 42.]) {
                assert!((v - target).abs() < 1e-12, "{x:?}");
            }
        }
        Ok(())
    }

    #[test]
    fn balanced_current_splits_between_equal_weak_shunts() -> Result<()> {
        for power in [-45, -43] {
            let mut a = Matrix::new(2);
            for i in 0..2 {
                a.add(i, i, 3. + 2_f64.powi(power));
                a.add(i, 1 - i, -3.);
            }
            for backend in [Backend::Auto, Backend::Sparse] {
                let (x, _) = solve(&a, &[1., -1.], &backend)?;
                let expected = 1. / (6. + 2_f64.powi(power));
                assert!((x[0] - expected).abs() < 1e-14, "{backend:?} {x:?}");
                assert_eq!(x[0], -x[1]);
            }
        }
        Ok(())
    }

    #[test]
    fn weakly_grounded_chain_keeps_the_reference_voltage() -> Result<()> {
        let mut a = Matrix::new(3);
        for (i, g) in [(0, 3.), (1, 5.)] {
            a.add(i, i, g);
            a.add(i + 1, i + 1, g);
            a.add(i, i + 1, -g);
            a.add(i + 1, i, -g);
        }
        let rhs = [1., 0., -1.];
        for (ground, shunt) in [(2, 2_f64.powi(-45)), (1, 2_f64.powi(-49))] {
            let mut a = a.clone();
            a.add(ground, ground, shunt);
            for backend in [
                Backend::Auto,
                Backend::Sparse,
                Backend::Schur {
                    border: vec![1],
                    num_workers: 20,
                },
                Backend::Schur {
                    border: vec![0, 2],
                    num_workers: 20,
                },
            ] {
                let (x, _) = solve(&a, &rhs, &backend)
                    .map_err(|e| error(format!("{ground} {backend:?}: {e}")))?;
                let expected = [1. / 3. + 0.2, 0.2, 0.];
                for (&v, expected) in x.iter().zip(expected.map(|v| v - expected[ground])) {
                    assert!((v - expected).abs() < 1e-12, "{backend:?}: {x:?}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn grounded_chain_with_unequal_branches() -> Result<()> {
        let mut a = Matrix::new(3);
        let g = 2_f64.powi(-20);
        for (i, j, v) in [(0, 1, 3.), (1, 2, g)] {
            a.add(i, i, v);
            a.add(j, j, v);
            a.add(i, j, -v);
            a.add(j, i, -v);
        }
        a.add(2, 2, 2_f64.powi(-43));
        a.freeze();
        let run = |num_workers| -> Result<_> {
            let mut bits = vec![];
            for backend in [
                Backend::Auto,
                Backend::Sparse,
                Backend::Schur {
                    border: vec![0],
                    num_workers,
                },
                Backend::Schur {
                    border: vec![1],
                    num_workers,
                },
                Backend::Schur {
                    border: vec![2],
                    num_workers,
                },
            ] {
                for (rhs, expected) in [
                    ([1., -1., 0.], [1. / 3., 0., 0.]),
                    ([1., 0., -1.], [1. / g + 1. / 3., 1. / g, 0.]),
                ] {
                    let mut f = Factorization::with_workers(&a, &backend, num_workers)?;
                    let (x, _) = f
                        .solve(&a, &rhs)
                        .map_err(|e| error(format!("{backend:?} {rhs:?}: {e}")))?;
                    for (&v, target) in x.iter().zip(expected) {
                        assert!(
                            (v - target).abs() < 1e-12 * target.abs().max(1.),
                            "{backend:?} {x:?}"
                        );
                        bits.push(v.to_bits());
                    }
                }
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    fn asymmetric_access_block() -> (Matrix, [f64; 2]) {
        // A milliohm access path with an asymmetric controlled current
        // and a 4 pS shunt. Reciprocal reference restoration cannot apply.
        let mut a = Matrix::new(2);
        a.replace_row(0, vec![(0, 1000. + 4e-12), (1, -1000.)]);
        a.replace_row(1, vec![(0, -1001.), (1, 1001.)]);
        a.freeze();
        (a, [1., -1.001])
    }

    #[test]
    fn certify_csc_existing_preserves_candidate_and_skips_repeat_substitution() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 2.);
        a.add(1, 1, -4.);
        a.freeze();
        let mut f = Factorization::symbolic_sparse(&a, 1, &OnceLock::new())?;
        let lu = f.sparse_numeric().unwrap();
        let values = [2., -4.];
        let b = [2., 0.];
        lu.factor_csc(&values)?;
        // A one-ULP perturbation within the gate proves this checks the
        // supplied vector rather than replacing it with a fresh solution.
        let mut x = vec![1_f64.next_up(), -0.];
        lu.certify_csc_existing(&a, &values, &b, 1, &mut x, RankPolicy::Strict)?;
        assert!(crate::sparse_lu::same_stamp(&x, &[1_f64.next_up(), -0.]));
        x[0] = f64::NAN;
        assert!(lu
            .certify_csc_existing(&a, &values, &b, 1, &mut x, RankPolicy::Strict)
            .is_err());

        lu.solve_csc_into(&a, &values, &b, 1, &mut x, RankPolicy::InteriorNewton)?;
        lu.work.fill(f64::NAN);
        let strict = lu.solve_csc(&a, &values, &b, 20)?;
        assert!(crate::sparse_lu::same_stamp(&strict, &x));
        // A second substitution would have overwritten the solve workspace.
        assert!(lu.work.iter().all(|v| v.is_nan()));
        lu.solve_csc_into(&a, &values, &b, 1, &mut x, RankPolicy::InteriorNewton)?;
        let changed = lu.solve_csc(&a, &values, &[2., -0.], 1)?;
        assert!(crate::sparse_lu::same_stamp(&changed, &[1., 0.]));
        Ok(())
    }

    #[test]
    fn packed_live_rows_reuse_storage_and_filter_only_signed_zeros() {
        let mut a = Matrix::new(3);
        for i in 0..3 {
            for j in 0..3 {
                a.add(i, j, 1.);
            }
        }
        a.freeze();
        let values = [0., -0., 2., 1., 0., -3., f64::INFINITY, -0., f64::NAN];
        let live = live_matrix(&a, |s, _| values[s]);
        assert_eq!(live.row(0), &[(2, 2.)]);
        assert_eq!(live.row(1), &[(0, 1.), (2, -3.)]);
        assert!(live.get(2, 0).is_infinite() && live.get(2, 2).is_nan());
        let storage = live.row(0).as_ptr();
        drop(live);
        let live = live_matrix(&a, |s, _| values[8 - s]);
        assert_eq!(storage, live.row(0).as_ptr());
        assert_eq!(live.row(2), &[(0, 2.)]);
        assert!(live.get(0, 0).is_nan());
    }

    #[test]
    fn csc_rank_certificate_requires_exact_mapped_stamp() -> Result<()> {
        let mut a = Matrix::new(2);
        for i in 0..2 {
            for j in 0..2 {
                a.add(i, j, 1.);
            }
        }
        a.freeze();
        CSC_RANK.set(None);
        let before = CSC_RANK_CHECKS.get();
        let slots = [0, 2, 1, 3];
        let mut values = [1., 2., 0., 4.];
        verify_csc_rank(&a, &slots, &values)?;
        verify_csc_rank(&a, &slots, &values)?;
        assert_eq!(CSC_RANK_CHECKS.get(), before + 1);
        values[2] = -0.;
        verify_csc_rank(&a, &slots, &values)?;
        assert_eq!(CSC_RANK_CHECKS.get(), before + 2);
        values[2] = 2.;
        let failure = verify_csc_rank(&a, &slots, &values).unwrap_err();
        assert_eq!(verify_csc_rank(&a, &slots, &values), Err(failure));
        assert_eq!(CSC_RANK_CHECKS.get(), before + 3);
        verify_csc_rank(&a, &[0, 3, 1, 2], &values)?;
        assert_eq!(CSC_RANK_CHECKS.get(), before + 4);

        // Same flattened columns and values, different row boundaries.
        let mut b = Matrix::new(3);
        for i in 0..3 {
            b.add(i, i, 1.);
        }
        verify_csc_rank(&b, &[0, 1, 2], &[1.; 3])?;
        b.replace_row(0, vec![(0, 1.), (1, 1.)]);
        b.replace_row(1, vec![]);
        assert!(verify_csc_rank(&b, &[0, 1, 2], &[1.; 3]).is_err());
        Ok(())
    }

    #[test]
    fn csc_factor_generation_requires_fresh_validation_and_current_matrix() -> Result<()> {
        let mut a = Matrix::new(2);
        for i in 0..2 {
            for j in 0..2 {
                a.add(i, j, 1.);
            }
        }
        a.freeze();
        let mut f = Factorization::symbolic_sparse(&a, 1, &OnceLock::new())?;
        let lu = f.sparse_numeric().unwrap();
        let mut values = [4., 1., 1., 4.];
        CSC_RANK.set(None);
        let before = CSC_RANK_CHECKS.get();
        lu.factor_csc(&values)?;
        let generation = lu.backend.factor_gen().unwrap();
        verify_csc_rank(&a, lu.csr_to_csc(), &values)?;
        lu.refactor_csc(&values)?;
        verify_csc_rank(&a, lu.csr_to_csc(), &values)?;
        lu.record_stage(1., &values);
        assert!(lu.reuse_stage(1., &values, 1));
        verify_csc_rank(&a, lu.csr_to_csc(), &values)?;
        assert_eq!(CSC_RANK_CHECKS.get(), before + 1);
        assert!(CSC_RANK.take().is_none());

        // The same buffer without a new validation requires the exact path.
        values.fill(1.);
        assert!(verify_csc_rank(&a, lu.csr_to_csc(), &values).is_err());
        values[0] = 3.;
        lu.update_jacobian(1., &values, 1)?;
        assert_ne!(lu.backend.factor_gen(), Some(generation));
        verify_csc_rank(&a, lu.csr_to_csc(), &values)?;
        let mut changed = a.clone();
        changed.entries_mut()[0].0 = 1;
        changed.entries_mut()[2].0 = 1;
        lu.refactor_csc(&values)?;
        assert!(verify_csc_rank(&changed, lu.csr_to_csc(), &values).is_err());

        // A zero static pivot forces GP. Neither the pivoted solve nor a
        // failed refresh may inherit the fixed-order certificate.
        values = [0., 1., 1., 0.];
        lu.refactor_csc(&values)?;
        assert!(lu.backend.factor_gen().is_none());
        assert!(lu.map.rank.get().is_none());
        values.fill(0.);
        assert!(lu.refactor_csc(&values).is_err());
        assert!(lu.map.factor_gen.is_none());
        assert!(verify_csc_rank(&a, lu.csr_to_csc(), &values).is_err());
        Ok(())
    }

    #[test]
    fn schur_margin_checks_amplification_even_with_unit_pivots() -> Result<()> {
        for workers in [1, 12, 20] {
            for gain in [0.25, 4.] {
                let n = 24;
                let mut a = Matrix::new(n);
                for i in 0..n {
                    a.add(i, i, 1.);
                    if i > 0 {
                        a.add(i - 1, i, -gain);
                    }
                }
                a.freeze();
                let mut f = Factorization::symbolic_sparse(&a, workers, &OnceLock::new())?;
                let lu = f.sparse_numeric().unwrap();
                lu.factor_csc(&Csc::from(&a).values)?;
                assert!(!lu.backend.rank_warning(n));
                assert_eq!(lu.schur_rank_warning(&[1.; 24], n), gain > 1.);
                assert_eq!(lu.schur_inverse.is_some(), gain > 1.);
            }
        }
        Ok(())
    }

    #[test]
    fn small_sparse_products_do_not_dispatch_even_across_row_chunks() -> Result<()> {
        let n = 16_383;
        let mut a = Matrix::new(n);
        for i in 0..n {
            a.add(i, i, 1.);
        }
        a.freeze();
        let x = vec![-0.; n];
        let mut y = vec![1.; n];
        let epoch = || WORKERS.with_borrow(|pool| pool.shared.epoch.load(Ordering::Relaxed));
        let before = epoch();
        for workers in [1, 12, 20] {
            a.product_into(&x, &mut y, workers)?;
            assert!(crate::sparse_lu::same_stamp(&x, &y));
            assert_eq!(epoch(), before);
        }
        Ok(())
    }

    #[test]
    fn schur_inverse_reuses_only_current_factor_and_scale_bits() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 1.);
        a.add(1, 1, 1.);
        a.freeze();
        let mut f = Factorization::symbolic_sparse(&a, 1, &OnceLock::new())?;
        let lu = f.sparse_numeric().unwrap();
        lu.factor_csc(&[1., 1.])?;
        let scales = [4e7, 4e7];
        assert!(!lu.schur_rank_warning(&scales, 2));
        lu.work.fill(f64::NAN);
        lu.refactor_csc(&[1., 1.])?;
        assert!(lu.schur_rank_warning(&scales, 2_000_000));
        assert!(lu.work.iter().all(|v| v.is_nan()));
        assert!(lu.schur_rank_warning(&[1e8; 2], 2));
        assert!(lu.work.iter().all(|v| v.is_finite()));
        lu.refactor_csc(&[4., 4.])?;
        assert!(lu.schur_inverse.is_none());
        assert!(!lu.schur_rank_warning(&[1e8; 2], 2));
        assert!(lu.refactor_csc(&[0., 4.]).is_err());
        assert!(lu.schur_inverse.is_none());
        Ok(())
    }

    #[test]
    fn csc_warning_survives_identical_refactors_but_not_dirty_or_failed_updates() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 2.);
        a.add(1, 0, -1.);
        a.add(1, 1, 4.);
        a.freeze();
        let mut f = Factorization::symbolic_sparse(&a, 1, &OnceLock::new())?;
        let lu = f.sparse_numeric().unwrap();
        let mut values = [2., 0., 4.];
        let b = [2., 8.];
        lu.factor_csc(&values)?;
        let mut x = Vec::new();
        lu.solve_csc_into(&a, &values, &b, 1, &mut x, RankPolicy::InteriorNewton)?;
        assert_eq!(lu.csc_warning, Some(false));
        lu.refactor_csc(&values)?;
        assert_eq!(lu.csc_warning, Some(false));
        assert!(lu.csc_candidate.is_empty());
        lu.update_stage(&a, Some(&values), 1, Some(&[]))?;
        assert_eq!(lu.csc_warning, Some(false));
        values[1] = -0.;
        lu.update_stage(&a, Some(&values), 2, Some(&[0]))?;
        assert_eq!(lu.csc_warning, None);
        lu.solve_csc_into(&a, &values, &b, 1, &mut x, RankPolicy::InteriorNewton)?;
        values[0] = 4.;
        lu.refactor_csc(&values)?;
        assert_eq!(lu.csc_warning, None);
        assert_eq!(lu.solve_csc(&a, &values, &b, 1)?, [0.5, 2.]);
        values[0] = 0.;
        assert!(lu.refactor_csc(&values).is_err());
        assert_eq!(lu.csc_warning, None);
        assert!(lu
            .certify_csc_existing(&a, &values, &b, 1, &mut x, RankPolicy::Strict)
            .is_err());
        Ok(())
    }

    #[test]
    fn interior_csc_rechecks_open_edges_and_rejects_nonfinite_results() -> Result<()> {
        // Column zero reaches the weak pair in one direction only. Opening
        // that slot isolates it without tripping the LU pivot threshold.
        let mut a = Matrix::new(3);
        a.add(0, 0, 2.);
        a.add(1, 0, -1.);
        a.add(1, 1, 1. + 2_f64.powi(-30));
        a.add(2, 1, -1.);
        a.add(1, 2, -1.);
        a.add(2, 2, 1.);
        a.freeze();
        for workers in [1, 20] {
            let mut f = Factorization::symbolic_sparse(&a, workers, &OnceLock::new())?;
            let lu = f.sparse_numeric().unwrap();
            let mut values = Csc::from(&a).values;
            let mut x = Vec::new();
            for (i, edge) in [-1., -0., -1.].into_iter().enumerate() {
                values[1] = edge;
                lu.update_stage(&a, Some(&values), i, None)?;
                assert!(!lu.backend.rank_warning(3));
                lu.refinement.residual.clear();
                lu.solve_csc_into(
                    &a,
                    &values,
                    &[0.; 3],
                    workers,
                    &mut x,
                    RankPolicy::InteriorNewton,
                )?;
                assert_eq!(lu.csc_rank_warning(), edge == 0.);
                // Even an exact homogeneous solution must go through
                // compensated verification on the weak stamp.
                assert_eq!(lu.refinement.residual.is_empty(), edge != 0.);
            }
            // A finite RHS can still overflow during substitution.
            let err = lu
                .solve_csc_into(
                    &a,
                    &values,
                    &[0., f64::MAX, 0.],
                    workers,
                    &mut x,
                    RankPolicy::InteriorNewton,
                )
                .unwrap_err();
            assert!(err.to_string().contains("non-finite CSC residual"), "{err}");
            values[1] = 0.;
            values[2] = 1.;
            assert!(lu.refactor_csc(&values).is_err());
        }
        Ok(())
    }

    #[test]
    fn gp_and_csc_refinement_apply_rank_policy_per_solve() -> Result<()> {
        use crate::sparse_lu::{GpLu, SparseLuBackend};
        let (a, b) = asymmetric_access_block();
        let pattern = CscPattern::from_matrix(&a)?.pattern;
        let values = Csc::from(&a).values;
        let mut gp = GpLu::analyze(&pattern)?;
        gp.factor(&values)?;
        let mut x = [0.; 2];
        let eta = gp.solve_refined(
            &pattern,
            &values,
            &b,
            &mut x,
            &mut [0.; 2],
            &mut [0.; 2],
            RankPolicy::NonlinearNewton,
        );
        assert!(eta <= BACKWARD_LIMIT);
        assert!(gp
            .solve_with_refinement(&pattern, &values, &b, &mut x, &mut [0.; 2], &mut [0.; 2],)
            .is_infinite());

        let run = |workers| -> Result<_> {
            let mut lu = SparseFactor::analyze(&a)?;
            lu.factor_csc(&values)?;
            let mut x = Vec::new();
            lu.solve_csc_into(
                &a,
                &values,
                &b,
                workers,
                &mut x,
                RankPolicy::NonlinearNewton,
            )?;
            assert_eq!(lu.csc_warning, Some(true));
            assert!(a.backward_error(&x, &b) <= BACKWARD_LIMIT);
            let err = lu.solve_csc(&a, &values, &b, workers).unwrap_err();
            assert!(err.to_string().contains("singular matrix block"), "{err}");
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn newton_accepts_an_accurate_asymmetric_access_block() -> Result<()> {
        let (a, b) = asymmetric_access_block();
        let rcond = Dense::factor(&a, true)?.rcond;
        assert!((5e-16..2e-15).contains(&rcond), "{rcond:e}");

        for backend in [Backend::Auto, Backend::Sparse] {
            let run = |workers| -> Result<_> {
                let mut f = Factorization::with_workers(&a, &backend, workers)?;
                let (x, _) = f.solve_with_policy(&a, &b, RankPolicy::NonlinearNewton)?;
                let check = a.residual_check(&x, &b, None, |_, v| v, 1);
                assert!(check.eta <= BACKWARD_LIMIT);
                assert!(check.relative() < 1e-3);
                // The policy belongs to the solve, even on a reused factor.
                let err = f.solve(&a, &b).unwrap_err();
                assert!(err.to_string().contains("singular matrix block"), "{err}");
                Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(20)?);
        }

        // Small backward error alone cannot certify a cancelling RHS.
        let tiny = [1e-9, -1e-9];
        let mut wrong = [1., 1.];
        assert!(a.backward_error(&wrong, &tiny) <= BACKWARD_LIMIT);
        assert!(
            verify_live_with_policy(&a, &tiny, &mut wrong, RankPolicy::NonlinearNewton, 1).is_err()
        );
        Ok(())
    }

    #[test]
    fn newton_rejects_zero_rcond_and_unresolved_weak_ties() {
        let mut singular = Matrix::new(2);
        singular.replace_row(0, vec![(0, 1.), (1, -1.)]);
        singular.replace_row(1, vec![(0, -2.), (1, 2.)]);
        assert!(solve(&singular, &[1., 0.], &Backend::Auto).is_err());
        // An exact homogeneous residual must not bypass Newton's rank check.
        let policy = RankPolicy::NonlinearNewton;
        let err =
            verify_live_with_policy(&singular, &[0.; 2], &mut [0.; 2], policy, 1).unwrap_err();
        assert!(err.to_string().contains("rcond=0e0"), "{err}");

        let a = weak_tie_matrix(2_f64.powi(-44), 2_f64.powi(-23));
        let mut x = [0.; 4];
        let refs = restore_reference(&a, &[0.; 4], &mut x);
        assert!(matches!(refs[0], Reference::WeakTie(_)));
        let err = verify_live_with_policy(&a, &[0.; 4], &mut x, policy, 1).unwrap_err();
        assert!(err.to_string().contains("singular matrix block"), "{err}");
        assert!(!err.to_string().contains("rcond=0e0"), "{err}");
    }

    #[test]
    fn inconsistent_sum_of_rows_is_singular() {
        assert_inconsistent(
            [[1., 1., 16.], [17., 16., 16.], [18., 17., 32.]],
            [1., 0., 0.],
        );
    }

    #[test]
    fn large_rhs_does_not_mask_dependent_rows() {
        let a = [[1., 1., 16.], [17., 16., 16.], [18., 17., 32.]];
        assert_inconsistent(a, [1000., 0., 1001.]);
        assert_inconsistent(a, [16000001., 16000000., 32000000.]);
    }

    #[test]
    fn nearly_consistent_rhs_does_not_mask_rank_loss() {
        let a = [[1., 1., 16.], [17., 16., 16.], [18., 17., 32.]];
        assert_inconsistent(a, [10000000001., 10000000000., 20000000000.]);
        assert_inconsistent(a, [1.00000000005, 1., 2.]);
    }

    #[test]
    fn direct_star_rejects_cancelled_rail_in_spice_op() -> Result<()> {
        let mut deck = String::from("* cancelled rail\nRpos rail 0 0.1\n");
        for i in 1..=32 {
            deck.push_str(&format!("R{i} rail n{i} 5\n"));
        }
        deck.push_str("Gneg rail 0 rail 0 -10\nI0 0 rail 1m\nI1 0 n1 100m\n.end");
        let c = crate::parse_netlist(&deck)?;
        let (a, _) = c.jacobians(0., &c.initial())?;
        assert!(matches!(
            Factorization::new(&a, &Backend::Auto)?.factors,
            Factors::Direct(Lu::Star(_))
        ));
        for workers in [1, 20] {
            c.set_osdi_workers(workers);
            let err = c.dc(0., &Backend::Auto).unwrap_err();
            assert!(err.to_string().contains("singular"), "{err}");
        }
        Ok(())
    }

    #[test]
    fn schur_star_rejects_cancelled_rail() -> Result<()> {
        let mut a = Matrix::new(4);
        a.add(0, 0, 10. + 0.1 + 0.2 + 0.7 - 10.);
        for (i, g) in [(1, 0.1), (2, 0.2), (3, 0.7)] {
            a.add(i, i, g);
            a.add(0, i, -g);
            a.add(i, 0, -g);
        }
        for num_workers in [1, 20] {
            let mut f = Factorization::new(
                &a,
                &Backend::Schur {
                    border: vec![0],
                    num_workers,
                },
            )?;
            assert!(matches!(f.factors, Factors::Star(_)));
            let err = f.solve(&a, &[1e-3, 0.5, -0.5, 0.]).unwrap_err();
            assert!(err.to_string().contains("singular"), "{err}");
        }
        Ok(())
    }

    #[test]
    fn bordered_rejects_rank_loss_in_local_block() -> Result<()> {
        let mut a = Matrix::new(4);
        for (i, row) in [[1., 1., 16.], [17., 16., 16.], [18., 17., 32.]]
            .into_iter()
            .enumerate()
        {
            for (j, v) in row.into_iter().enumerate() {
                a.add(i, j, v);
            }
        }
        a.add(3, 3, 1.);
        for num_workers in [1, 20] {
            for border in [vec![3], vec![0, 3]] {
                let mut f = Factorization::new(
                    &a,
                    &Backend::Schur {
                        border,
                        num_workers,
                    },
                )?;
                assert!(matches!(f.factors, Factors::Bordered(_)));
                let err = f
                    .solve(&a, &[16000001., 16000000., 32000000., 1e10])
                    .unwrap_err();
                assert!(err.to_string().contains("singular"), "{err}");
            }
        }
        Ok(())
    }

    #[test]
    fn independent_load_does_not_mask_singular_block() {
        assert_inconsistent(
            [
                [1., 1., 16., 0.],
                [17., 16., 16., 0.],
                [18., 17., 32., 0.],
                [0., 0., 0., 1.],
            ],
            [1., 0., 0., 1024.],
        );
    }

    #[test]
    fn zero_state_ladders_step_through_subnormal_attenuation() -> Result<()> {
        use crate::{CircuitBuilder, Config, Method, Simulator, Source, GROUND};
        for (stages, dt) in [(45, 1e-14), (500, 1e-7)] {
            for lr in [false, true] {
                let run = |osdi_workers| -> Result<_> {
                    let mut b = CircuitBuilder::new();
                    let mut previous = b.private_node();
                    b.voltage(previous, GROUND, Source::Pwl(vec![(0., 0.), (dt, 1.)]));
                    let mut nodes = Vec::new();
                    for _ in 0..stages {
                        let node = b.private_node();
                        if lr {
                            b.inductor(previous, node, 1e-6);
                            b.resistor(node, GROUND, 1.);
                        } else {
                            b.resistor(previous, node, 64.);
                            b.capacitor(node, GROUND, 1e-6 / 64.);
                        }
                        nodes.push(node);
                        previous = node;
                    }
                    let config = Config {
                        method: Method::BackwardEuler,
                        initial_step: dt,
                        max_step: dt,
                        adaptive: false,
                        osdi_workers,
                        ..Config::default()
                    };
                    let mut sim = Simulator::new(b.build()?, config, vec![], false)?;
                    let (step, _) = sim.step(dt)?;
                    assert_eq!(step.end, dt);
                    assert!(step.first.iter().all(|&v| v == 0.));
                    let x = &step.last;
                    // Both ladders have a 1 us time constant per stage.
                    // The remote end is below the representable range.
                    let d = 2. + 1e-6 / dt;
                    let ratio = 2. / (d + (d * d - 4.).sqrt());
                    assert!((x[nodes[0].0] / ratio - 1.).abs() < 1e-12);
                    assert!(nodes.iter().any(|n| x[n.0].is_subnormal()));
                    assert_eq!(x[previous.0], 0.);
                    Ok(x.iter().map(|v| v.to_bits()).collect::<Vec<_>>())
                };
                assert_eq!(run(1)?, run(20)?);
            }
        }
        Ok(())
    }

    #[test]
    fn high_resistance_tied_dc_islands() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        for n in [3, 4] {
            for power in 7..=13 {
                let mut b = CircuitBuilder::new();
                let nodes: Vec<_> = (0..n).map(|_| b.private_node()).collect();
                for pair in nodes.windows(2) {
                    b.resistor(pair[0], pair[1], 0.1);
                }
                // The left branch carries no current. Both its endpoints
                // should be at zero after restoring the common voltage.
                b.current(nodes[2], nodes[1], Source::Dc(1e-3));
                let tie = if n == 3 { nodes[1] } else { nodes[0] };
                b.resistor(tie, GROUND, 10_f64.powi(power));
                let circuit = b.build()?;
                let run = |workers| -> Result<_> {
                    circuit.set_osdi_workers(workers);
                    let x = circuit.dc(0., &Backend::Sparse)?;
                    for (i, node) in nodes.iter().enumerate() {
                        let expected = if i < 2 { 0. } else { -1e-4 };
                        assert!((x[node.0] - expected).abs() < 1e-18, "{x:?}");
                    }
                    Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
                };
                assert_eq!(run(1)?, run(20)?);
            }
        }
        Ok(())
    }

    #[test]
    fn shift_allowance_is_capped_by_the_restored_island() {
        let mut a = Matrix::new(4);
        a.replace_row(0, vec![(0, 1.), (1, -1.)]);
        a.replace_row(1, vec![(0, -1.), (1, 2. + 2_f64.powi(-30)), (2, -1.)]);
        a.replace_row(2, vec![(1, -1.), (2, 1.)]);
        a.add(3, 3, 1.);
        let b = [0., 1., -1., 1e9];
        // One ulp at this offset exceeds the island's error budget.
        // The independent large load must not increase it.
        let offset = 2_f64.powi(22);
        let mut x = [offset.next_up(), offset, offset - 1., b[3]];
        let err = verify_live(&a, &b, &mut x).unwrap_err();
        assert_eq!(x[1], 0.);
        assert!(err.to_string().contains("backward error"));
    }

    #[test]
    fn subnormal_lift_checks_returned_solution() {
        let mut a = Matrix::new(1);
        a.add(0, 0, 10000.);
        let b = [3e-320];
        assert!(fresh_solve(&a, &b, RankPolicy::Strict, 1, |_, v| v).is_err());
        for backend in [Backend::Auto, Backend::Sparse] {
            assert!(solve(&a, &b, &backend).is_err());
        }
    }

    #[test]
    fn feedback_with_small_series_resistance_is_well_scaled() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let p = b.node("n1");
        let i = b.node("in");
        let o = b.node("out");
        let buf = b.node("buf");
        b.current(GROUND, p, Source::Dc(1.1e-6));
        b.resistor(p, i, 1e-10);
        b.resistor(i, o, 1e6);
        b.vcvs(o, GROUND, GROUND, i, 1e6);
        b.vcvs(buf, GROUND, o, GROUND, 1.3);
        b.resistor(buf, GROUND, 1000.);
        let c = b.build()?;
        for backend in [Backend::Auto, Backend::Sparse] {
            let x = c.dc_op(0., &c.initial(), &backend)?;
            // The assembled input diagonal rounds the 1 uS feedback to one ulp.
            let expected = -1.1 / (1. + ((1e10_f64 + 1e-6) - 1e10));
            assert!((x[o.0] - expected).abs() < 1e-10, "{x:?}");
            assert!((x[buf.0] - 1.3 * x[o.0]).abs() < 1e-12);
        }
        Ok(())
    }

    #[test]
    fn inconsistent_five_by_five_is_singular() {
        assert_inconsistent(
            [
                [-26., 30., 29., -22., 11.],
                [33., 37., -43., -27., 0.],
                [48., -23., 24., -30., 19.],
                [40., 22., -42., -12., 8.],
                [22., 4., 9., -20., 15.],
            ],
            [0., 0., 0., 0., 1.],
        );
    }

    #[test]
    fn inconsistent_proportional_columns_are_singular() {
        assert_inconsistent(
            [[36., 896., 672.], [0., 1152., 864.], [28., 36., 27.]],
            [0., 0., 1.],
        );
    }

    #[test]
    fn large_transconductance_preserves_voltage_constraints() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let p = b.node("1");
        let q = b.node("2");
        let branch = b.voltage(p, GROUND, Source::Dc(1.));
        b.resistor(p, GROUND, 0.5);
        b.vccs(p, GROUND, q, GROUND, 1e16);
        b.resistor(q, GROUND, 1.);
        let c = b.build()?;
        for workers in [1, 20] {
            c.set_osdi_workers(workers);
            let x = c.dc_op(0., &c.initial(), &Backend::Auto)?;
            assert_eq!([x[p.0], x[q.0], x[branch.0]], [1., 0., -2.]);
        }
        Ok(())
    }

    #[test]
    fn mos_drain_with_one_ulp_shunt_has_full_rank() -> Result<()> {
        off_state_leakage(2_f64.powi(-39), None, 1e-12)
    }

    #[test]
    fn off_state_mos_preserves_fractional_ulp_leakage() -> Result<()> {
        off_state_leakage(1.25e-12, None, 1e-6)
    }

    #[test]
    fn off_state_mos_keeps_sub_ulp_leak_resistor() -> Result<()> {
        off_state_leakage(1.25e-12, Some(2e12), 1e-12)
    }

    #[test]
    fn off_state_mos_converges_with_one_teraohm_leak() -> Result<()> {
        off_state_leakage(1.25e-12, Some(1e12), 1e-12)
    }

    fn off_state_leakage(gmin: f64, leak: Option<f64>, tol: f64) -> Result<()> {
        use crate::{CircuitBuilder, Mos1, MosType, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let d = b.node("d");
        let p = b.node("p");
        let mut mos = Mos1::new(MosType::Nmos, d, GROUND, GROUND, GROUND);
        // Off channel, leakage comparable to an ulp of resistor conductance.
        mos.isat = 0.;
        mos.gmin = gmin;
        b.current(GROUND, p, Source::Dc(mos.gmin));
        b.resistor(p, d, 0.0001220703125);
        if let Some(r) = leak {
            b.resistor(d, GROUND, r);
        }
        let expected = gmin / (gmin + leak.map_or(0., f64::recip));
        b.mos1(mos);
        let c = b.build()?;
        let solve = |workers| -> Result<_> {
            let c = c.worker_clone()?;
            c.set_osdi_workers(workers);
            let x = c.dc_op(0., &c.initial(), &Backend::Auto)?;
            assert_eq!(c.dc_stats().portfolio_index, None);
            assert!(
                (x[d.0] - expected).abs() < tol && (x[p.0] - expected).abs() < tol,
                "{x:?}"
            );
            Ok([x[d.0].to_bits(), x[p.0].to_bits()])
        };
        assert_eq!(solve(1)?, solve(20)?);
        Ok(())
    }

    #[test]
    fn original_units_cannot_select_a_vanishing_scaled_pivot() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 2.);
        a.add(0, 1, 8192.);
        a.add(1, 0, 1.);
        let lu = Dense::factor(&a, false)?;
        assert_eq!(lu.piv, [1, 0]);
        assert_eq!(lu.solve_into(&[8194., 1.], Vec::new()), [1., 1.]);
        Ok(())
    }

    #[test]
    fn bridge_replay_requires_an_accurate_original_order_solution() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 1.7);
        a.add(0, 1, 0.3 * 32768.);
        a.add(1, 0, 1.);
        let mut f = Factorization::with_pivoting(&a, &Backend::Auto, 1, false)?;
        let mut replay = f.bridge_replay(&a).unwrap();
        assert_eq!(replay.solve_checked(&a, &[1.7, 1.])?.0, [1., 0.]);
        // Original-order back substitution loses the prescribed voltage
        // to cancellation. The guarded factor keeps the constraint intact.
        let b = [1., 0.];
        assert!(replay.solve_checked(&a, &b).is_err());
        let (x, metrics) = replay.solve(&a, &b)?;
        assert!(metrics.sparse_fallback);
        assert_eq!(x[0], 0.);
        assert_eq!(f.solve(&a, &b)?.0[0], 0.);
        Ok(())
    }

    #[test]
    fn condition_warning_retries_a_full_rank_matrix_above_the_pivot_cutoff() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 1.);
        a.add(0, 1, 1.);
        a.add(1, 0, 1.);
        a.add(1, 1, 1. + 3. * f64::EPSILON);
        assert!(
            matches!(Dense::factor(&a, true), Err(e) if e.to_string().contains("ill-conditioned"))
        );
        let run = |workers| -> Result<_> {
            let mut f = Factorization::with_workers(&a, &Backend::Auto, workers)?;
            let (x, metrics) = f.solve(&a, &[0., 3. * f64::EPSILON])?;
            assert!(metrics.sparse_fallback);
            assert_eq!(x[0], -x[1]);
            assert!((x[1] - 1.).abs() <= 4. * f64::EPSILON);
            Ok(x[1].to_bits())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn dense_rejects_roundoff_pivot_on_dependent_rows() {
        let mut a = Matrix::new(2);
        for (i, [u, v]) in [[28., 21.], [36., 27.]].into_iter().enumerate() {
            a.add(i, 0, u);
            a.add(i, 1, v);
        }
        let err = solve(&a, &[0., 1.], &Backend::Auto).unwrap_err();
        assert!(err.to_string().contains("singular"), "{err}");
        assert!(Dense::factor(&a, false).is_err());
    }

    #[test]
    fn dense_keeps_weak_mos_drain_conductance() -> Result<()> {
        use crate::{CircuitBuilder, Mos1, MosType, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let d = b.node("d");
        let g = b.node("g");
        let mut m = Mos1::new(MosType::Nmos, d, g, GROUND, GROUND);
        m.lambda = 0.;
        m.gmin = 1e-15;
        b.mos1(m);
        b.voltage(g, GROUND, Source::Dc(1.));
        let c = b.build()?;
        let (a, _) = c.jacobians(0., &[1., 1., 0.])?;
        assert_eq!(a.get(d.0, d.0), 1e-15);
        assert!(a.get(d.0, g.0) > 1e-4);
        let expected = [0.75, 0., 1e-9];
        let rhs = a.product(&expected);
        for workers in [1, 20] {
            let mut f = Factorization::with_workers(&a, &Backend::Auto, workers)?;
            assert!(f.is_dense());
            let (x, _) = f.solve_checked(&a, &rhs)?;
            assert_eq!(x, expected);
            assert!(a.backward_error(&x, &rhs) <= f64::EPSILON);
        }
        Ok(())
    }

    #[test]
    fn row_scaling_matches_division_bit_for_bit() {
        let tiny = f64::from_bits(1);
        let check = |divisor: f64, multiply: bool| {
            let scaling = RowScale::new(divisor);
            assert_eq!(matches!(scaling, RowScale::Multiply(_)), multiply);
            for v in [
                0.,
                -0.,
                tiny,
                -tiny,
                3. * tiny,
                f64::MIN_POSITIVE.next_down(),
                f64::MIN_POSITIVE,
                -1.25,
                f64::MAX,
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::from_bits(0x7ff8_0000_0000_0042),
            ] {
                assert_eq!(
                    scaling.apply(v).to_bits(),
                    (v / divisor).to_bits(),
                    "{v:e} / {divisor:e}"
                );
            }
        };
        for exp in 1..=2045 {
            check(f64::from_bits(exp << 52), true);
        }
        for divisor in [
            0.,
            -0.,
            tiny,
            f64::from_bits(1 << 51),
            f64::from_bits(2046 << 52),
            1.5,
            -2.,
            f64::INFINITY,
            f64::NAN,
        ] {
            check(divisor, false);
        }
    }

    #[test]
    fn dense_elimination_applies_zero_multipliers_to_signed_zero() -> Result<()> {
        let mut a = Matrix::new(3);
        a.replace_row(1, vec![(1, 2.), (2, -0.)]);
        a.add(2, 2, 2.);
        for upper in [-1., 1.] {
            a.replace_row(0, vec![(0, 2.), (2, upper)]);
            let f = Dense::factor(&a, true)?;
            let expected = -0.0_f64 - 0. * (upper / 2.);
            assert_eq!(f.lu[5].to_bits(), expected.to_bits());
        }
        Ok(())
    }

    #[test]
    fn dense_zero_coefficients_preserve_ieee_bits() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 2.);
        a.add(1, 1, 4.);
        let mut lu = Lu::Dense(Dense::factor(&a, true)?);
        let mut x = Vec::new();
        let zero = std::hint::black_box(0.);
        for b in [
            [-0., -4.],
            [-2., -0.],
            [-0., 4.],
            [f64::from_bits(3), -f64::from_bits(5)],
            [f64::INFINITY, 4.],
            [2., f64::NEG_INFINITY],
            [f64::from_bits(0x7ff8_0000_0000_0042), 0.],
        ] {
            // Both triangular passes must evaluate the off-diagonal product.
            let first = b[0] / 2.;
            let second = b[1] / 4. - zero * first;
            let expected = [first - zero * second, second].map(f64::to_bits);
            let Lu::Dense(f) = &lu else { unreachable!() };
            x = f.solve_into(&b, x);
            assert_eq!([x[0], x[1]].map(f64::to_bits), expected);
            let mut probe = [first, b[1] / 4.];
            f.solve_scaled(&mut probe, true, &mut [f64::NAN; 2]);
            assert_eq!(probe.map(f64::to_bits), expected);
            let mut in_place = b;
            lu.solve_in_place(&mut in_place);
            assert_eq!(in_place.map(f64::to_bits), expected);
        }
        Ok(())
    }

    #[test]
    fn dense_refinement_reuses_residual_and_correction() -> Result<()> {
        // Back substitution rounds the first unknown to zero before refinement.
        let tiny = 2_f64.powi(-60);
        let mut a = Matrix::new(2);
        a.add(0, 0, 1.5);
        a.add(0, 1, 1.);
        a.add(1, 0, 1.);
        a.add(1, 1, tiny);
        let mut f = Factorization::new(&a, &Backend::Auto)?;
        assert!(f.is_dense());
        let mut x = Vec::new();
        let mut buffers = None;
        for (drive, refactor) in [(1., false), (-2., false), (0.5, true)] {
            if refactor {
                f = f.refactor_dense_dc(&a, true).unwrap();
            }
            x = f.solve_checked_into(&a, &[drive, 0.], x)?.0;
            assert_eq!(x[0].to_bits(), (-tiny * drive).to_bits());
            assert_eq!(x[1].to_bits(), drive.to_bits());
            let work = f.refinement().unwrap();
            assert_eq!((work.residual.len(), work.candidate.len()), (2, 2));
            // An accepted correction swaps the candidate and output.
            let mut pair = [x.as_ptr(), work.candidate.as_ptr()];
            pair.sort_unstable();
            let current = (work.residual.as_ptr(), pair);
            assert_eq!(*buffers.get_or_insert(current), current);
        }
        Ok(())
    }

    #[test]
    fn dense_radix_two_rows_scale_each_rhs_before_pivoting() -> Result<()> {
        let tiny = f64::from_bits(1);
        let mut a = Matrix::new(3);
        a.add(0, 0, 1.25);
        a.add(0, 1, -1.);
        a.add(1, 0, 1.75 * 2_f64.powi(900));
        a.add(2, 2, 3. * tiny);
        let f = Dense::factor(&a, true)?;
        assert_eq!(f.row_divisors, [1., 2_f64.powi(900), 2. * tiny]);
        assert_eq!(f.piv[0], 1);
        assert_eq!(f.lu[0], 1.75);
        assert_eq!(f.lu[8], 1.5);
        for x in [[1., 2., 1.], [-2., 0.5, -1.]] {
            assert_eq!(f.solve_into(&a.product(&x), Vec::new()), x);
        }
        Ok(())
    }

    #[test]
    fn homogeneous_newton_correction_uses_live_terms_and_preserves_cancellation() -> Result<()> {
        // The frozen pattern includes an inactive coupling to a driven
        // terminal. The next numeric stamp turns it back on.
        let mut a = Matrix::new(3);
        for (i, j, v) in [(0, 0, 1.), (0, 2, -1.), (1, 1, 1.), (1, 2, -1.), (2, 2, 1.)] {
            a.add(i, j, v);
        }
        a.freeze();
        let rhs = [0., 0., 1.];
        let run = |workers| -> Result<_> {
            let mut f = SparseFactor::analyze(&a)?;
            f.set_workers(workers);
            let map = f.csr_to_csc().to_vec();
            let mut values = Csc::from(&a).values;
            values[map[1]] = 0.;
            let mut trial = [1e-29, 1., 1.];
            let value = |s: usize, _| values[map[s]];
            assert_eq!(a.residual_check(&trial, &rhs, None, value, 1).eta, 1.);
            project_homogeneous(a.flat.as_ref().unwrap(), &map, &values, &rhs, &mut trial);
            assert_eq!(trial, [0., 1., 1.]);
            assert_eq!(a.residual_check(&trial, &rhs, None, value, 1).eta, 0.);
            f.factor_csc(&values)?;
            let mut x = f.solve_csc(&a, &values, &rhs, workers)?;
            assert_eq!(x, trial);
            values[map[1]] = -1.;
            f.refactor_csc(&values)?;
            let next = f.solve_csc(&a, &values, &rhs, workers)?;
            assert_eq!(next, [1.; 3]);
            x.extend(next);
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn symbolic_csc_reuse_checks_every_bit_and_forced_pivot() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 2.);
        a.add(1, 0, 1.);
        a.add(1, 1, 4.);
        a.freeze();
        let mut lu = Factorization::symbolic_sparse(&a, 1, &OnceLock::new())?;
        let f = lu.sparse_numeric().unwrap();
        let stamp = [2., 0., 4.];
        let k = 3_f64;
        assert!(!f.reuse_stage(k, &stamp, 0));
        f.factor_csc(&stamp)?;
        f.record_stage(k, &stamp);
        assert_eq!(f.solve_csc(&a, &stamp, &[2., 8.], 1)?, [1., 2.]);
        assert!(f.reuse_stage(k, &stamp, 0));
        assert!(!f.reuse_stage(k.next_up(), &stamp, 0));
        assert_eq!(f.solve_csc(&a, &stamp, &[4., -4.], 20)?, [2., -1.]);
        assert!(!f.reuse_stage(k, &stamp, 4));
        assert!(!f.reuse_stage(k, &[2., -0., 4.], 1));
        assert!(!f.reuse_stage(k, &[2., 0., 4_f64.next_up()], 0));
        assert!(f.factor_csc(&[0., 0., 4.]).is_err());
        assert!(!f.reuse_stage(k, &stamp, 0));
        Ok(())
    }

    #[test]
    fn subnormal_newton_rhs_uses_current_csc_values() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 1.);
        a.add(1, 0, 2.);
        a.add(1, 1, 1.);
        a.freeze();
        let mut f = SparseFactor::analyze(&a)?;
        let csc = [1., 2., 37.];
        let rhs = [0., 1e-316];
        f.factor_csc(&csc)?;
        let correction = f.solve_csc(&a, &csc, &rhs, 20)?;
        assert_eq!(correction, [0., rhs[1] / 37.]);
        assert!(fresh_solve(&a, &rhs, RankPolicy::Strict, 1, |_, _| 0.).is_err());
        Ok(())
    }

    #[test]
    fn small_segmented_solve_matches_serial_bits_without_dispatch() -> Result<()> {
        // A 3072-row source level feeds a 1024-row level. Four long
        // rows give both the solve and residual enough segments to fan out.
        let mut a = Matrix::new(4096);
        for i in 0..4096 {
            a.add(i, i, 3.);
        }
        for i in 0..1024 {
            a.add(i, 1024 + i, -0.25);
        }
        for i in 0..4 {
            for j in 1024..4096 {
                a.add(i, j, -0.0001);
            }
        }
        a.freeze();
        let mut factor = SparseFactor::analyze(&a)?;
        let csc = factor.values.clone();
        factor.factor_csc(&csc)?;
        let rhs = [0.7, -0., 1.1, -0.2].repeat(1024);
        let expected = factor.solve_csc(&a, &csc, &rhs, 1)?;
        let epoch = || WORKERS.with_borrow(|pool| pool.shared.epoch.load(Ordering::Relaxed));
        let before = epoch();
        factor.set_workers(20);
        let actual = factor.solve_csc(&a, &csc, &rhs, 20)?;
        assert!(all_rows(8192, 20, |i| i < 8192)?);
        assert_eq!(epoch(), before);
        assert!(actual
            .iter()
            .zip(expected)
            .all(|(x, y)| x.to_bits() == y.to_bits()));
        Ok(())
    }

    #[test]
    fn small_sparse_solve_keeps_batches_and_permutation_on_caller() -> Result<()> {
        // Enough rows for both passes to dispatch without the solve work gate.
        let n = 16_384;
        let pattern = CscPattern {
            n,
            col_ptr: (0..=n).collect(),
            row_idx: (0..n).collect(),
        };
        let values = vec![3.; n];
        let mut lu = HelixLu::analyze(&pattern, &values, 1)?;
        lu.factor(&values)?;
        let rhs = [0.7, -0., 1.1, -0.2].repeat(n / 4);
        let mut work = vec![0.; n];
        let mut expected = rhs.clone();
        lu.solve(&mut expected, &mut work);
        let epoch = || WORKERS.with_borrow(|pool| pool.shared.epoch.load(Ordering::Relaxed));
        let before = epoch();
        for workers in [6, 12, 20] {
            lu.set_workers(workers);
            let mut actual = rhs.clone();
            lu.solve(&mut actual, &mut work);
            assert_eq!(epoch(), before);
            assert!(actual
                .iter()
                .zip(&expected)
                .all(|(a, b)| a.to_bits() == b.to_bits()));
        }
        Ok(())
    }

    #[test]
    fn balance_scan_uses_helpers_and_matches_serial_at_chunk_boundaries() -> Result<()> {
        let caller = std::thread::current().id();
        for rows in [2 * CHUNK_ROWS, 7_743, 8192, 16_383, 16_384, 16_385] {
            let helper_ran = AtomicBool::new(false);
            assert!(all_rows(rows, 20, |i| {
                if std::thread::current().id() != caller {
                    helper_ran.store(true, Ordering::Relaxed);
                }
                i < rows
            })?);
            assert_eq!(helper_ran.into_inner(), rows >= 16_384);
            for failed in [0, CHUNK_ROWS - 1, CHUNK_ROWS, 8191, 8192, rows - 1, rows] {
                let failed = failed.min(rows);
                let balanced = |i| i != failed;
                let serial = all_rows(rows, 1, balanced)?;
                assert_eq!(serial, failed == rows);
                assert_eq!(all_rows(rows, 20, balanced)?, serial);
            }
        }
        Ok(())
    }

    #[test]
    fn reduced_residual_slots_match_ordered_scalar_terms() -> Result<()> {
        let mut a = Matrix::new(7);
        for i in 0..7 {
            for j in 0..i {
                a.add(i, j, 1.);
            }
        }
        a.freeze();
        let plan = ReducedPlan::analyze(&a)?;
        let pairs = &plan.slots.residual_slots;
        let x = [1e16, -1e16, 0.3, -0., -0.7, 1e-22, 1.];
        let values: Vec<_> = (0..a.nnz())
            .map(|s| 1. + (s % 3) as f64 * f64::EPSILON)
            .collect();
        for i in 0..a.dim() {
            let row = &pairs[a.row_slots(i)];
            let actual = csc_row_sum(
                row.iter().map(|&[s, j]| (s as usize, j as usize)),
                &values,
                &x,
                0.125,
            );
            let mut expected = [0., 0.125, 0_f64];
            for (s, &(j, _)) in a.row_slots(i).zip(a.row(i)) {
                let a = values[plan.slots.csr_to_csc[s]];
                let term = a * x[j];
                expected[0] += term;
                expected[1] += term.abs();
                expected[2] = expected[2].max(a.abs());
            }
            assert_eq!(actual.map(f64::to_bits), expected.map(f64::to_bits));
        }
        Ok(())
    }

    #[test]
    fn residual_retains_product_and_sum_roundoff() {
        let delta = 2_f64.powi(-27);
        let mut a = Matrix::new(3);
        a.add(0, 0, 1. + delta);
        a.add(1, 0, 1.);
        a.add(1, 1, 1e16);
        a.add(1, 2, -1e16);
        let mut residual = [0.; 3];
        a.residual_check(
            &[1. - delta, 1., 1.],
            &[1., 1., 0.],
            Some(&mut residual),
            |_, v| v,
            1,
        );
        assert_eq!(residual, [delta * delta, delta, 0.]);
    }

    #[test]
    fn sparse_prescreen_and_compensated_rows_match_serial_bits() -> Result<()> {
        let n = 4099;
        let mut a = Matrix::new(n);
        for i in 0..n {
            a.add(i, i, 2.);
            if i != 0 {
                a.add(0, i, 0.125);
            }
        }
        let x = vec![1.; n];
        let b = a.product(&x);
        for packed in [false, true] {
            if packed {
                a.freeze();
            }
            let mut bad = x.clone();
            bad[2048] = 1.01;
            let measure = |workers| {
                let mut r = vec![0.; n];
                let check = a.measure_rows::<false>(
                    &bad,
                    &b,
                    Some(&mut r),
                    |i, v| v + (i % 3) as f64 * f64::EPSILON,
                    workers,
                );
                r.extend([check.eta, check.scaled_residual, check.scaled_rhs]);
                r.into_iter().map(f64::to_bits).collect::<Vec<_>>()
            };
            let serial = measure(1);
            for workers in [1, 12, 20] {
                assert!(a.residual_passes(&x, &b, workers));
                assert!(!a.residual_passes(&bad, &b, workers));
                assert_eq!(serial, measure(workers));
                let mut f = Factorization::with_workers(&a, &Backend::Sparse, workers)?;
                let reference = f
                    .solve_checked_impl::<false>(&a, &b, Vec::new(), RankPolicy::Strict)?
                    .0;
                assert!(crate::sparse_lu::same_stamp(
                    &reference,
                    &f.solve_checked(&a, &b)?.0
                ));
            }
        }
        Ok(())
    }

    #[test]
    fn dense_prescreen_defers_uncertain_and_nonfinite_rows() {
        let mut a = Matrix::new(2);
        a.replace_row(0, vec![(0, 1.), (1, -1.)]);
        // The high sum loses the entire RHS. Only the relative gate fires.
        let b = [2_f64.powi(-60), 0.];
        let x = [1., 1.];
        let check = a.residual_check(&x, &b, Some(&mut [0.; 2]), |_, v| v, 1);
        assert!(check.eta < REFINEMENT_GATE && check.relative() > RELATIVE_LIMIT);
        assert!(!a.dense_residual_passes(&x, &b));

        // Dividing by the row scale rounds a nonzero RHS to zero.
        let huge = 2_f64.powi(1023);
        a.replace_row(0, vec![(0, huge), (1, -huge)]);
        let tiny = f64::from_bits(1);
        assert!(!a.dense_residual_passes(&[2_f64.powi(-1000); 2], &[tiny, 0.]));

        for zero in [0., -0.] {
            a.replace_row(0, vec![(0, 1.), (1, zero)]);
            assert!(a.dense_residual_passes(&[1., -0.], &[1., 0.]));
            for v in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
                assert!(!a.dense_residual_passes(&[1., v], &[1., 0.]));
            }
        }
        // The rounded gate product is one minsub. At this scale only the
        // scaled residual matters, so a one-minsub error is acceptable.
        let rhs = 4e12 * tiny;
        let x = [rhs - tiny, 0.];
        assert_eq!(REFINEMENT_GATE * (rhs + x[0]), tiny);
        assert_eq!(a.backward_error(&x, &[rhs, 0.]), 0.);
        assert!(a.dense_residual_passes(&x, &[rhs, 0.]));
        assert!(!a.dense_residual_passes(&[f64::MAX, 0.], &[f64::MAX, 0.]));
    }

    #[test]
    fn eta_floor_is_inclusive_and_preserves_the_scaled_residual() {
        let mut a = Matrix::new(2);
        a.add(0, 0, 1.);
        a.add(1, 1, 1.);
        let floor = f64::MIN_POSITIVE / f64::EPSILON;
        let x = [0., 1.];
        assert_eq!(a.backward_error(&x, &[floor, 1.]), 0.);
        assert!(a.dense_residual_passes(&x, &[floor, 1.]));
        assert_eq!(a.backward_error(&x, &[floor.next_up(), 1.]), 1.);
        assert!(!a.dense_residual_passes(&x, &[floor.next_up(), 1.]));
        let b = [floor, 0.];
        let check = a.residual_check(&[0.; 2], &b, Some(&mut [0.; 2]), |_, v| v, 1);
        assert_eq!(check.eta, 0.);
        assert_eq!(check.relative(), 1.);
        assert!(!a.dense_residual_passes(&[0.; 2], &b));
    }

    // A dense factor is serial. Dispatch independent systems so the 20T
    // runs actually use twenty workers. The baseline always computes the
    // original compensated residual, including on the easy systems.
    fn dense_four_way_parity(cases: &[(Matrix, Vec<f64>)]) -> Result<Vec<Vec<u64>>> {
        assert!(cases.len() >= 20);
        let run = |workers, prescreen| -> Result<_> {
            let mut bits = vec![Vec::new(); cases.len()];
            parallel(&mut bits, workers, 1, |i, result| {
                let (a, b) = &cases[i];
                let mut f = Factorization::with_workers(a, &Backend::Auto, workers)?;
                assert!(f.is_dense());
                let (x, _) = if prescreen {
                    f.solve_checked(a, b)?
                } else {
                    f.solve_checked_impl::<false>(a, b, Vec::new(), RankPolicy::Strict)?
                };
                *result = x.into_iter().map(f64::to_bits).collect();
                Ok(())
            })?;
            Ok(bits)
        };
        let baseline = run(1, false)?;
        assert_eq!(baseline, run(20, false)?, "baseline 20T");
        assert_eq!(baseline, run(1, true)?, "candidate 1T");
        assert_eq!(baseline, run(20, true)?, "candidate 20T");
        Ok(baseline)
    }

    #[test]
    fn dense_prescreen_four_way_scaled_solutions() -> Result<()> {
        let mut cases = Vec::new();
        for n in 1..=DENSE_MAX {
            let mut a = Matrix::new(n);
            for i in 0..n {
                let scale = 2_f64.powi(60 * i as i32 - 900);
                let row = (0..n)
                    .map(|j| {
                        let v = if i == j {
                            3.7
                        } else {
                            ((i + 3 * j) % 7) as f64 / 64. - 3. / 64.
                        };
                        (j, scale * v)
                    })
                    .collect();
                a.replace_row(i, row);
            }
            if n % 2 == 0 {
                a.freeze();
            }
            let x: Vec<_> = (0..n).map(|j| (j as f64 + 1.) / 7.).collect();
            let b = a.product(&x);
            let trial = Dense::factor(&a, true)?.solve_into(&b, Vec::new());
            assert!(a.dense_residual_passes(&trial, &b));
            cases.push((a, b));
        }
        dense_four_way_parity(&cases)?;
        Ok(())
    }

    #[test]
    fn dense_prescreen_four_way_signed_zero_subnormals_and_refinement() -> Result<()> {
        let mut diagonal = Matrix::new(1);
        diagonal.add(0, 0, 3.);
        let mut cases = vec![(diagonal.clone(), vec![-0.])];
        for k in 1..=10 {
            let tiny = f64::from_bits(3 * k);
            cases.push((diagonal.clone(), vec![tiny]));
            cases.push((diagonal.clone(), vec![-tiny]));
        }
        // This initial solve rounds x[0] to zero and requires correction.
        let mut a = Matrix::new(2);
        let small = 2_f64.powi(-60);
        a.replace_row(0, vec![(0, 1.5), (1, 1.)]);
        a.replace_row(1, vec![(0, 1.), (1, small)]);
        cases.push((a, vec![1., 0.]));
        // A weak reference still requires verification with a tiny residual.
        let mut weak = Matrix::new(2);
        weak.replace_row(0, vec![(0, 3. + 2_f64.powi(-30)), (1, -3.)]);
        weak.replace_row(1, vec![(0, -3.), (1, 3.)]);
        cases.push((weak, vec![1., -1.]));
        let bits = dense_four_way_parity(&cases)?;
        assert_eq!(bits[0], [(-0.0_f64).to_bits()]);
        assert_eq!(bits[1], [1]);
        assert_eq!(bits[bits.len() - 2], [(-small).to_bits(), 1_f64.to_bits()]);
        Ok(())
    }

    #[test]
    fn dense_signed_zero_and_binary64_boundaries_are_bit_exact() -> Result<()> {
        let min = f64::MIN_POSITIVE;
        let tiny = f64::from_bits(1);
        let mut cases = Vec::new();
        let mut expected = Vec::new();
        for diagonal in [1., -1.] {
            let mut a = Matrix::new(1);
            a.add(0, 0, diagonal);
            for magnitude in [
                0.,
                tiny,
                tiny.next_up(),
                min.next_down(),
                min,
                min.next_up(),
            ] {
                for rhs in [magnitude, -magnitude] {
                    cases.push((a.clone(), vec![rhs]));
                    expected.push(vec![(rhs * diagonal).to_bits()]);
                }
            }
        }
        assert_eq!(dense_four_way_parity(&cases)?, expected);
        Ok(())
    }

    #[test]
    fn dense_overflow_rejection_and_factor_reuse_are_bit_exact() -> Result<()> {
        let mut a = Matrix::new(1);
        a.add(0, 0, 0.5);
        // One RHS ULP separates a solution of MAX from 2^1024.
        let limit = f64::MAX / 2.;
        for workers in [1, 20] {
            let mut results = [0; 20];
            parallel(&mut results, workers, 1, |i, bits| {
                let sign = if i % 2 == 0 { 1. } else { -1. };
                let mut f = Factorization::with_workers(&a, &Backend::Auto, workers)?;
                let (x, _) = f.solve_checked(&a, &[sign * limit])?;
                assert_eq!(x[0].to_bits(), (sign * f64::MAX).to_bits());
                let err = f.solve_checked(&a, &[sign * limit.next_up()]).unwrap_err();
                assert!(
                    err.to_string().contains("non-finite linear solution"),
                    "{err}"
                );
                let (x, _) = f.solve_checked(&a, &[-0.])?;
                *bits = x[0].to_bits();
                Ok(())
            })?;
            assert_eq!(results, [(-0.0_f64).to_bits(); 20]);
        }
        Ok(())
    }

    #[test]
    fn refine_only_when_the_unscaled_backward_error_requires_it() {
        // Wilkinson growth in the last U column spoils the first dense solve.
        let n = 31;
        let mut a = Matrix::new(n);
        for i in 0..n {
            for j in 0..i {
                a.add(i, j, -0.99);
            }
            if i < n - 1 {
                a.add(i, i, 1.);
            }
            a.add(i, n - 1, 1.);
        }
        let b: Vec<_> = (0..n).map(|i| (i + 1) as f64 / 7.).collect();
        let mut f = Factorization::new(&a, &Backend::Auto).unwrap();
        let initial = f.apply(&a, &b).unwrap();
        assert!(a.backward_error(&initial, &b) > REFINEMENT_GATE);
        let (refined, _) = f.solve_checked(&a, &b).unwrap();
        assert!(a.backward_error(&refined, &b) <= REFINEMENT_GATE);

        let exact: Vec<_> = (0..n).map(|i| a.get(i, n - 1)).collect();
        let initial = f.apply(&a, &exact).unwrap();
        assert!(a.backward_error(&initial, &exact) <= REFINEMENT_GATE);
        let (accepted, _) = f.solve_checked(&a, &exact).unwrap();
        assert!(accepted
            .iter()
            .zip(initial)
            .all(|(v, w)| v.to_bits() == w.to_bits()));
    }

    #[test]
    fn large_schur_interface_retains_independent_local_blocks() {
        let n = 128;
        let mut a = Matrix::new(n);
        for i in 0..n / 2 {
            a.add(i, i, 3.);
            a.add(i, i + n / 2, 0.5);
            a.add(i + n / 2, i, 1.);
            a.add(i + n / 2, i + n / 2, 4.);
        }
        for num_workers in [1, 20] {
            let (x, m) = solve(
                &a,
                &vec![1.; n],
                &Backend::Schur {
                    border: (n / 2..n).collect(),
                    num_workers,
                },
            )
            .unwrap();
            assert!(!m.sparse_fallback);
            assert!(a.backward_error(&x, &vec![1.; n]) < 1e-15);
        }
    }
    #[test]
    fn partition_currents_use_star_factors_and_satisfy_every_kcl_row() {
        let rail = 3;
        let mut a = Matrix::new(7);
        a.add(rail, rail, 4.);
        for (port, pads, sign) in [(1, [0, 5], 1.), (4, [2, 6], -1.)] {
            a.add(rail, port, sign);
            a.add(port, port, 1.);
            a.add(port, rail, -0.25);
            for i in pads {
                a.add(i, i, 2.);
                a.add(i, rail, -0.5);
                a.add(port, i, 0.125);
            }
        }
        let solution = [1., 2., -1., 4., 3., 2., 0.5];
        let rhs = a.product(&solution);
        for num_workers in [1, 2, 4] {
            let backend = Backend::Schur {
                border: vec![rail],
                num_workers,
            };
            let mut f = Factorization::new(&a, &backend).unwrap();
            assert!(matches!(&f.factors, Factors::Star(star) if star.aggregates.len()==2));
            assert_eq!(f.solve(&a, &rhs).unwrap().0, solution);
        }
    }

    #[test]
    fn packed_capacitance_copies_support_device_and_contact_stamps() {
        let mut cap = Matrix::new(3);
        cap.add(0, 0, 2.);
        cap.add(0, 2, -1.);
        cap.add(2, 2, 1.);
        cap.freeze();

        let mut jac = cap.clone();
        jac.add(0, 0, 0.25);
        assert!(jac.flat.is_some());
        jac.add(0, 1, -0.25);
        assert_eq!(jac.row(0), &[(0, 2.25), (1, -0.25), (2, -1.)]);
        assert!(jac.row(1).is_empty());
        assert_eq!(jac.row(2), &[(2, 1.)]);

        let mut merged = cap.clone();
        merged.replace_row(2, vec![]);
        merged.add_scaled(&cap, -1.);
        assert_eq!(merged.row(0), &[(0, 0.), (2, 0.)]);
        assert_eq!(merged.row(2), &[(2, -1.)]);
        assert_eq!(cap.row(0), &[(0, 2.), (2, -1.)]);
        assert_eq!(cap.row(2), &[(2, 1.)]);
    }

    #[test]
    fn chunked_product_rounds_subnormal_ties_and_overflow_bit_exactly() -> Result<()> {
        let tiny = f64::from_bits(1);
        let half_max = f64::MAX / 2.;
        // Halfway products round to the even significand, including signed zero.
        let cases = [
            (0.5, -tiny, -0.),
            (0.5, tiny, 0.),
            (0.5, 3. * tiny, f64::from_bits(2)),
            (0.5, -3. * tiny, -f64::from_bits(2)),
            (2., half_max, f64::MAX),
            (2., half_max.next_up(), f64::INFINITY),
            (2., -half_max.next_up(), f64::NEG_INFINITY),
            (1., -0., -0.),
        ];
        // Exercise every worker and a short tail in both row layouts.
        let chunk = 4 * CHUNK_ROWS;
        let n = 20 * chunk + cases.len();
        let mut a = Matrix::new(n);
        let mut x = vec![0.; n];
        for (j, &(coefficient, input, _)) in cases.iter().enumerate() {
            x[j] = input;
            for start in (0..n).step_by(chunk) {
                a.add(start + j, j, coefficient);
            }
        }
        let mut out = vec![0.; n];
        for frozen in [false, true] {
            if frozen {
                a.freeze();
            }
            for workers in [1, 20] {
                out.fill(f64::NAN);
                a.product_into(&x, &mut out, workers)?;
                for (i, &value) in out.iter().enumerate() {
                    let expected = cases.get(i % chunk).map_or(-0., |case| case.2);
                    assert_eq!(
                        value.to_bits(),
                        expected.to_bits(),
                        "row {i}, {workers} workers, frozen={frozen}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn chunked_product_preserves_row_order_and_empty_rows() -> Result<()> {
        let n = 8 * CHUNK_ROWS + 1;
        let mut a = Matrix::new(n);
        for j in 0..n {
            a.add(CHUNK_ROWS, j, [1e16, 1., -1e16][j % 3]);
        }
        a.add(n - 1, 0, -1.);
        let x = vec![1.; n];
        let reference = a.product(&x);
        let mut out = vec![f64::NAN; n];
        let check = |a: &Matrix, out: &mut [f64]| -> Result<()> {
            for workers in [1, 3, 7, 13, 20] {
                a.product_into(&x, out, workers)?;
                assert!(reference
                    .iter()
                    .zip(&*out)
                    .all(|(a, b)| a.to_bits() == b.to_bits()));
            }
            Ok(())
        };
        check(&a, &mut out)?;
        a.freeze();
        check(&a, &mut out)
    }

    #[test]
    fn epoch_pool_joins_panics_and_reuses_helpers_after_errors() {
        let mut touched = [false; 8];
        let payload = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let _scope = wide_spin_scope(true);
            parallel(&mut touched, 8, 1, |i, flag| {
                *flag = true;
                match i {
                    0 => std::panic::panic_any(73usize),
                    1 => panic!("helper panic"),
                    2 => Err(error("later error")),
                    _ => Ok(()),
                }
            })
        }))
        .unwrap_err();
        assert_eq!(payload.downcast_ref::<usize>(), Some(&73));
        assert!(touched.iter().all(|&v| v));
        assert!(!WIDE_SPIN.get());

        for first in [1, 0, 2] {
            touched.fill(false);
            let result = parallel(&mut touched, 8, 1, |i, flag| {
                *flag = true;
                if i == 1 && first == 1 {
                    panic!("helper panic");
                }
                if i >= first {
                    return Err(error(format!("offset {i}")));
                }
                Ok(())
            });
            let expected = if first == 1 {
                error("local block worker panicked")
            } else {
                error(format!("offset {first}"))
            };
            assert_eq!(result, Err(expected));
            assert!(touched.iter().all(|&v| v));
        }
    }

    #[test]
    fn epoch_pool_joins_and_reuses_helper_when_panic_payload_drop_panics() {
        struct Payload(Arc<AtomicUsize>);
        impl Drop for Payload {
            fn drop(&mut self) {
                self.0.fetch_add(1, Ordering::Relaxed);
                std::panic::panic_any(Payload(self.0.clone()));
            }
        }

        // Bound both joins so a lost completion or a dead helper fails the test.
        let (done, joined) = std::sync::mpsc::channel();
        let caller = std::thread::spawn(move || {
            let drops = Arc::new(AtomicUsize::new(0));
            let mut ids = [None; 2];
            let result = parallel(&mut ids, 2, 1, |i, id| {
                *id = Some(std::thread::current().id());
                if i == 1 {
                    std::panic::panic_any(Payload(drops.clone()));
                }
                Ok(())
            });
            assert_eq!(result, Err(error("local block worker panicked")));
            assert_eq!(drops.load(Ordering::Relaxed), 1);
            let mut reused = [None; 2];
            parallel(&mut reused, 2, 1, |_, id| {
                *id = Some(std::thread::current().id());
                Ok(())
            })
            .unwrap();
            assert_eq!(ids, reused);
            done.send(()).unwrap();
        });
        joined.recv_timeout(Duration::from_secs(10)).unwrap();
        caller.join().unwrap();
    }

    #[test]
    fn epoch_pool_rolls_over_before_stop_and_rebuilds_helpers() -> Result<()> {
        // Seed a fresh pool just before its last usable generation.
        let last = u64::from(u32::MAX - 1) * GENERATION;
        let old = WORKERS.with_borrow_mut(|pool| {
            *pool = WorkerPool::default();
            pool.shared
                .epoch
                .store(last - GENERATION, Ordering::Relaxed);
            pool.shared.clone()
        });
        let mut visits = [0; 20];
        for (workers, generation) in [(20, last), (2, GENERATION), (20, 2 * GENERATION)] {
            parallel(&mut visits, workers, 1, |_, n| {
                *n += 1;
                Ok(())
            })?;
            WORKERS.with_borrow(|pool| {
                assert_eq!(
                    pool.shared.epoch.load(Ordering::Acquire),
                    generation + (workers - 1) as u64
                );
                assert_eq!(Arc::ptr_eq(&old, &pool.shared), generation == last);
            });
        }
        assert_eq!(old.epoch.load(Ordering::Acquire), STOP);
        assert_eq!(visits, [3; 20]);
        Ok(())
    }

    #[test]
    fn hot_spin_covers_serial_work_and_cancels_on_scope_exit() {
        // The old hot scope now changes only the caller's join policy.
        assert!(!WIDE_SPIN.get());
        let scope = wide_spin_scope(true);
        assert!(WIDE_SPIN.get());
        assert_eq!(HELPER_SPIN, Duration::from_micros(20));
        // Work done on the caller consumes the budget before the join.
        parallel(&mut [(); 2], 2, 1, |i, _| {
            if i == 0 {
                std::thread::sleep(BURST_GAP * 2);
            }
            Ok(())
        })
        .unwrap();
        assert!(WORKERS.with_borrow(|pool| pool.last_wide_join.is_none()));
        {
            let _nested = wide_spin_scope(false);
            assert!(!WIDE_SPIN.get());
        }
        assert!(WIDE_SPIN.get());
        drop(scope);
        assert!(!WIDE_SPIN.get());
    }

    fn wait_for_parked_helpers(count: usize) {
        WORKERS.with_borrow(|pool| {
            assert_eq!(pool.helpers.len(), count);
            while !pool.helpers.iter().all(|h| h.parked.load(Ordering::SeqCst)) {
                std::thread::sleep(BURST_GAP);
            }
        });
    }

    #[test]
    fn epoch_pool_hot_helper_parks_resumes_and_stops() {
        let (done, joined) = std::sync::mpsc::channel();
        let caller = std::thread::spawn(move || {
            let shared = WORKERS.with_borrow(|pool| pool.shared.clone());
            let run = || {
                let mut ids = [None; 2];
                parallel(&mut ids, 2, 1, |_, id| {
                    *id = Some(std::thread::current().id());
                    Ok(())
                })
                .unwrap();
                ids[1].unwrap()
            };
            let scope = wide_spin_scope(true);
            let helper = run();
            // Long gaps still park, even within a transient stage.
            wait_for_parked_helpers(1);
            assert_eq!(run(), helper);
            drop(scope);
            wait_for_parked_helpers(1);
            let _scope = wide_spin_scope(true);
            assert_eq!(run(), helper);
            // STOP must also reach a helper that may still be spinning.
            WORKERS.with_borrow_mut(|pool| *pool = WorkerPool::default());
            while Arc::strong_count(&shared) != 1 {
                std::thread::sleep(BURST_GAP);
            }
            assert_eq!(shared.epoch.load(Ordering::Acquire), STOP);
            done.send(()).unwrap();
        });
        joined.recv_timeout(Duration::from_secs(10)).unwrap();
        caller.join().unwrap();
    }

    #[test]
    fn epoch_pool_parks_after_burst_resumes_and_stops() {
        let (done, joined) = std::sync::mpsc::channel();
        let caller = std::thread::spawn(move || {
            let shared = WORKERS.with_borrow(|pool| pool.shared.clone());
            let mut visits = [0; 20];
            for _ in 0..2 {
                for _ in 0..32 {
                    parallel_indexed_jobs(visits.iter_mut(), 20, |_, n| {
                        *n += 1;
                        Ok(())
                    })
                    .unwrap();
                }
                wait_for_parked_helpers(19);
            }
            assert_eq!(visits, [64; 20]);
            // Drop the pool with helpers parked. Each helper releases its
            // reference only after leaving the worker loop.
            WORKERS.with_borrow_mut(|pool| *pool = WorkerPool::default());
            while Arc::strong_count(&shared) != 1 {
                std::thread::sleep(BURST_GAP);
            }
            done.send(()).unwrap();
        });
        joined.recv_timeout(Duration::from_secs(10)).unwrap();
        caller.join().unwrap();
    }

    #[test]
    fn epoch_pool_repeated_mixed_width_dispatches_match_serial_bits() -> Result<()> {
        let mut expected = [-0_f64; 103];
        let mut actual = expected;
        for step in 0..96 {
            let workers = [1, 4, 8, 20, 6, 12, 2, 20][step % 8];
            let _scope = wide_spin_scope(step % 2 == 0);
            let update = |i: usize, value: &mut f64| {
                if !i.is_multiple_of(11) {
                    *value = *value * -0.71 + (i + step) as f64 / 13.;
                }
                Ok(())
            };
            parallel(&mut expected, 1, 1, update)?;
            parallel(&mut actual, workers, 1, update)?;
            assert_eq!(
                actual.map(f64::to_bits),
                expected.map(f64::to_bits),
                "step {step}"
            );
        }
        Ok(())
    }

    #[test]
    fn sticky_jobs_keep_contiguous_homes_and_steal_past_a_stalled_failure() -> Result<()> {
        for workers in [12, 20, 4] {
            // Lockstep lanes cannot steal. Each persistent thread should
            // receive the same contiguous home on consecutive passes.
            let barrier = std::sync::Barrier::new(workers);
            let mut owners = vec![None; 3 * workers];
            let mut previous = None;
            for _ in 0..2 {
                sticky_jobs(owners.iter_mut(), workers, |owner| {
                    *owner = Some(std::thread::current().id());
                    barrier.wait();
                    Ok(())
                })?;
                for home in owners.as_chunks::<3>().0 {
                    assert!(home.iter().all(|id| *id == home[0]));
                }
                assert_eq!(previous.get_or_insert_with(|| owners.clone()), &owners);
            }

            let (release, stalled) = std::sync::mpsc::channel();
            let mut gate = Some(stalled);
            let jobs = (0..3 * workers).map(|i| (i, if i == 0 { gate.take() } else { None }));
            let result = sticky_jobs(jobs, workers, |(i, gate)| {
                if i % 3 == 0 {
                    barrier.wait();
                }
                if let Some(gate) = gate {
                    gate.recv_timeout(Duration::from_secs(10)).unwrap();
                    return Err(error("first"));
                }
                if i == 1 {
                    release.send(()).unwrap();
                    panic!("later stolen job");
                }
                Ok(())
            });
            assert_eq!(result, Err(error("first")));
        }
        Ok(())
    }

    #[test]
    fn indexed_jobs_skewed_work_matches_serial_slots_and_reduction_bits() -> Result<()> {
        fn run(len: usize, workers: usize) -> Result<(Vec<u64>, u64)> {
            let mut out = vec![f64::NAN; len];
            parallel_indexed_jobs(out.iter_mut().enumerate(), workers, |job_id, (i, slot)| {
                assert_eq!(i, job_id);
                // Concentrate expensive work on a few indices. Cancellation
                // makes the final sum sensitive to the order of the merge.
                let steps = if i % 20 == 0 { 8192 } else { i % 7 + 1 };
                let mut value = (i + 1) as f64 / 13.;
                for k in 0..steps {
                    value = value * -0.71 + k as f64 / 17.;
                }
                *slot = match i % 4 {
                    1 => 1e16,
                    3 => -1e16,
                    _ => value,
                };
                Ok(())
            })?;
            let total = out.iter().fold(0., |sum, &value| sum + value);
            Ok((out.into_iter().map(f64::to_bits).collect(), total.to_bits()))
        }

        let _scope = wide_spin_scope(true);
        for len in [97, 401] {
            let serial = run(len, 1)?;
            for workers in [4, 7, 20] {
                assert_eq!(run(len, workers)?, serial, "{len} jobs, {workers} workers");
            }
        }
        Ok(())
    }

    #[test]
    fn indexed_jobs_steal_past_a_stalled_failure_and_report_lowest_id() {
        for workers in [1, 4, 7, 20] {
            let (release, stalled) = std::sync::mpsc::channel();
            let mut gate = Some(stalled);
            // Under round-robin assignment job 3 + workers would be stuck
            // behind job 3. Pass the receiver only to the stalled job.
            let jobs = (0..64).map(|i| if i == 3 { gate.take() } else { None });
            let result = parallel_indexed_jobs(jobs, workers, |job_id, gate| {
                if let Some(gate) = gate {
                    if workers > 1 {
                        gate.recv_timeout(Duration::from_secs(10)).unwrap();
                    }
                } else if job_id == 3 + workers {
                    release.send(()).unwrap();
                } else {
                    return Ok(());
                }
                Err(error(format!("failure {job_id}")))
            });
            assert_eq!(result, Err(error("failure 3")), "{workers} workers");
        }
    }

    #[test]
    fn indexed_jobs_choose_the_lowest_id_across_errors_and_panics() {
        let caller = std::thread::current().id();
        for workers in [1, 7, 20] {
            for panic_first in [false, true] {
                let barrier = std::sync::Barrier::new(workers);
                let mut failed = vec![false; workers + 1];
                let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    parallel_indexed_jobs(failed.iter_mut(), workers, |job_id, flag| {
                        // Give every lane one claim. Only the caller succeeds
                        // in the first wave, so it must take the last job.
                        if workers > 1 && job_id < workers {
                            barrier.wait();
                            if std::thread::current().id() == caller {
                                return Ok(());
                            }
                        }
                        *flag = true;
                        if (job_id < workers) == panic_first {
                            std::panic::panic_any(job_id);
                        }
                        Err(error(format!("failure {job_id}")))
                    })
                }));
                assert_eq!(failed[workers], workers > 1);
                let first = failed.iter().position(|&v| v).unwrap();
                assert!(first < workers);
                if panic_first {
                    assert_eq!(outcome.unwrap_err().downcast_ref::<usize>(), Some(&first));
                } else {
                    assert_eq!(outcome.unwrap(), Err(error(format!("failure {first}"))));
                }
            }
        }
    }

    #[test]
    fn epoch_pool_selects_the_earliest_failing_claim_after_resizing() {
        for workers in [4, 20, 8, 4] {
            let barrier = std::sync::Barrier::new(workers);
            // Give every lane a failing claim after a successful prefix.
            let result = parallel_indexed_jobs(0..160, workers, |i, _| {
                if i < 131 {
                    return Ok(());
                }
                barrier.wait();
                Err(error(format!("claim {i}")))
            });
            assert_eq!(result, Err(error("claim 131")));
        }
    }

    #[test]
    fn parallel_jobs_select_errors_by_claim_index_even_when_the_caller_fails() {
        let caller = std::thread::current().id();
        let barrier = std::sync::Barrier::new(20);
        let mut failed = [false; 21];
        let result = parallel_jobs(failed.iter_mut().enumerate(), 20, |(i, flag)| {
            // Each helper fails on its first claim. Only the caller can
            // reach job 20, so its failure must lose to an earlier one.
            if i < 20 {
                barrier.wait();
                if std::thread::current().id() == caller {
                    return Ok(());
                }
            }
            *flag = true;
            Err(error(format!("job {i}")))
        });
        assert!(failed[20]);
        let first = failed.iter().position(|&v| v).unwrap();
        assert_eq!(result, Err(error(format!("job {first}"))));
    }

    #[test]
    fn indexed_jobs_preserve_filtered_indices_for_send_only_items() -> Result<()> {
        use std::cell::Cell;

        // Exercise empty and partially filled inline slices, then heap storage
        // for both jobs and lanes. Cell is Send but cannot be shared.
        for (len, stride) in [(30, 31), (128, 19), (128, 3), (401, 2)] {
            let run = |workers| -> Result<Vec<u64>> {
                let mut values = vec![Cell::new(-0.0_f64); len];
                let jobs = values
                    .iter_mut()
                    .enumerate()
                    .filter(|(i, _)| (i + 1) % stride == 0);
                parallel_indexed_jobs(jobs, workers, |i, (original, value)| {
                    assert_eq!(original + 1, (i + 1) * stride);
                    value.set(value.get() + (i + 1) as f64 / 13.);
                    Ok(())
                })?;
                Ok(values.iter().map(|v| v.get().to_bits()).collect())
            };
            let serial = run(1)?;
            assert_eq!(run(20)?, serial);
            assert_eq!(run(33)?, serial);
        }
        Ok(())
    }

    #[test]
    fn small_chunks_stay_on_caller_without_changing_signed_zero_bits() -> Result<()> {
        let caller = std::thread::current().id();
        let run = |workers, n| -> Result<Vec<u64>> {
            let mut values = vec![-0.; n];
            parallel_chunks(&mut values, CHUNK_ROWS, workers, |start, rows| {
                if n < 2 * CHUNK_ROWS {
                    assert_eq!(std::thread::current().id(), caller);
                }
                for (i, v) in rows.iter_mut().enumerate() {
                    if (start + i) % 5 != 0 {
                        *v -= (start + i) as f64 / 13.;
                    }
                }
            })?;
            Ok(values.into_iter().map(f64::to_bits).collect())
        };
        for n in [2 * CHUNK_ROWS - 1, 2 * CHUNK_ROWS, 20 * CHUNK_ROWS + 1] {
            let expected = run(1, n)?;
            assert_eq!(expected[0], (-0_f64).to_bits());
            assert_eq!(run(20, n)?, expected);
        }
        Ok(())
    }

    #[test]
    fn parallel_tiles_drain_while_the_caller_is_stalled() -> Result<()> {
        for workers in [2, 12, 20] {
            let (release, stalled) = std::sync::mpsc::channel();
            let len = 4 * workers * 3 + 1;
            let mut slots: Vec<_> = (0..len).map(|_| (None, None)).collect();
            slots[0].0 = Some(stalled);
            parallel(&mut slots, workers, 3, |i, (gate, result)| {
                if let Some(rx) = gate {
                    for _ in 0..2 {
                        rx.recv_timeout(Duration::from_secs(10)).unwrap();
                    }
                }
                // Index 7 would be stuck behind 0 in a static slice. With
                // two lanes it also starts the first unseeded tile, so a
                // round-robin assignment would block here too.
                if i == 7 || i == len - 1 {
                    release.send(()).unwrap();
                }
                assert!(result.replace(i).is_none());
                Ok(())
            })?;
            assert!(slots.iter().enumerate().all(|(i, s)| s.1 == Some(i)));
        }
        Ok(())
    }

    #[test]
    fn workers_keep_their_partitions_and_threads_between_dispatches() {
        let run = |workers| {
            let mut ids = [None; 20];
            parallel(&mut ids, workers, 1, |_, id| {
                *id = Some(std::thread::current().id());
                Ok(())
            })
            .unwrap();
            ids
        };
        let all = run(20);
        for workers in [1, 4, 8, 20] {
            // Initial tiles stay on their lanes across dispatches. Later
            // tiles can migrate as a unit among the same helper threads.
            let tiles = if workers == 1 {
                1
            } else {
                (4 * workers).min(20)
            };
            for ids in [run(workers), run(workers)] {
                let mut offset = 0;
                for tile in 0..tiles {
                    let len = 20 / tiles + usize::from(tile < 20 % tiles);
                    let owner = ids[offset];
                    if tile < workers {
                        assert_eq!(owner, all[tile]);
                    }
                    assert!(all[..workers].contains(&owner));
                    assert!(ids[offset..offset + len].iter().all(|&id| id == owner));
                    offset += len;
                }
                assert_eq!(offset, ids.len());
            }
        }
        assert_eq!(
            all.into_iter()
                .collect::<std::collections::HashSet<_>>()
                .len(),
            20
        );
        let mut touched = [false; 20];
        assert!(parallel(&mut touched, 20, 1, |i, flag| {
            *flag = true;
            if i == 1 {
                return Err(error("worker failure"));
            }
            Ok(())
        })
        .is_err());
        assert!(touched.into_iter().all(|v| v));
        assert_eq!(all, run(20));
    }
}
