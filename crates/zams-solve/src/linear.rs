//! Sparse assembly, pivoted direct solves and bordered block elimination.
use crate::sparse_lu::{CscPattern, HelixLu, LuStats, RefactorStatus};
use crate::{error, Result};
use std::collections::BTreeMap;
use std::time::{Duration, Instant};

pub(crate) const CHUNK_ROWS: usize = 2048;
pub(crate) const CHUNK_CSC: usize = 4096;

// Error-free sum of two binary64 values (in the absence of overflow).
pub(crate) fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let bb = sum - a;
    (sum, (a - (sum - bb)) + (b - bb))
}

#[derive(Clone, Debug)]
pub struct Matrix {
    rows: Vec<Vec<(usize, f64)>>,
    flat: Option<FlatRows>,
}
#[derive(Clone, Debug)]
struct FlatRows {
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
    pub(crate) fn freeze(&mut self) {
        let mut offsets = vec![0];
        for row in &self.rows {
            offsets.push(offsets.last().unwrap() + row.len());
        }
        self.flat = Some(FlatRows {
            offsets: offsets.into(),
            entries: std::mem::take(&mut self.rows)
                .into_iter()
                .flatten()
                .collect(),
        });
    }
    pub(crate) fn slot(&self, i: usize, j: usize) -> usize {
        self.row_slots(i).start + self.row(i).binary_search_by_key(&j, |p| p.0).unwrap()
    }
    pub(crate) fn checked_entry_mut(&mut self, i: usize, j: usize) -> Option<&mut f64> {
        let flat = self.flat.as_mut()?;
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
    pub(crate) fn entries_mut(&mut self) -> &mut [(usize, f64)] {
        &mut self.flat.as_mut().unwrap().entries
    }
    pub fn add(&mut self, i: usize, j: usize, v: f64) {
        if v == 0. {
            return;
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
        self.rows()
            .map(|r| r.iter().map(|&(j, v)| v * x[j]).sum())
            .collect()
    }
    pub(crate) fn product_into(&self, x: &[f64], out: &mut [f64], workers: usize) -> Result<()> {
        assert_eq!(out.len(), self.dim());
        parallel_chunks(out, CHUNK_ROWS, workers, |start, rows| {
            for (i, value) in rows.iter_mut().enumerate() {
                *value = self.row(start + i).iter().map(|&(j, v)| v * x[j]).sum();
            }
        })
    }
    pub(crate) fn replace_row(&mut self, i: usize, row: Vec<(usize, f64)>) {
        self.rows[i] = row
    }
    pub(crate) fn add_scaled(&mut self, other: &Self, f: f64) {
        for (i, row) in other.rows.iter().enumerate() {
            for &(j, v) in row {
                self.add(i, j, f * v)
            }
        }
    }
    pub fn backward_error(&self, x: &[f64], b: &[f64]) -> f64 {
        self.rows()
            .zip(b)
            .map(|(row, &rhs)| {
                let mut ax = 0.;
                let mut scale = rhs.abs();
                for &(j, v) in row {
                    ax += v * x[j];
                    scale += (v * x[j]).abs();
                }
                if !ax.is_finite() || !scale.is_finite() {
                    f64::INFINITY
                } else if scale == 0. {
                    0.
                } else {
                    (ax - rhs).abs() / scale
                }
            })
            .fold(0., f64::max)
    }

    // Accumulate b-Ax with error-free product and sum residuals. The value
    // callback also permits checking a direct CSC update against its new values.
    fn compensated_residual(
        &self,
        x: &[f64],
        b: &[f64],
        residual: &mut [f64],
        value: impl Fn(usize, f64) -> f64,
    ) -> f64 {
        let mut eta = 0_f64;
        let mut slot = 0;
        for (i, row) in self.rows().enumerate() {
            let mut sum = b[i];
            let mut tail = 0.;
            let mut scale = b[i].abs();
            for &(j, stored) in row {
                let a = value(slot, stored);
                slot += 1;
                let term = -a * x[j];
                let next = sum + term;
                let hi = next - sum;
                tail += ((sum - (next - hi)) + (term - hi)) + (-a).mul_add(x[j], -term);
                sum = next;
                scale += term.abs();
            }
            residual[i] = sum + tail;
            if !residual[i].is_finite() || !scale.is_finite() {
                return f64::INFINITY;
            }
            if scale > 0. {
                eta = eta.max(residual[i].abs() / scale);
            }
        }
        eta
    }
}

// Rebuild the numerical graph from this stamp. Structural zero slots can
// couple homogeneous source constraints to driven blocks during pivoting.
// HELIX computes fresh matching and row/column scales from the live values.
// Keep this factor private: its slots cannot serve subsequent CSC updates.
fn fresh_solve(a: &Matrix, b: &[f64], value: impl Fn(usize, f64) -> f64) -> Result<Vec<f64>> {
    let mut live = Matrix::new(a.dim());
    let mut slot = 0;
    for (i, row) in a.rows().enumerate() {
        for &(j, v) in row {
            live.add(i, j, value(slot, v));
            slot += 1;
        }
    }
    let lu = Lu::sparse(&live, 1)?;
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
    let solve = |r: &[f64]| {
        let mut y = lu.solve(r);
        // Pivoting across a prescribed voltage can pollute an exact zero.
        for (i, row) in live.rows().enumerate() {
            if let &[(j, v)] = row {
                y[j] = r[i] / v;
            }
        }
        Ok(y)
    };
    let mut x = solve(&rhs)?;
    let eta = refine_solution(
        &mut x,
        |x, r| a.compensated_residual(x, &rhs, r, &value),
        solve,
    )?;
    if eta > 1e-10 || x.iter().any(|v| !v.is_finite()) {
        return Err(error("fresh LU failed backward error check"));
    }
    for v in &mut x {
        *v /= lift;
    }
    Ok(x)
}

const REFINEMENT_GATE: f64 = 1e-13;

// Called only when the inexpensive original-coordinate backward error fails
// its gate. Keep the best iterate, including the original if correction stalls.
fn refine_solution(
    x: &mut Vec<f64>,
    measure: impl Fn(&[f64], &mut [f64]) -> f64,
    mut solve: impl FnMut(&[f64]) -> Result<Vec<f64>>,
) -> Result<f64> {
    let mut residual = vec![0.; x.len()];
    let mut eta = measure(x, &mut residual);
    for _ in 0..2 {
        if eta <= REFINEMENT_GATE || !eta.is_finite() {
            break;
        }
        let mut candidate = solve(&residual)?;
        for (v, &old) in candidate.iter_mut().zip(x.iter()) {
            *v += old;
        }
        let next = measure(&candidate, &mut residual);
        if next >= eta || !next.is_finite() {
            break;
        }
        *x = candidate;
        eta = next;
    }
    Ok(eta)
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

struct Dense {
    n: usize,
    lu: Vec<f64>,
    piv: Vec<usize>,
}
impl Dense {
    fn factor(a: &Matrix) -> Result<Self> {
        let n = a.dim();
        let mut lu = vec![0.; n * n];
        let mut piv = Vec::with_capacity(n);
        for (i, r) in a.rows().enumerate() {
            for &(j, v) in r {
                lu[i * n + j] = v
            }
        }
        for k in 0..n {
            let p = (k..n)
                .max_by(|&i, &j| lu[i * n + k].abs().total_cmp(&lu[j * n + k].abs()))
                .unwrap();
            pivot(lu[p * n + k])?;
            piv.push(p);
            for j in 0..n {
                lu.swap(k * n + j, p * n + j)
            }
            for i in k + 1..n {
                let m = lu[i * n + k] / lu[k * n + k];
                lu[i * n + k] = m;
                for j in k + 1..n {
                    lu[i * n + j] -= m * lu[k * n + j]
                }
            }
        }
        Ok(Self { n, lu, piv })
    }
    fn solve(&self, b: &[f64]) -> Vec<f64> {
        let mut x = b.to_vec();
        let n = self.n;
        for (i, &p) in self.piv.iter().enumerate() {
            x.swap(i, p)
        }
        for i in 0..n {
            for j in 0..i {
                x[i] -= self.lu[i * n + j] * x[j]
            }
        }
        for i in (0..n).rev() {
            for j in i + 1..n {
                x[i] -= self.lu[i * n + j] * x[j]
            }
            x[i] /= self.lu[i * n + i]
        }
        x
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
/// Reusable sparse factorization for row-assembled Newton matrices. Analyze
/// once per structure, factor on the first iteration of each stage, and
/// refactor on later iterations. Matrix slots may cross through numeric zero.
pub struct SparseFactor {
    backend: HelixLu,
    reach: crate::sparse_lu::Reach,
    work: Vec<f64>,
    chunk_errors: Vec<f64>,
    slots: crate::sparse_lu::PatternMap,
    csc_to_csr: Vec<usize>,
    long_rows: Vec<(usize, std::ops::Range<usize>)>,
    residual_segments: Vec<(std::ops::Range<usize>, [f64; 2])>,
    values: Vec<f64>,
}

impl SparseFactor {
    pub fn analyze(a: &Matrix) -> Result<Self> {
        Self::analyze_matrix(a, true)
    }

    fn analyze_matrix(a: &Matrix, numeric_matching: bool) -> Result<Self> {
        let slots = CscPattern::from_matrix(a)?;
        let mut values = vec![0.; a.nnz()];
        let mut csc_to_csr = vec![0; values.len()];
        for (csr, ((_, v), &dst)) in a.rows().flatten().zip(&slots.csr_to_csc).enumerate() {
            if numeric_matching {
                values[dst] = *v;
            }
            csc_to_csr[dst] = csr;
        }
        let backend =
            HelixLu::analyze_pattern(&slots.pattern, numeric_matching.then_some(&values), 1)?;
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
                    residual_segments.push((k..end.min(k + 256), [0.; 2]));
                }
                long_rows.push((i, first..residual_segments.len()));
            }
            offset = end;
        }
        Ok(Self {
            reach: crate::sparse_lu::Reach::new(a.dim()),
            work: vec![0.; a.dim()],
            chunk_errors: vec![0.; a.dim().div_ceil(512)],
            csc_to_csr,
            long_rows,
            residual_segments,
            backend,
            slots,
            values,
        })
    }

    pub(crate) fn csr_to_csc(&self) -> &[usize] {
        &self.slots.csr_to_csc
    }

    fn load(&mut self, a: &Matrix) -> Result<()> {
        let pattern = &self.slots.pattern;
        if a.dim() != pattern.n || a.nnz() != self.values.len() {
            return Err(error("sparse matrix structure changed"));
        }
        let mut slots = self.slots.csr_to_csc.iter();
        for (i, row) in a.rows().enumerate() {
            for &(j, v) in row {
                let dst = *slots.next().unwrap();
                if j >= pattern.n
                    || pattern.row_idx[dst] != i
                    || !(pattern.col_ptr[j]..pattern.col_ptr[j + 1]).contains(&dst)
                {
                    return Err(error("sparse matrix structure changed"));
                }
                self.values[dst] = v;
            }
        }
        Ok(())
    }

    pub fn factor(&mut self, a: &Matrix) -> Result<()> {
        self.load(a)?;
        self.backend.factor(&self.values)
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
            return self.backend.update(iter, columns, |s| v[s]);
        }
        let entries = &a.flat.as_ref().unwrap().entries;
        self.backend
            .update(iter, columns, |s| entries[self.csc_to_csr[s]].1)
    }

    pub(crate) fn factor_csc(&mut self, v: &[f64]) -> Result<()> {
        self.backend.factor(v)
    }
    pub(crate) fn refactor_csc(&mut self, v: &[f64]) -> Result<RefactorStatus> {
        self.backend.refactor(v)
    }

    // Verify the correction against the assembled (unscaled) CSC values.
    // CSR supplies row traversal order for independent residual reductions.
    pub(crate) fn solve_csc(
        &mut self,
        a: &Matrix,
        csc: &[f64],
        b: &[f64],
        workers: usize,
    ) -> Result<Vec<f64>> {
        let mut x = b.to_vec();
        self.backend
            .solve_activity(&mut x, &mut self.work, &mut self.reach);
        let flat = a.flat.as_ref().unwrap();
        let sum = |slots: std::ops::Range<usize>, mut scale: f64| {
            let mut ax = 0.;
            for s in slots {
                let term = csc[self.slots.csr_to_csc[s]] * x[flat.entries[s].0];
                ax += term;
                scale += term.abs();
            }
            [ax, scale]
        };
        parallel(&mut self.residual_segments, workers, 2, |_, (range, v)| {
            *v = sum(range.clone(), 0.);
            Ok(())
        })?;
        parallel(&mut self.chunk_errors, workers, 2, |chunk, err| {
            *err = 0.;
            let start = chunk * 512;
            for (offset, &rhs) in b[start..b.len().min(start + 512)].iter().enumerate() {
                let i = start + offset;
                let row = flat.offsets[i]..flat.offsets[i + 1];
                let [ax, scale] = if row.len() < 2048 {
                    sum(row, rhs.abs())
                } else {
                    let k = self.long_rows.binary_search_by_key(&i, |r| r.0).unwrap();
                    let parts = &self.residual_segments[self.long_rows[k].1.clone()];
                    parts.iter().fold([0., rhs.abs()], |[ax, scale], (_, v)| {
                        [ax + v[0], scale + v[1]]
                    })
                };
                let residual = rhs - ax;
                if !residual.is_finite() || !scale.is_finite() {
                    return Err(error("non-finite CSC residual"));
                }
                if scale > 0. {
                    *err = f64::max(*err, residual.abs() / scale);
                }
            }
            Ok(())
        })?;
        let eta = self.chunk_errors.iter().copied().fold(0., f64::max);
        if eta > REFINEMENT_GATE {
            let map = &self.slots.csr_to_csc;
            let eta = refine_solution(
                &mut x,
                |x, r| a.compensated_residual(x, b, r, |s, _| csc[map[s]]),
                |r| {
                    let mut d = r.to_vec();
                    self.backend
                        .solve_activity(&mut d, &mut self.work, &mut self.reach);
                    Ok(d)
                },
            )?;
            if eta > 1e-10 {
                if let Ok(y) = fresh_solve(a, b, |s, _| csc[map[s]]) {
                    return Ok(y);
                }
                let kappa = self.backend.estimate_kappa_1(csc);
                return Err(error(format!("CSC solve failed backward error check (eta={eta:e}, estimated kappa_1={kappa:e})")));
            }
        }
        Ok(x)
    }

    pub fn refactor(&mut self, a: &Matrix) -> Result<RefactorStatus> {
        self.load(a)?;
        self.backend.refactor(&self.values)
    }

    pub fn solve(&self, rhs: &mut [f64], work: &mut [f64]) {
        self.backend.solve(rhs, work)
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
            pivot -= multiplier * upper;
            leaves.push((diag, multiplier, upper));
        }
        (pivot != 0. && pivot.is_finite()).then_some(Self {
            rail,
            pivot,
            leaves,
        })
    }

    fn solve(&self, b: &[f64]) -> Vec<f64> {
        let mut x = b.to_vec();
        let mut rail_rhs = b[self.rail];
        for (i, &(_, multiplier, _)) in self.leaves.iter().enumerate() {
            if i != self.rail {
                rail_rhs -= multiplier * b[i];
            }
        }
        let rail = rail_rhs / self.pivot;
        for (i, &(diag, _, upper)) in self.leaves.iter().enumerate() {
            if i != self.rail {
                x[i] = (b[i] - upper * rail) / diag;
            }
        }
        x[self.rail] = rail;
        x
    }
}

enum Lu {
    Dense(Dense),
    Sparse(Box<SparseFactor>),
    Star(DirectStar),
}
impl Lu {
    fn new(a: &Matrix, sparse: bool) -> Result<Self> {
        Self::with_workers(a, sparse, 1)
    }
    fn with_workers(a: &Matrix, sparse: bool, workers: usize) -> Result<Self> {
        if a.dim() <= 32 && !sparse {
            Ok(Self::Dense(Dense::factor(a)?))
        } else if let Some(star) = DirectStar::factor(a) {
            Ok(Self::Star(star))
        } else {
            Self::sparse(a, workers)
        }
    }

    fn sparse(a: &Matrix, workers: usize) -> Result<Self> {
        let mut factor = SparseFactor::analyze(a)?;
        factor.backend.set_workers(workers);
        factor.factor(a)?;
        Ok(Self::Sparse(Box::new(factor)))
    }

    fn solve(&self, b: &[f64]) -> Vec<f64> {
        match self {
            Self::Dense(f) => f.solve(b),
            Self::Star(f) => f.solve(b),
            Self::Sparse(f) => {
                let mut rhs = b.to_vec();
                f.solve(&mut rhs, &mut vec![0.; b.len()]);
                rhs
            }
        }
    }
    fn nnz(&self) -> usize {
        match self {
            Self::Star(f) => 3 * f.leaves.len() - 2,
            Self::Dense(f) => f.lu.iter().filter(|&&v| v != 0.).count(),
            Self::Sparse(f) => {
                let stats = f.stats();
                stats.nnz_l + stats.nnz_u + stats.nnz_off_block - f.slots.pattern.n
            }
        }
    }
}

// Solves on a caller thread share its helpers for their entire lifetime.
// Mailboxes carry only one borrowed operation at a time. All submitted work
// is joined before the operation or its disjoint slices can go out of scope.
struct Job {
    data: *mut (),
    len: usize,
    offset: usize,
    op: *const (),
    run: unsafe fn(&Job) -> Result<()>,
}
// SAFETY: parallel constructs Job only for Send elements and a Sync closure,
// splits exclusive slices, and waits for every completion, including panics.
unsafe impl Send for Job {}
// One producer and one consumer, alternating strictly. A condvar avoids
// allocating channel waiter records when a worker (or its caller) parks.
struct Mailbox<T>(std::sync::Mutex<Option<T>>, std::sync::Condvar);

impl<T> Mailbox<T> {
    fn new() -> std::sync::Arc<Self> {
        std::sync::Arc::new(Self(Default::default(), Default::default()))
    }
    fn put(&self, value: T) {
        *self.0.lock().unwrap() = Some(value);
        self.1.notify_one();
    }
    fn take(&self) -> T {
        let mut slot = self.0.lock().unwrap();
        loop {
            if let Some(value) = slot.take() {
                return value;
            }
            slot = self.1.wait(slot).unwrap();
        }
    }
}
struct Worker {
    send: std::sync::Arc<Mailbox<Option<Job>>>,
    done: std::sync::Arc<Mailbox<Result<()>>>,
}
impl Drop for Worker {
    fn drop(&mut self) {
        self.send.put(None);
    }
}
impl Worker {
    fn new() -> Self {
        let send = Mailbox::<Option<Job>>::new();
        let done = Mailbox::new();
        let (jobs, reply) = (send.clone(), done.clone());
        std::thread::spawn(move || {
            while let Some(job) = jobs.take() {
                let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    // SAFETY: the caller keeps both borrows alive until done.
                    unsafe { (job.run)(&job) }
                }))
                .unwrap_or_else(|_| Err(error("local block worker panicked")));
                reply.put(outcome);
            }
        });
        Self { send, done }
    }
}
thread_local! {
    static WORKERS: std::cell::RefCell<Vec<Worker>> = const {std::cell::RefCell::new(Vec::new())};
}
// The matrix dimensions determine chunk boundaries. The pool only decides
// which worker owns each complete chunk, including a short final chunk.
pub(crate) fn parallel_chunks<T: Send>(
    values: &mut [T],
    size: usize,
    workers: usize,
    op: impl Fn(usize, &mut [T]) + Sync,
) -> Result<()> {
    parallel_jobs(
        values.chunks_mut(size).enumerate(),
        workers,
        |(chunk, part)| {
            op(chunk * size, part);
            Ok(())
        },
    )
}

// Claim disjoint borrows lazily. Only iterator advancement is serialized,
// and the worker tokens are zero-sized even on a many-core host.
pub(crate) fn parallel_jobs<I: Iterator + Send>(
    mut jobs: I,
    workers: usize,
    op: impl Fn(I::Item) -> Result<()> + Sync,
) -> Result<()> {
    let count = workers.min(jobs.size_hint().1.unwrap_or(workers));
    if count <= 1 {
        return jobs.try_for_each(op);
    }
    let pending = std::sync::Mutex::new(jobs);
    parallel(&mut vec![(); count], count, 1, |_, ()| loop {
        let job = pending.lock().unwrap().next();
        match job {
            Some(job) => op(job)?,
            None => return Ok(()),
        }
    })?;
    Ok(())
}

pub(crate) fn all_rows(
    rows: usize,
    workers: usize,
    predicate: impl Fn(usize) -> bool + Sync,
) -> Result<bool> {
    if workers <= 1 || rows <= CHUNK_ROWS {
        return Ok((0..rows).all(predicate));
    }
    use std::sync::atomic::{AtomicBool, Ordering};
    let passed = AtomicBool::new(true);
    parallel_jobs((0..rows).step_by(CHUNK_ROWS), workers, |start| {
        if !(start..rows.min(start + CHUNK_ROWS)).all(&predicate) {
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
    unsafe fn invoke<T, F: Fn(usize, &mut T) -> Result<()>>(job: &Job) -> Result<()> {
        // SAFETY: constructed below with these exact T and F types.
        let slice = unsafe { std::slice::from_raw_parts_mut(job.data.cast::<T>(), job.len) };
        let op = unsafe { &*job.op.cast::<F>() };
        slice
            .iter_mut()
            .enumerate()
            .try_for_each(|(i, v)| op(job.offset + i, v))
    }
    let count = workers.min((items.len() / min_chunk).max(1));
    if count <= 1 {
        items
            .iter_mut()
            .enumerate()
            .try_for_each(|(i, v)| op(i, v))?;
        return Ok(Duration::ZERO);
    }
    WORKERS.with_borrow_mut(|pool| {
        while pool.len() < count - 1 {
            pool.push(Worker::new());
        }
        // Give every requested worker a nonempty partition, including when
        // the number of parameters (or blocks) is not a multiple of count.
        let chunk = items.len() / count;
        let extra = items.len() % count;
        let (first, mut tail) = items.split_at_mut(chunk + usize::from(extra > 0));
        let mut offset = first.len();
        let mut result = Ok(());
        for (i, worker) in pool[..count - 1].iter().enumerate() {
            let (part, rest) = tail.split_at_mut(chunk + usize::from(i + 1 < extra));
            tail = rest;
            let len = part.len();
            worker.send.put(Some(Job {
                data: part.as_mut_ptr().cast(),
                len,
                offset,
                op: (&op as *const F).cast(),
                run: invoke::<T, F>,
            }));
            offset += len;
        }
        let main = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            first.iter_mut().enumerate().try_for_each(|(i, v)| op(i, v))
        }));
        let wait = Instant::now();
        for worker in &pool[..count - 1] {
            result = result.and(worker.done.take());
        }
        main.unwrap_or_else(|p| std::panic::resume_unwind(p))?;
        result.map(|()| wait.elapsed())
    })
}

// Batch costs vary with limiter branches and with heterogeneous CPU cores.
// Hand out another exclusive batch as soon as a worker finishes its last.
pub(crate) fn parallel_batches<T: Send>(
    items: &mut [T],
    workers: usize,
    op: impl Fn(&mut T) -> Result<()> + Sync,
) -> Result<()> {
    if workers <= 1 || items.len() <= 1 {
        return items.iter_mut().try_for_each(op);
    }
    // Retain spatial locality across adjacent panels.
    let per_claim = (items.len() / workers / 8).max(1);
    parallel_jobs(items.chunks_mut(per_claim), workers, |chunk| {
        chunk.iter_mut().try_for_each(&op)
    })
}

struct PortRow {
    index: usize,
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
}
struct Block {
    ids: Vec<usize>,
    lu: Lu,
    response: BTreeMap<usize, Vec<f64>>,
    coupling: Vec<(usize, usize, f64)>,
}
struct Bordered {
    border: Vec<usize>,
    blocks: Vec<Block>,
    interface: Lu,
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
    pub(crate) fn with_workers(a: &Matrix, backend: &Backend, mut workers: usize) -> Result<Self> {
        let mut m = Metrics {
            structural_nnz: a.nnz(),
            ..Default::default()
        };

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
                let lu = Lu::with_workers(a, matches!(backend, Backend::Sparse), workers)?;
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
    pub(crate) fn symbolic_sparse(a: &Matrix, workers: usize) -> Result<Self> {
        let factor = SparseFactor::analyze_matrix(a, false)?;
        Ok(Self {
            factors: Factors::Direct(Lu::Sparse(Box::new(factor))),
            metrics: Metrics {
                structural_nnz: a.nnz(),
                ..Default::default()
            },
            workers,
        })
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
                    for &(j, c) in a.row(i) {
                        if j != rail && j != i && c != 0. {
                            port.edges += 1;
                            response -= c * local[j].1;
                        }
                    }
                    port.value = response / local[i].0;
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
                for &(i, c) in &coupling {
                    d -= c * local[i].1;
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
        let mut loc = vec![None; a.dim()];
        let mut groups = Vec::new();
        for i in 0..a.dim() {
            if boundary[i].is_some() || loc[i].is_some() {
                continue;
            }
            let mut ids = vec![i];
            loc[i] = Some((groups.len(), 0));
            let mut k = 0;
            while k < ids.len() {
                for &j in &graph[ids[k]] {
                    if loc[j].is_none() {
                        loc[j] = Some((groups.len(), ids.len()));
                        ids.push(j);
                    }
                }
                k += 1;
            }
            groups.push(ids);
        }
        // A dense response vector per touched interface column can dwarf
        // the original matrix. Estimate its storage before allocating any.
        let mut touched = vec![usize::MAX; border.len()];
        let mut response_slots = 0usize;
        let mut interface_cols = vec![0usize; groups.len()];
        for (p, ids) in groups.iter().enumerate() {
            for &i in ids {
                for &(j, v) in a.row(i) {
                    if let Some(k) = boundary[j].filter(|&k| v != 0. && touched[k] != p) {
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
                if let Some((p, _)) = loc[j].filter(|&(p, _)| v != 0. && last_row[p] != k) {
                    last_row[p] = k;
                    interface_terms = interface_terms.saturating_add(interface_cols[p]);
                }
            }
        }
        if response_slots.max(interface_terms) > a.nnz().saturating_mul(8) {
            return Err(error("Schur responses exceed sparse storage budget"));
        }
        let mut blocks: Vec<_> = (0..groups.len()).map(|_| None).collect();
        m.worker_wait += parallel(&mut blocks, workers, 4, |p, out| {
            let ids = &groups[p];
            let mut local = Matrix::new(ids.len());
            let mut response = BTreeMap::new();
            for (i, &global) in ids.iter().enumerate() {
                for &(j, v) in a.row(global) {
                    if v == 0. {
                        continue;
                    }
                    if let Some(k) = boundary[j] {
                        response.entry(k).or_insert_with(|| vec![0.; ids.len()])[i] = v;
                    } else {
                        local.add(i, loc[j].unwrap().1, v);
                    }
                }
            }
            let lu = Lu::new(&local, false)?;
            for w in response.values_mut() {
                *w = lu.solve(w);
            }
            *out = Some(Block {
                ids: ids.clone(),
                lu,
                response,
                coupling: vec![],
            });
            Ok(())
        })?;
        let mut blocks: Vec<_> = blocks.into_iter().flatten().collect();
        let mut interface = Matrix::new(border.len());
        for (k, &i) in border.iter().enumerate() {
            for &(j, c) in a.row(i) {
                if let Some(l) = boundary[j] {
                    interface.add(k, l, c);
                } else {
                    let (p, l) = loc[j].unwrap();
                    blocks[p].coupling.push((k, l, c));
                }
            }
        }
        for block in &blocks {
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
                    interface.add(k, j, -c * w[l]);
                }
            }
        }
        let interface = Lu::new(&interface, false)?;
        m.factor_nnz += interface.nnz();
        Ok(Factors::Bordered(Bordered {
            border: border.to_vec(),
            blocks,
            interface,
        }))
    }
    fn apply(&mut self, a: &Matrix, b: &[f64]) -> Result<Vec<f64>> {
        match &mut self.factors {
            Factors::Direct(Lu::Sparse(f)) => {
                let mut x = b.to_vec();
                f.backend.solve_activity(&mut x, &mut f.work, &mut f.reach);
                Ok(x)
            }
            Factors::Direct(lu) => Ok(lu.solve(b)),
            Factors::Star(f) => {
                let mut x = b.to_vec();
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
                let mut local = vec![Vec::new(); f.blocks.len()];
                parallel(&mut local, self.workers, 4, |p, out| {
                    let block = &f.blocks[p];
                    *out = block
                        .lu
                        .solve(&block.ids.iter().map(|&i| b[i]).collect::<Vec<_>>());
                    Ok(())
                })?;
                let mut rhs: Vec<_> = f.border.iter().map(|&i| b[i]).collect();
                for (block, y) in f.blocks.iter().zip(&local) {
                    for &(k, l, c) in &block.coupling {
                        rhs[k] -= c * y[l];
                    }
                }
                let rail = f.interface.solve(&rhs);
                let mut x = vec![0.; b.len()];
                for (&i, &v) in f.border.iter().zip(&rail) {
                    x[i] = v;
                }
                for (block, y) in f.blocks.iter().zip(local) {
                    for (l, &i) in block.ids.iter().enumerate() {
                        x[i] = y[l]
                            - block
                                .response
                                .iter()
                                .map(|(&j, w)| w[l] * rail[j])
                                .sum::<f64>();
                    }
                }
                Ok(x)
            }
        }
    }
    pub(crate) fn solve(&mut self, a: &Matrix, b: &[f64]) -> Result<(Vec<f64>, Metrics)> {
        match self.solve_checked(a, b) {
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
                self.solve_checked(a, b)
            }
            result => result,
        }
    }
    fn solve_checked(&mut self, a: &Matrix, b: &[f64]) -> Result<(Vec<f64>, Metrics)> {
        let start = Instant::now();
        let mut x = self.apply(a, b)?;
        let mut residual = a.backward_error(&x, b);
        if residual > REFINEMENT_GATE {
            residual = refine_solution(
                &mut x,
                |x, r| a.compensated_residual(x, b, r, |_, v| v),
                |r| self.apply(a, r),
            )?;
        }
        if x.iter().any(|v| !v.is_finite()) || residual > 1e-10 {
            if let Some(f) = self.sparse_numeric() {
                if let Ok(y) = fresh_solve(a, b, |_, v| v) {
                    let mut metrics = self.metrics;
                    metrics.sparse_fallback = true;
                    metrics.rail_solve = start.elapsed();
                    return Ok((y, metrics));
                }
                let kappa = f.backend.estimate_kappa_1(&Csc::from(a).values);
                return Err(error(format!("linear solve failed backward error check (eta={residual:e}, estimated kappa_1={kappa:e})")));
            }
            return Err(error("linear solve failed backward error check"));
        }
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

/// Rectangular sparse elimination for differentiated constraints at a jump.
/// State columns precede derivative columns. Derivative gauges can be free;
/// a free state or an incompatible constraint is an initialization error.
pub(crate) fn constrained_state(
    mut equations: Vec<(BTreeMap<usize, f64>, f64, f64)>,
    n: usize,
    verify: bool,
) -> Result<Vec<f64>> {
    // Structural zeros must not hide one-variable equations.
    for (row, _, _) in &mut equations {
        row.retain(|_, v| *v != 0.);
    }
    // Redundant nonlinear constraints need only agree at the root. Intermediate
    // Newton tangents can intersect different right-hand sides.
    let original = verify.then(|| equations.clone());
    let mut pivots = vec![];
    for j in 0..2 * n {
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
        let Some((p, _, _)) = p else { continue };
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
                    let z = other.get(&k).unwrap_or(&0.) - m * a;
                    if z == 0. {
                        other.remove(&k);
                    } else {
                        other.insert(k, z);
                    }
                }
            }
        }
        pivots.push(j);
    }
    let mut x = vec![0.; 2 * n];
    let mut free = vec![true; 2 * n];
    for (i, &j) in pivots.iter().enumerate().rev() {
        let (r, b, _) = &equations[i];
        free[j] = r.range(j + 1..).any(|(&k, &v)| v != 0. && free[k]);
        x[j] = (b - r.range(j + 1..).map(|(&k, v)| x[k] * v).sum::<f64>()) / r[&j];
    }
    if free[..n].iter().any(|&f| f) {
        return Err(error("underdetermined jump state"));
    }
    for (r, b, absolute_floor) in original.into_iter().flatten() {
        let residual = r.iter().map(|(&i, v)| v * x[i]).sum::<f64>() - b;
        let scale = b.abs() + r.iter().map(|(&i, v)| (v * x[i]).abs()).sum::<f64>();
        if !residual.is_finite() || residual.abs() > absolute_floor + 1e-10 * scale.max(1e-30) {
            return Err(error("incompatible charge and algebraic constraints"));
        }
    }
    x.truncate(n);
    Ok(x)
}

#[cfg(test)]
mod worker_tests {
    use super::*;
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
        assert!(fresh_solve(&a, &rhs, |_, _| 0.).is_err());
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
        a.compensated_residual(
            &[1. - delta, 1., 1.],
            &[1., 1., 0.],
            &mut residual,
            |_, v| v,
        );
        assert_eq!(residual, [delta * delta, delta, 0.]);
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
    fn chunked_product_preserves_row_order_and_empty_rows() -> Result<()> {
        let n = 2 * CHUNK_ROWS + 1;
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
            let ids = run(workers);
            assert_eq!(ids, run(workers));
            let mut distinct = ids.to_vec();
            distinct.dedup();
            assert_eq!(distinct, all[..workers]);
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
