//! Real sparse P A Pᵀ = L D Lᵀ with a fixed symmetric AMD ordering.
//!
//! Analyze a CSC pattern once with [`SparseLdltSymbolic::analyze`]. Each
//! [`SparseLdltSymbolic::workspace`] borrows that plan and owns all storage
//! needed to refactor new stamps and solve any number of right-hand sides.
//! Use [`SparseLdlt::solve_certified_into`] to require a normwise backward
//! error bound before publishing a solution.
//! Signed 1×1 pivots support quasi-definite MNA. Matrices requiring pivoting
//! should be retried with [`HelixLu`](crate::sparse_lu::HelixLu) on full CSC.

use crate::{
    linear::compensated_row,
    policy::LDL_PIVOT_TOL,
    sparse_lu::{ordering, CscPattern},
    BranchPool,
};
use std::fmt;

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the portable hash private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

const NONE: usize = usize::MAX;
const SYMMETRY_TOL: f64 = 64. * f64::EPSILON;

/// Errors carry no allocated strings. Column numbers are in caller order.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum LdltError {
    Dimension,
    InvalidPattern,
    AsymmetricPattern,
    AsymmetricValues,
    WrongWorkspace,
    NotFactored,
    NonFinite,
    PivotBreakdown { column: usize, pivot: f64 },
}

impl fmt::Display for LdltError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Dimension => "empty system or mismatched LDLᵀ dimensions",
            Self::InvalidPattern => "invalid CSC offsets, row index or duplicate entry",
            Self::AsymmetricPattern => "missing transpose entry in full symmetric CSC",
            Self::AsymmetricValues => "asymmetric values in full symmetric CSC",
            Self::WrongWorkspace => "LDLᵀ workspace belongs to a different symbolic plan",
            Self::NotFactored => "no valid LDLᵀ factorization",
            Self::NonFinite => "non-finite LDLᵀ input or arithmetic",
            Self::PivotBreakdown { column, pivot } => {
                return write!(f, "LDLᵀ 1×1 pivot breakdown at column {column} ({pivot:e}). Retry with nonsymmetric HelixLu");
            }
        })
    }
}

impl std::error::Error for LdltError {}

type Result<T> = std::result::Result<T, LdltError>;

/// Certificate for one RHS, independent of previous work on the same lane.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LdltReport {
    pub min_abs_pivot: f64,
    /// max_i |b - Ax|ᵢ / (|b| + |A||x|)ᵢ, using compensated residuals.
    pub backward_error: f64,
    /// SHA-256 of the original-order solution as little-endian binary64 words.
    pub sha256: [u8; 32],
}

/// Optional normwise accuracy policy for one RHS.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LdltCertOptions {
    /// A finite, positive bound. `None` selects the ordinary solve.
    pub max_backward_error: Option<f64>,
    /// Maximum corrections after the initial trial. Defaults to two.
    /// Zero checks the initial solution without attempting a correction.
    pub max_refinement_steps: usize,
}

impl Default for LdltCertOptions {
    fn default() -> Self {
        Self {
            max_backward_error: None,
            max_refinement_steps: 2,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LdltCertReport {
    /// The usual componentwise report for the final solution.
    pub report: LdltReport,
    /// ‖Ax − b‖∞ / (‖A‖∞ ‖x‖∞ + ‖b‖∞), absent when the gate is disabled.
    pub normwise_backward_error: Option<f64>,
    pub refinement_steps: usize,
}

/// Separate from [`LdltError`] so existing matches on solve errors stay exhaustive.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum LdltCertError {
    Solve(LdltError),
    InvalidMaxBackwardError,
    /// Retry with pivoted [`HelixLu`](crate::sparse_lu::HelixLu) on full CSC.
    CertificationFailed {
        /// Last normwise error, or infinity if arithmetic failed.
        backward_error: f64,
        max_backward_error: f64,
        refinement_steps: usize,
    },
}

impl fmt::Display for LdltCertError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Solve(e) => e.fmt(f),
            Self::InvalidMaxBackwardError => {
                f.write_str("LDLᵀ max_backward_error must be finite and positive")
            }
            Self::CertificationFailed {
                backward_error,
                max_backward_error,
                refinement_steps,
            } => write!(
                f,
                "LDLᵀ backward error {backward_error:e} exceeds {max_backward_error:e} after {refinement_steps} refinement steps. Retry with pivoted HelixLu"
            ),
        }
    }
}

impl std::error::Error for LdltCertError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Solve(e) => Some(e),
            _ => None,
        }
    }
}

/// Counts and extrema over successful operations on one workspace or sweep.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LdltStats {
    /// Structural entries of A after expanding triangular input.
    pub nnz_a: usize,
    /// Strict L plus one diagonal slot per pivot, as in HelixLu's L count.
    pub nnz_l: usize,
    /// nnz_l / nnz_a, independent of the supplied triangle.
    pub fill_ratio: f64,
    /// Scalar arithmetic in one complete numeric factorization.
    pub refactor_flops: u64,
    pub symbolic_count: u64,
    pub numeric_factor_count: u64,
    pub solve_count: u64,
    /// Positive infinity until the first successful factorization.
    pub min_abs_pivot: f64,
    pub max_backward_error: f64,
    /// Starting at 32 zero bytes, SHA-256(previous || solution digest) in
    /// declaration order. Identical for serial and pooled execution.
    pub sha256: [u8; 32],
}

impl LdltStats {
    pub fn sha256_hex(&self) -> String {
        portable_sha::hex(&self.sha256)
    }

    fn record_factor(&mut self, min: f64) {
        self.numeric_factor_count += 1;
        self.min_abs_pivot = self.min_abs_pivot.min(min);
    }

    fn record_solve(&mut self, report: &LdltReport) {
        self.solve_count += 1;
        self.max_backward_error = self.max_backward_error.max(report.backward_error);
        self.sha256 = portable_sha::sha256_bytes([self.sha256, report.sha256].as_flattened());
    }
}

/// One numeric stamp with one or more contiguous RHS vectors in caller order.
pub struct LdltSystem<'a> {
    pub values: &'a [f64],
    pub rhs: &'a [f64],
}

#[derive(Debug)]
pub struct LdltSolution {
    /// Consecutive solution vectors, in the same layout as the input RHSs.
    pub x: Vec<f64>,
    pub reports: Vec<LdltReport>,
}

#[derive(Debug)]
pub struct LdltSweep {
    pub solutions: Vec<LdltSolution>,
    pub stats: LdltStats,
}

/// Immutable symbolic data. All factor indices refer to elimination order.
#[derive(Debug)]
pub struct SparseLdltSymbolic {
    perm: Vec<usize>,
    parent: Vec<usize>,
    input_len: usize,
    // Full rows of PAPᵀ. Each pair names a permuted column and an input slot.
    // Keep the original column order for compensated residuals.
    a_ptr: Vec<usize>,
    entries: Vec<(usize, usize)>,
    mirrors: Vec<(usize, usize)>,
    l_col_ptr: Vec<usize>,
    l_row_idx: Vec<usize>,
    // The topological order for every row is shared by all numeric lanes.
    reach_ptr: Vec<usize>,
    work_pattern: Vec<usize>,
    refactor_flops: u64,
}

impl SparseLdltSymbolic {
    /// A single stored triangle implies reflection. If both triangles occur,
    /// every off-diagonal must have exactly one transpose slot. Rows within a
    /// column may be unsorted. Omitted diagonals are numeric zeros.
    pub fn analyze(a: &CscPattern) -> Result<Self> {
        Self::build(a, false)
    }

    /// Require explicit transpose entries even for a one-sided pattern.
    pub fn analyze_full(a: &CscPattern) -> Result<Self> {
        Self::build(a, true)
    }

    fn build(a: &CscPattern, require_full: bool) -> Result<Self> {
        let n = a.n;
        if n == 0 || a.row_idx.is_empty() || n.checked_add(1) != Some(a.col_ptr.len()) {
            return Err(LdltError::Dimension);
        }
        if a.col_ptr[0] != 0
            || a.col_ptr[n] != a.row_idx.len()
            || a.col_ptr.windows(2).any(|p| p[0] > p[1])
        {
            return Err(LdltError::InvalidPattern);
        }

        // Scanning columns makes every row sorted, including on unsorted CSC.
        let column = |j: usize| {
            let slots = a.col_ptr[j]..a.col_ptr[j + 1];
            slots.clone().zip(a.row_idx[slots].iter().copied())
        };
        let mut rows = vec![Vec::new(); n];
        let (mut upper, mut lower) = (false, false);
        for j in 0..n {
            for (p, i) in column(j) {
                if i >= n || rows[i].last().is_some_and(|&(col, _)| col == j) {
                    return Err(LdltError::InvalidPattern);
                }
                upper |= i < j;
                lower |= i > j;
                rows[i].push((j, p));
            }
        }
        let mut mirrors = Vec::new();
        if require_full || (upper && lower) {
            // Visit the transpose of each row in order, advancing one cursor
            // per column. This also catches surplus entries on either side.
            let mut next = vec![0; n];
            for (i, row) in rows.iter().enumerate() {
                for &(j, p) in row {
                    let Some(&(r, q)) = rows[j].get(next[j]) else {
                        return Err(LdltError::AsymmetricPattern);
                    };
                    if r != i {
                        return Err(LdltError::AsymmetricPattern);
                    }
                    next[j] += 1;
                    if i < j {
                        mirrors.push((p, q));
                    }
                }
            }
        } else {
            for (j, row) in rows.iter_mut().enumerate() {
                for (p, i) in column(j) {
                    if i != j {
                        row.push((i, p));
                    }
                }
                row.sort_unstable();
            }
        }

        // AMD symmetrizes its input. Identity matching preserves node IDs
        // for its deterministic tie breaks and never permutes just one side.
        let mut inverse: Vec<_> = (0..n).collect();
        let perm = ordering::amd(a, &inverse);
        for (k, &i) in perm.iter().enumerate() {
            inverse[i] = k;
        }
        let mut a_ptr = vec![0; n + 1];
        let mut entries = Vec::with_capacity(rows.iter().map(Vec::len).sum());
        for (k, &i) in perm.iter().enumerate() {
            entries.extend(rows[i].iter().map(|&(j, p)| (inverse[j], p)));
            a_ptr[k + 1] = entries.len();
        }
        drop(rows);

        // A row of strict L is the union of paths from earlier neighbors
        // to k. The first visit to a root identifies its parent. Stop at
        // marked paths and prepend the new paths, child before parent.
        let mut parent = vec![NONE; n];
        let mut seen = inverse;
        seen.fill(NONE);
        let mut l_col_ptr = vec![0; n + 1];
        let mut reach_ptr = vec![0; n + 1];
        let mut work_pattern = Vec::new();
        for k in 0..n {
            for &(mut j, _) in &entries[a_ptr[k]..a_ptr[k + 1]] {
                let start = work_pattern.len();
                while j < k && seen[j] != k {
                    seen[j] = k;
                    if parent[j] == NONE {
                        parent[j] = k;
                    }
                    work_pattern.push(j);
                    l_col_ptr[j + 1] += 1;
                    j = parent[j];
                }
                work_pattern[start..].reverse();
            }
            work_pattern[reach_ptr[k]..].reverse();
            reach_ptr[k + 1] = work_pattern.len();
        }

        // A column with m multipliers performs m(m-1)/2 multiply-subtract
        // updates, m scales, m diagonal updates and one reciprocal.
        let mut refactor_flops = n as u64;
        for j in 0..n {
            let m = l_col_ptr[j + 1] as u64;
            refactor_flops += m * (m + 2);
            l_col_ptr[j + 1] += l_col_ptr[j];
        }
        let mut l_row_idx = vec![0; work_pattern.len()];
        let mut next = seen;
        next.copy_from_slice(&l_col_ptr[..n]);
        for k in 0..n {
            for &j in &work_pattern[reach_ptr[k]..reach_ptr[k + 1]] {
                l_row_idx[next[j]] = k;
                next[j] += 1;
            }
        }
        Ok(Self {
            perm,
            parent,
            input_len: a.row_idx.len(),
            a_ptr,
            entries,
            mirrors,
            l_col_ptr,
            l_row_idx,
            reach_ptr,
            work_pattern,
            refactor_flops,
        })
    }

    pub fn dim(&self) -> usize {
        self.perm.len()
    }

    /// Original node at each elimination position.
    pub fn perm(&self) -> &[usize] {
        &self.perm
    }

    /// First strict L row of each column, or usize::MAX at a root.
    pub fn parent(&self) -> &[usize] {
        &self.parent
    }

    /// CSC offsets of strict L. Adjacent differences are the column counts.
    pub fn l_col_ptr(&self) -> &[usize] {
        &self.l_col_ptr
    }

    pub fn l_row_idx(&self) -> &[usize] {
        &self.l_row_idx
    }

    fn row(&self, k: usize) -> &[(usize, usize)] {
        &self.entries[self.a_ptr[k]..self.a_ptr[k + 1]]
    }

    fn initial_stats(&self) -> LdltStats {
        let nnz_a = self.entries.len();
        let nnz_l = self.l_row_idx.len() + self.dim();
        LdltStats {
            nnz_a,
            nnz_l,
            fill_ratio: nnz_l as f64 / nnz_a as f64,
            refactor_flops: self.refactor_flops,
            symbolic_count: 1,
            numeric_factor_count: 0,
            solve_count: 0,
            min_abs_pivot: f64::INFINITY,
            max_backward_error: 0.,
            sha256: [0; 32],
        }
    }

    pub fn workspace(&self) -> SparseLdlt<'_> {
        let n = self.dim();
        SparseLdlt {
            plan: self,
            l_val: vec![0.; self.l_row_idx.len()],
            d_inv: vec![0.; n],
            work_y: vec![0.; n],
            work_flag: vec![0; n],
            stamp: vec![0.; self.input_len],
            words: vec![[0; 8]; n],
            pivot_min: None,
            stats: self.initial_stats(),
        }
    }

    /// Reject even a same-sized workspace if its slot map belongs to another plan.
    pub fn factor_into(&self, values: &[f64], ws: &mut SparseLdlt<'_>) -> Result<()> {
        if !std::ptr::eq(self, ws.plan) {
            ws.pivot_min = None;
            return Err(LdltError::WrongWorkspace);
        }
        ws.refactor(values)
    }

    /// Allocate one workspace per active lane and return owned results in
    /// corner order. Each stamp is factored once for all its RHS vectors.
    pub fn solve_sweep(
        &self,
        systems: &[LdltSystem<'_>],
        workers: usize,
    ) -> crate::Result<LdltSweep> {
        if systems.is_empty() {
            return Err(crate::error("empty LDLᵀ sweep"));
        }
        let solutions = BranchPool::map_sweep(
            systems.len(),
            workers,
            || Ok(self.workspace()),
            |ws, index| {
                let system = &systems[index];
                let failure = |e| crate::error(format!("LDLᵀ corner {index} failed with {e}"));
                let n = self.dim();
                if system.rhs.is_empty() || !system.rhs.len().is_multiple_of(n) {
                    return Err(failure(LdltError::Dimension));
                }
                ws.refactor(system.values).map_err(failure)?;
                let mut x = vec![0.; system.rhs.len()];
                let mut reports = Vec::with_capacity(x.len() / n);
                for (b, out) in system.rhs.chunks_exact(n).zip(x.chunks_exact_mut(n)) {
                    reports.push(ws.solve_into(b, out).map_err(failure)?);
                }
                Ok(LdltSolution { x, reports })
            },
        )?;
        let mut stats = self.initial_stats();
        for point in &solutions {
            stats.record_factor(point.reports[0].min_abs_pivot);
            for report in &point.reports {
                stats.record_solve(report);
            }
        }
        Ok(LdltSweep { solutions, stats })
    }
}

/// A private numeric factor and scratch for one immutable symbolic plan.
pub struct SparseLdlt<'a> {
    plan: &'a SparseLdltSymbolic,
    l_val: Vec<f64>,
    d_inv: Vec<f64>,
    work_y: Vec<f64>,
    // First unfilled CSC slot of each column during up-looking elimination.
    work_flag: Vec<usize>,
    stamp: Vec<f64>,
    words: Vec<[u8; 8]>,
    // None invalidates all solves, including after a failed refactor.
    pivot_min: Option<f64>,
    stats: LdltStats,
}

impl SparseLdlt<'_> {
    pub fn stats(&self) -> LdltStats {
        self.stats
    }

    /// Refactor in the original CSC slot order with no heap allocation.
    /// Full stamps must agree within 64 epsilons relative to the larger
    /// magnitude. Use the lower half of PAPᵀ and retain both for residuals.
    /// A pivot must exceed LDL_PIVOT_TOL times the largest absolute input
    /// entry or previously accepted pivot, whichever is greater.
    pub fn refactor(&mut self, values: &[f64]) -> Result<()> {
        self.pivot_min = None;
        let a = self.plan;
        if values.len() != a.input_len {
            return Err(LdltError::Dimension);
        }
        let mut scale = 0_f64;
        for &v in values {
            if !v.is_finite() {
                return Err(LdltError::NonFinite);
            }
            scale = scale.max(v.abs());
        }
        for &(p, q) in &a.mirrors {
            let (x, y) = (values[p], values[q]);
            if (x - y).abs() > SYMMETRY_TOL * x.abs().max(y.abs()) {
                return Err(LdltError::AsymmetricValues);
            }
        }

        self.work_y.fill(0.);
        self.work_flag.copy_from_slice(&a.l_col_ptr[..a.dim()]);
        let mut min = f64::INFINITY;
        for (k, &column) in a.perm.iter().enumerate() {
            for &(j, p) in a.row(k) {
                if j <= k {
                    self.work_y[j] = values[p];
                }
            }
            let mut d = std::mem::take(&mut self.work_y[k]);
            // Solve L(0..k) y = A(k, 0..k)ᵀ. Each touched accumulator
            // is consumed once. Only the already written prefix of column
            // j can contribute, and its next slot is exactly L(k,j).
            for &j in &a.work_pattern[a.reach_ptr[k]..a.reach_ptr[k + 1]] {
                let y = std::mem::take(&mut self.work_y[j]);
                let end = self.work_flag[j];
                for p in a.l_col_ptr[j]..end {
                    self.work_y[a.l_row_idx[p]] -= self.l_val[p] * y;
                }
                let l = y * self.d_inv[j];
                d -= l * y;
                self.l_val[end] = l;
                self.work_flag[j] += 1;
            }
            if !d.is_finite() {
                return Err(LdltError::NonFinite);
            }
            let inv = d.recip();
            if d.abs() <= LDL_PIVOT_TOL * scale || !inv.is_finite() {
                return Err(LdltError::PivotBreakdown { column, pivot: d });
            }
            self.d_inv[k] = inv;
            min = min.min(d.abs());
            scale = scale.max(d.abs());
        }
        self.stamp.copy_from_slice(values);
        self.pivot_min = Some(min);
        self.stats.record_factor(min);
        Ok(())
    }

    /// Solve in caller coordinates. Repeated RHSs reuse the same factor.
    /// Errors leave the caller's output and successful solve count intact.
    pub fn solve_into(&mut self, rhs: &[f64], out: &mut [f64]) -> Result<LdltReport> {
        let min_abs_pivot = self.prepare_solve(rhs, out)?;
        self.solve_permuted()?;
        let (backward_error, _) = self.residual::<false>(rhs)?;
        Ok(self.finish_solve(out, min_abs_pivot, backward_error))
    }

    /// Certify against the CSC values from the last successful refactor.
    /// The zero solution for a zero RHS has zero error. Each correction
    /// solves A Δx = b − Ax with the same factor and checks the updated x.
    /// No trial changes `out`, the digest or solve statistics until accepted.
    /// Uses only the workspace storage, including during refinement.
    /// Non-finite solutions or residuals cannot be corrected and request
    /// an immediate retry with [`HelixLu`](crate::sparse_lu::HelixLu).
    pub fn solve_certified_into(
        &mut self,
        rhs: &[f64],
        out: &mut [f64],
        options: LdltCertOptions,
    ) -> std::result::Result<LdltCertReport, LdltCertError> {
        let Some(limit) = options.max_backward_error else {
            return Ok(LdltCertReport {
                report: self.solve_into(rhs, out).map_err(LdltCertError::Solve)?,
                normwise_backward_error: None,
                refinement_steps: 0,
            });
        };
        if !limit.is_finite() || limit <= 0. {
            return Err(LdltCertError::InvalidMaxBackwardError);
        }

        let min_abs_pivot = self.prepare_solve(rhs, out).map_err(LdltCertError::Solve)?;
        let mut steps = 0;
        loop {
            let failure = |backward_error| LdltCertError::CertificationFailed {
                backward_error,
                max_backward_error: limit,
                refinement_steps: steps,
            };
            self.solve_permuted().map_err(|_| failure(f64::INFINITY))?;
            if steps != 0 {
                for (delta, &saved) in self.work_y.iter_mut().zip(&self.words) {
                    *delta += f64::from_le_bytes(saved);
                }
            }
            let (componentwise, err) = self
                .residual::<true>(rhs)
                .map_err(|_| failure(f64::INFINITY))?;
            if err.is_finite() && err <= limit {
                return Ok(LdltCertReport {
                    report: self.finish_solve(out, min_abs_pivot, componentwise),
                    normwise_backward_error: Some(err),
                    refinement_steps: steps,
                });
            }
            if steps == options.max_refinement_steps {
                return Err(failure(err));
            }

            // Until commit the digest buffer holds the permuted residual.
            // Swap it with x so the in-place solve can overwrite b − Ax.
            for (x, word) in self.work_y.iter_mut().zip(&mut self.words) {
                *x = f64::from_le_bytes(std::mem::replace(word, x.to_le_bytes()));
            }
            steps += 1;
        }
    }

    fn prepare_solve(&mut self, rhs: &[f64], out: &[f64]) -> Result<f64> {
        let min_abs_pivot = self.pivot_min.ok_or(LdltError::NotFactored)?;
        let a = self.plan;
        if rhs.len() != a.dim() || out.len() != a.dim() {
            return Err(LdltError::Dimension);
        }
        let y = &mut self.work_y;
        for (k, &i) in a.perm.iter().enumerate() {
            if !rhs[i].is_finite() {
                return Err(LdltError::NonFinite);
            }
            y[k] = rhs[i];
        }
        Ok(min_abs_pivot)
    }

    fn solve_permuted(&mut self) -> Result<()> {
        let a = self.plan;
        let y = &mut self.work_y;
        // L updates only later rows, so D⁻¹ can be applied immediately.
        for k in 0..a.dim() {
            let v = y[k];
            for p in a.l_col_ptr[k]..a.l_col_ptr[k + 1] {
                y[a.l_row_idx[p]] -= self.l_val[p] * v;
            }
            y[k] = v * self.d_inv[k];
        }
        for k in (0..a.dim()).rev() {
            let mut v = y[k];
            for p in a.l_col_ptr[k]..a.l_col_ptr[k + 1] {
                v -= self.l_val[p] * y[a.l_row_idx[p]];
            }
            if !v.is_finite() {
                return Err(LdltError::NonFinite);
            }
            y[k] = v;
        }
        Ok(())
    }

    // The ordinary solve needs only the componentwise maximum. Specialize
    // out both the norm reductions and the residual stores on that path.
    fn residual<const CERTIFY: bool>(&mut self, rhs: &[f64]) -> Result<(f64, f64)> {
        let a = self.plan;
        let y = &self.work_y;
        let mut backward_error = 0_f64;
        let (mut norm_a, mut norm_x, mut norm_b, mut norm_r) = (0_f64, 0_f64, 0_f64, 0_f64);
        for (k, &i) in a.perm.iter().enumerate() {
            let mut row_sum = 0.;
            let row = a.row(k).iter().map(|&(j, p)| {
                let v = self.stamp[p];
                if CERTIFY {
                    row_sum += v.abs();
                }
                (j, v)
            });
            let (r, scale, _) = compensated_row(row, y, rhs[i]);
            if !r.is_finite() {
                return Err(LdltError::NonFinite);
            }
            if !scale.is_finite() {
                if !CERTIFY {
                    return Err(LdltError::NonFinite);
                }
                // A finite residual can still drive a correction.
                backward_error = f64::INFINITY;
            } else if scale != 0. {
                backward_error = backward_error.max(r.abs() / scale);
            }
            if CERTIFY {
                norm_a = norm_a.max(row_sum);
                norm_x = norm_x.max(y[k].abs());
                norm_b = norm_b.max(rhs[i].abs());
                norm_r = norm_r.max(r.abs());
                self.words[k] = r.to_le_bytes();
            }
        }
        let denominator = norm_a * norm_x + norm_b;
        let normwise = if !CERTIFY || (norm_x == 0. && norm_b == 0.) {
            0.
        } else if denominator.is_finite() && denominator > 0. && backward_error.is_finite() {
            norm_r / denominator
        } else {
            // An overflowed denominator must never turn a failed trial into zero.
            f64::INFINITY
        };
        Ok((backward_error, normwise))
    }

    fn finish_solve(
        &mut self,
        out: &mut [f64],
        min_abs_pivot: f64,
        backward_error: f64,
    ) -> LdltReport {
        for (k, &i) in self.plan.perm.iter().enumerate() {
            out[i] = self.work_y[k];
            self.words[i] = self.work_y[k].to_le_bytes();
        }
        let report = LdltReport {
            min_abs_pivot,
            backward_error,
            sha256: portable_sha::sha256_bytes(self.words.as_flattened()),
        };
        self.stats.record_solve(&report);
        report
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        circuit::workspace_tests::ALLOCATIONS,
        linear::{Csc, Matrix},
        sparse_lu::HelixLu,
    };

    type TestResult = std::result::Result<(), Box<dyn std::error::Error>>;

    fn csc(m: &Matrix) -> (CscPattern, Vec<f64>) {
        let c = Csc::from(m);
        (
            CscPattern {
                n: m.dim(),
                col_ptr: c.offsets,
                row_idx: c.row_indices,
            },
            c.values,
        )
    }

    // Backward Euler G + αC with distributed load, decap history and
    // resistive supply pads. On the RLC mesh one horizontal segment per
    // four nodes is a series RL branch with its own current unknown.
    fn mesh(side: usize, rlc: bool, step: usize) -> (Matrix, Vec<f64>) {
        let nodes = side * side;
        let n = nodes + if rlc { nodes / 4 } else { 0 };
        let mut a = Matrix::new(n);
        let mut b = vec![0.; n];
        let alpha = 1e9 * (1. + step as f64 / 80.);
        let rho = 1. + step as f64 * 0.003;
        let mut branch = nodes;
        for i in 0..nodes {
            let (x, y) = (i % side, i / side);
            let cap = (40 + i % 17) as f64 * 1e-12;
            let pad = if x % 8 == 0 && y % 8 == 0 { 2. } else { 0. };
            a.add(i, i, pad + alpha * cap);
            b[i] = pad + alpha * cap * 0.95 - 0.001 * (1 + (i + step) % 11) as f64;
            for (exists, stride) in [(x > 0, 1), (y > 0, side)] {
                if !exists {
                    continue;
                }
                let j = i - stride;
                let r = rho * (0.8 + (i % 7) as f64 * 0.05);
                if rlc && stride == 1 && x % 4 == 2 {
                    let l = 1.5e-9;
                    for (node, sign) in [(j, 1.), (i, -1.)] {
                        a.add(node, branch, sign);
                        a.add(branch, node, sign);
                    }
                    a.add(branch, branch, -(r + alpha * l));
                    b[branch] = -alpha * l * 0.002;
                    branch += 1;
                } else {
                    let g = r.recip();
                    a.add(i, i, g);
                    a.add(j, j, g);
                    a.add(i, j, -g);
                    a.add(j, i, -g);
                }
            }
        }
        assert_eq!(branch, n);
        (a, b)
    }

    #[test]
    fn rc_and_rlc_meshes_match_helix_across_32_allocation_free_refactors() -> TestResult {
        for side in [32, 40] {
            for rlc in [false, true] {
                let (pattern, first) = csc(&mesh(side, rlc, 0).0);
                let plan = SparseLdltSymbolic::analyze_full(&pattern)?;
                let mut ws = plan.workspace();
                let mut lu = HelixLu::analyze(&pattern, &first, 1)?;
                let mut x = vec![0.; pattern.n];
                let mut work = vec![0.; pattern.n];
                let mut worst_relative = 0_f64;
                let mut worst_backward = 0_f64;
                let mut min_pivot = f64::INFINITY;
                let mut allocations = 0;
                for step in 0..32 {
                    let (a, rhs) = mesh(side, rlc, step);
                    let (stamp, values) = csc(&a);
                    assert_eq!(pattern.col_ptr, stamp.col_ptr);
                    assert_eq!(pattern.row_idx, stamp.row_idx);
                    if step == 0 {
                        lu.factor(&values)?;
                    } else {
                        lu.refactor(&values)?;
                    }
                    let mut reference = rhs.clone();
                    lu.solve(&mut reference, &mut work);

                    ALLOCATIONS.set(Some(0));
                    ws.refactor(&values)?;
                    let report = ws.solve_into(&rhs, &mut x)?;
                    allocations += ALLOCATIONS.take().unwrap();
                    assert_eq!(allocations, 0, "allocation on step {step}");

                    let negative = ws.d_inv.iter().filter(|&&d| d < 0.).count();
                    assert_eq!(negative, pattern.n - side * side);
                    let max_diff = x
                        .iter()
                        .zip(&reference)
                        .map(|(x, y)| (x - y).abs())
                        .fold(0., f64::max);
                    let norm = reference.iter().map(|v| v.abs()).fold(0., f64::max);
                    let relative = max_diff / norm;
                    assert!(
                        relative <= 1e-12,
                        "step {step} relative difference {relative:e}"
                    );
                    assert!(a.backward_error(&x, &rhs) <= 1e-13);
                    assert!(a.backward_error(&reference, &rhs) <= 1e-13);
                    assert!(report.backward_error <= 1e-13);
                    worst_relative = worst_relative.max(relative);
                    worst_backward = worst_backward.max(report.backward_error);
                    min_pivot = min_pivot.min(report.min_abs_pivot);
                    let stats = ws.stats();
                    assert_eq!(stats.nnz_a, a.nnz());
                    assert!(stats.nnz_l < lu.stats().nnz_l + lu.stats().nnz_u);
                    assert!(stats.refactor_flops < lu.symbolic_cost_model().refactor_flops);
                }

                let s = ws.stats();
                assert_eq!(s.symbolic_count, 1);
                assert_eq!(s.numeric_factor_count, 32);
                assert_eq!(s.solve_count, 32);
                assert_eq!(s.max_backward_error, worst_backward);
                assert_eq!(s.min_abs_pivot, min_pivot);
                assert!(min_pivot > 0.);
                let kind = if rlc { "RLC" } else { "RC" };
                println!(
                    "{side}x{side} {kind} n={} steps={} allocations={allocations} nnz(A)={} nnz(L)={} LU={} refactor_flops={} LU_flops={} relative={worst_relative:e} backward={worst_backward:e} min_pivot={min_pivot:e} sha256={}",
                    pattern.n, s.numeric_factor_count, s.nnz_a, s.nnz_l, lu.stats().nnz_l + lu.stats().nnz_u,
                    s.refactor_flops, lu.symbolic_cost_model().refactor_flops, s.sha256_hex()
                );
            }
        }
        Ok(())
    }

    #[test]
    fn one_and_four_workers_agree_bitwise_for_32_two_rhs_corners() -> TestResult {
        let side = 40;
        let (pattern, _) = csc(&mesh(side, true, 0).0);
        let plan = SparseLdltSymbolic::analyze(&pattern)?;
        let corners: Vec<_> = (0..32)
            .map(|step| {
                let (a, mut rhs) = mesh(side, true, step);
                rhs.extend((0..pattern.n).map(|i| ((i * 13 + step) % 23) as f64 - 11.));
                (Csc::from(&a).values, rhs)
            })
            .collect();
        let systems: Vec<_> = corners
            .iter()
            .map(|(values, rhs)| LdltSystem { values, rhs })
            .collect();
        let one = plan.solve_sweep(&systems, 1)?;
        let four = plan.solve_sweep(&systems, 4)?;
        assert_eq!(one.solutions.len(), 32);
        assert_eq!(four.solutions.len(), 32);
        assert_eq!(one.stats.symbolic_count, 1);
        assert_eq!(one.stats.numeric_factor_count, 32);
        assert_eq!(one.stats.solve_count, 64);
        assert!(one.stats.max_backward_error <= 1e-13);
        assert_eq!(one.stats, four.stats);
        assert_ne!(one.stats.sha256, [0; 32]);
        assert!(one
            .solutions
            .windows(2)
            .all(|s| s[0].reports[0].sha256 != s[1].reports[0].sha256));
        for (a, b) in one.solutions.iter().zip(&four.solutions) {
            assert_eq!(a.x.len(), 2 * pattern.n);
            assert!(a
                .x
                .iter()
                .map(|v| v.to_bits())
                .eq(b.x.iter().map(|v| v.to_bits())));
            assert_eq!(a.reports.len(), 2);
            assert_eq!(a.reports, b.reports);
            assert_eq!(
                a.reports[0].min_abs_pivot.to_bits(),
                b.reports[0].min_abs_pivot.to_bits()
            );
            assert_ne!(a.reports[0].sha256, a.reports[1].sha256);
        }
        println!(
            "32 RLC corners, 2 RHS, 1T == 4T bitwise, nnz(L)={} min_pivot={:e} sha256={}",
            one.stats.nnz_l,
            one.stats.min_abs_pivot,
            one.stats.sha256_hex()
        );
        Ok(())
    }

    #[test]
    fn both_triangles_and_unsorted_full_csc_share_exact_fill() -> TestResult {
        // A four-cycle introduces just edge (1,3). The isolated last
        // variable is eliminated first, before the degree-two tie.
        let mut a = Matrix::new(5);
        for i in 0..4 {
            let j = (i + 1) % 4;
            a.add(i, i, 4. + i as f64);
            a.add(i, j, -1.);
            a.add(j, i, -1.);
        }
        a.add(4, 4, -2.);
        let rhs = [1., 2., 3., 4., 5.];
        let mut reference = None;
        for triangle in [0, 1, -1] {
            let mut pattern = CscPattern {
                n: 5,
                col_ptr: vec![0],
                row_idx: Vec::new(),
            };
            let mut values = Vec::new();
            for j in 0..5 {
                for i in (0..5).rev() {
                    let v = a.get(i, j);
                    if v == 0. || (triangle == 1 && i > j) || (triangle == -1 && i < j) {
                        continue;
                    }
                    pattern.row_idx.push(i);
                    values.push(v);
                }
                pattern.col_ptr.push(values.len());
            }
            let plan = SparseLdltSymbolic::analyze(&pattern)?;
            if triangle != 0 {
                assert_eq!(
                    SparseLdltSymbolic::analyze_full(&pattern).unwrap_err(),
                    LdltError::AsymmetricPattern
                );
            }
            assert_eq!(plan.perm(), [4, 0, 1, 2, 3]);
            assert_eq!(plan.parent(), [NONE, 2, 3, 4, NONE]);
            assert_eq!(plan.l_col_ptr(), [0, 0, 2, 4, 5, 5]);
            assert_eq!(plan.l_row_idx(), [2, 4, 3, 4, 4]);
            let mut ws = plan.workspace();
            let mut x = [0.; 5];
            plan.factor_into(&values, &mut ws)?;
            let report = ws.solve_into(&rhs, &mut x)?;
            assert!(a.backward_error(&x, &rhs) <= 1e-14);
            assert_eq!(ws.stats().nnz_a, 13);
            assert_eq!(ws.stats().nnz_l, 10);
            assert_eq!(ws.stats().fill_ratio, 10. / 13.);
            assert_eq!(ws.stats().refactor_flops, 24);
            let actual = (x.map(f64::to_bits), report, ws.stats());
            assert_eq!(*reference.get_or_insert(actual), actual);
        }
        Ok(())
    }

    #[test]
    fn absent_diagonal_and_signed_pivot_have_canonical_solution_digest() -> TestResult {
        let a = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 3],
            row_idx: vec![0, 1, 0],
        };
        let plan = SparseLdltSymbolic::analyze_full(&a)?;
        let mut ws = plan.workspace();
        let mut out = [0.; 2];
        ALLOCATIONS.set(Some(0));
        plan.factor_into(&[1., 1., 1.], &mut ws)?;
        let report = ws.solve_into(&[-1., 1.], &mut out)?;
        assert_eq!(ALLOCATIONS.take(), Some(0));
        assert_eq!(out, [1., -2.]);
        assert_eq!(
            portable_sha::hex(&report.sha256),
            "7886fe67ba4484d889aa8ec41f0b242f914fbf6bae1be2ed23f56a007e3547b0"
        );
        assert_eq!(
            ws.stats().sha256_hex(),
            "34ffc7d97dd8d888c9b89a8cf206b9666648c1ff77f6c51145935b587856e0bf"
        );
        let zero = ws.solve_into(&[0., 0.], &mut out)?;
        assert_eq!(zero.backward_error, 0.);
        assert_eq!(out, [0., 0.]);
        assert_eq!(ws.stats().numeric_factor_count, 1);
        assert_eq!(ws.stats().solve_count, 2);
        Ok(())
    }

    #[test]
    fn residual_uses_both_triangles_and_arithmetic_overflow_fails_closed() -> TestResult {
        let a = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let plan = SparseLdltSymbolic::analyze_full(&a)?;
        let mut ws = plan.workspace();
        let mut x = [0.; 2];
        let delta = 32. * f64::EPSILON;
        ws.refactor(&[2., 1., 1. + delta, -1.])?;
        let report = ws.solve_into(&[1., 2.], &mut x)?;
        assert_eq!(x, [1., -1.]);
        assert_eq!(report.backward_error, delta / (4. + delta));

        // Uniform scaling preserves a well-conditioned factor. Only the
        // oversized RHS overflows, and a later valid solve still succeeds.
        ws.refactor(&[1e-200, 0., 0., -1e-200])?;
        assert_eq!(
            ws.solve_into(&[1e200, 0.], &mut x),
            Err(LdltError::NonFinite)
        );
        assert_eq!(x, [1., -1.]);
        ws.solve_into(&[1e-200, -1e-200], &mut x)?;
        assert_eq!(x, [1., 1.]);
        assert_eq!(
            ws.refactor(&[1e308, 1e308, 1e308, -1e308]),
            Err(LdltError::NonFinite)
        );
        assert_eq!(
            ws.solve_into(&[0., 0.], &mut x),
            Err(LdltError::NotFactored)
        );
        Ok(())
    }

    #[test]
    fn malformed_patterns_and_invalid_numeric_states_fail_closed() -> TestResult {
        use LdltError::*;
        let pattern = |n, ptr: &[usize], rows: &[usize]| CscPattern {
            n,
            col_ptr: ptr.to_vec(),
            row_idx: rows.to_vec(),
        };
        for bad in [
            pattern(0, &[0], &[]),
            pattern(2, &[0, 0, 0], &[]),
            pattern(2, &[0, 1], &[0]),
            pattern(2, &[1, 1, 2], &[0, 1]),
            pattern(2, &[0, 3, 2], &[0, 1]),
            pattern(2, &[0, 1, 2], &[0]),
            pattern(2, &[0, 1, 2], &[0, 2]),
            pattern(2, &[0, 3, 4], &[0, 1, 0, 1]),
        ] {
            assert!(SparseLdltSymbolic::analyze(&bad).is_err());
        }
        // Both triangles are present, but (2,1) lacks a transpose.
        let mixed = pattern(3, &[0, 2, 5, 6], &[0, 1, 0, 1, 2, 2]);
        assert_eq!(
            SparseLdltSymbolic::analyze(&mixed).unwrap_err(),
            AsymmetricPattern
        );
        let full = pattern(2, &[0, 2, 4], &[0, 1, 0, 1]);
        let plan = SparseLdltSymbolic::analyze(&full)?;
        let mut ws = plan.workspace();
        let good = [2., 1., 1., -1.];
        let b = [1., -1.];
        let mut x = [42.; 2];
        assert_eq!(ws.solve_into(&b, &mut x), Err(NotFactored));
        ws.refactor(&good)?;
        assert_eq!(ws.refactor(&good[..3]), Err(Dimension));
        assert_eq!(ws.solve_into(&b, &mut x), Err(NotFactored));
        ws.refactor(&[2., 1., 1. + f64::EPSILON, -1.])?;
        assert_eq!(
            ws.refactor(&[2., 1., 1. + 1e-10, -1.]),
            Err(AsymmetricValues)
        );
        assert_eq!(ws.solve_into(&b, &mut x), Err(NotFactored));

        let other = SparseLdltSymbolic::analyze(&full)?;
        ws.refactor(&good)?;
        assert_eq!(other.factor_into(&good, &mut ws), Err(WrongWorkspace));
        assert_eq!(ws.solve_into(&b, &mut x), Err(NotFactored));
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for i in 0..4 {
                let mut values = good;
                values[i] = v;
                assert_eq!(ws.refactor(&values), Err(NonFinite));
            }
            ws.refactor(&good)?;
            assert_eq!(ws.solve_into(&[v, 0.], &mut x), Err(NonFinite));
        }
        assert_eq!(ws.solve_into(&[], &mut x), Err(Dimension));
        assert_eq!(ws.solve_into(&b, &mut x[..1]), Err(Dimension));
        let before = ws.stats();
        for (values, at) in [
            ([0., 1., 1., 0.], 0),
            ([1e-20, 1., 1., -1.], 0),
            ([1., 1., 1., 1.], 1),
            ([1., 1., 1., 1. + f64::EPSILON], 1),
        ] {
            ALLOCATIONS.set(Some(0));
            let err = ws.refactor(&values).unwrap_err();
            assert_eq!(ws.solve_into(&b, &mut x), Err(NotFactored));
            assert_eq!(ALLOCATIONS.take(), Some(0));
            assert!(matches!(err, PivotBreakdown { column, .. } if column == at));
            assert!(err.to_string().contains("HelixLu"));
        }
        assert_eq!(x, [42.; 2]);
        assert_eq!(ws.stats(), before);
        ws.refactor(&good)?;
        ws.solve_into(&b, &mut x)?;
        assert_eq!(ws.stats().solve_count, 1);
        assert!(plan.solve_sweep(&[], 1).is_err());
        let systems = [
            LdltSystem {
                values: &good,
                rhs: &b,
            },
            LdltSystem {
                values: &good,
                rhs: &[1.],
            },
        ];
        assert!(plan.solve_sweep(&systems, 0).is_err());
        assert!(plan
            .solve_sweep(&systems, 2)
            .unwrap_err()
            .to_string()
            .contains("corner 1"));
        Ok(())
    }

    // Two 1 mΩ vias feed a 100 MΩ leakage path. In the RLC case the
    // first via has series inductance. Eliminating the 10 nS leakage
    // pivot first gives a large multiplier in the branch equation.
    fn via_chain(rlc: bool, corner: usize) -> (Matrix, Vec<f64>) {
        let alpha = (if rlc { 1e9 } else { 1e3 }) * (1. + corner as f64 / 80.);
        let cap = alpha * 40e-12;
        let pad = if rlc { 2. } else { 0. };
        let mut a = Matrix::new(if rlc { 4 } else { 3 });
        let mut rhs = vec![if rlc { -1. } else { -1e-9 }, 0., pad + cap * 0.95];
        a.add(0, 0, 1. / 100e6);
        a.add(2, 2, pad + cap);
        let via = 1e-3;
        for i in 0..2 {
            if rlc && i == 0 {
                let l = alpha * 1.5e-9;
                for (j, sign) in [(0, 1.), (1, -1.)] {
                    a.add(j, 3, sign);
                    a.add(3, j, sign);
                }
                a.add(3, 3, -(via + l));
                rhs.push(-l * 0.002);
            } else {
                let g = 1. / via;
                a.add(i, i, g);
                a.add(i + 1, i + 1, g);
                a.add(i, i + 1, -g);
                a.add(i + 1, i, -g);
            }
        }
        (a, rhs)
    }

    // Check the published vector directly in the original matrix coordinates.
    fn check_via_certificate(a: &Matrix, x: &[f64], b: &[f64], cert: LdltCertReport) {
        let norm = |v: &[f64]| v.iter().map(|x| x.abs()).fold(0., f64::max);
        let mut norm_a = 0_f64;
        let mut norm_r = 0_f64;
        let mut componentwise = 0_f64;
        for (i, &bi) in b.iter().enumerate() {
            let row = a.row(i);
            norm_a = norm_a.max(row.iter().map(|(_, v)| v.abs()).sum());
            let (r, scale, _) = compensated_row(row.iter().copied(), x, bi);
            assert!(r.is_finite());
            norm_r = norm_r.max(r.abs());
            if scale != 0. {
                componentwise = componentwise.max(r.abs() / scale);
            }
        }
        let err = norm_r / (norm_a * norm(x) + norm(b));
        assert!(err <= 1e-12);
        assert_eq!(cert.normwise_backward_error, Some(err));
        assert_eq!(cert.report.backward_error, componentwise);
    }

    #[test]
    fn extreme_scale_rc_and_rlc_certify_without_allocating_or_publishing_trials() -> TestResult {
        let options = LdltCertOptions {
            max_backward_error: Some(1e-12),
            ..Default::default()
        };
        for rlc in [false, true] {
            let (a, rhs) = via_chain(rlc, 0);
            let (pattern, values) = csc(&a);
            let plan = SparseLdltSymbolic::analyze_full(&pattern)?;
            let mut ws = plan.workspace();
            ws.refactor(&values)?;
            let mut x = vec![42.; pattern.n];
            let capacity = |ws: &SparseLdlt<'_>| (ws.work_y.capacity(), ws.words.capacity());
            let before = capacity(&ws);
            if rlc {
                let stats = ws.stats();
                let check_only = LdltCertOptions {
                    max_refinement_steps: 0,
                    ..options
                };
                ALLOCATIONS.set(Some(0));
                let err = ws
                    .solve_certified_into(&rhs, &mut x, check_only)
                    .unwrap_err();
                assert_eq!(ALLOCATIONS.take(), Some(0));
                assert!(matches!(err, LdltCertError::CertificationFailed {
                    backward_error, refinement_steps: 0, ..
                } if backward_error > 1e-12 && backward_error.is_finite()));
                assert!(err.to_string().contains("HelixLu"));
                println!("RLC check without refinement rejected the initial trial. {err}");
                assert_eq!(x, [42.; 4]);
                assert_eq!(ws.stats(), stats);
            }

            for _ in 0..32 {
                ALLOCATIONS.set(Some(0));
                let cert = ws.solve_certified_into(&rhs, &mut x, options)?;
                assert_eq!(ALLOCATIONS.take(), Some(0));
                assert_eq!(capacity(&ws), before);
                assert_eq!(cert.refinement_steps, usize::from(rlc));
                check_via_certificate(&a, &x, &rhs, cert);
                assert!(a.backward_error(&x, &rhs) <= 1e-12);
            }
            assert_eq!(ws.stats().numeric_factor_count, 1);
            assert_eq!(ws.stats().solve_count, 32);
        }
        Ok(())
    }

    #[test]
    fn certified_corners_agree_bitwise_with_one_and_four_workers() -> TestResult {
        let (pattern, _) = csc(&via_chain(true, 0).0);
        let plan = SparseLdltSymbolic::analyze_full(&pattern)?;
        let options = LdltCertOptions {
            max_backward_error: Some(1e-12),
            ..Default::default()
        };
        let run = |workers| {
            BranchPool::map_sweep(
                32,
                workers,
                || Ok(plan.workspace()),
                |ws, corner| {
                    let (a, rhs) = via_chain(true, corner);
                    let mut x = [0.; 4];
                    ws.refactor(&Csc::from(&a).values)
                        .map_err(|e| crate::error(e.to_string()))?;
                    let cert = ws
                        .solve_certified_into(&rhs, &mut x, options)
                        .map_err(|e| crate::error(e.to_string()))?;
                    check_via_certificate(&a, &x, &rhs, cert);
                    assert_eq!(
                        cert.report.sha256,
                        portable_sha::sha256_bytes(x.map(f64::to_le_bytes).as_flattened())
                    );
                    Ok((x.map(f64::to_bits), cert))
                },
            )
        };
        let one = run(1)?;
        let four = run(4)?;
        assert_eq!(one.len(), 32);
        assert!(one.iter().any(|(_, c)| c.refinement_steps > 0));
        assert!(one.iter().any(|(_, c)| c.refinement_steps == 0));
        assert_eq!(one, four);
        println!(
            "32 certified RLC corners, 1T == 4T bitwise, first corner steps={} normwise={:e}",
            one[0].1.refinement_steps,
            one[0].1.normwise_backward_error.unwrap()
        );
        Ok(())
    }

    #[test]
    fn pivot_growth_on_a_single_triangle_can_require_or_exhaust_both_corrections() -> TestResult {
        let lower = CscPattern {
            n: 3,
            col_ptr: vec![0, 3, 5, 6],
            row_idx: vec![0, 1, 2, 1, 2, 2],
        };
        let plan = SparseLdltSymbolic::analyze(&lower)?;
        let mut ws = plan.workspace();
        let options = LdltCertOptions {
            max_backward_error: Some(1e-12),
            ..Default::default()
        };
        let b = [1., 2., 3.];
        let mut x = [0.; 3];
        // The small first pivot makes the two remaining rows nearly
        // identical in the Schur complement.
        let stamp = |pivot| [pivot, 1., 1., 1., 0.1, 1.];
        ws.refactor(&stamp(1e-12))?;
        ALLOCATIONS.set(Some(0));
        let cert = ws.solve_certified_into(&b, &mut x, options)?;
        assert_eq!(ALLOCATIONS.take(), Some(0));
        assert_eq!(cert.refinement_steps, 2);
        assert!(cert.normwise_backward_error.unwrap() <= 1e-12);
        let accepted = x;

        ws.refactor(&stamp(1e-13))?;
        let before = ws.stats();
        ALLOCATIONS.set(Some(0));
        let err = ws.solve_certified_into(&b, &mut x, options).unwrap_err();
        assert_eq!(ALLOCATIONS.take(), Some(0));
        assert!(matches!(err, LdltCertError::CertificationFailed {
            backward_error, refinement_steps: 2, ..
        } if backward_error.is_finite() && backward_error > 1e-12));
        assert_eq!(x, accepted);
        assert_eq!(ws.stats(), before);
        Ok(())
    }

    #[test]
    fn gate_uses_both_live_triangles_and_accepts_the_exact_normwise_bound() -> TestResult {
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let plan = SparseLdltSymbolic::analyze_full(&pattern)?;
        let mut ws = plan.workspace();
        let b = [1., 2.];
        let mut x = [0.; 2];
        let delta = 32. * f64::EPSILON;
        let bound = delta / (5. + delta);
        let options = LdltCertOptions {
            max_backward_error: Some(bound),
            max_refinement_steps: 0,
        };
        ws.refactor(&[2., 1., 1., -1.])?;
        let exact = ws.solve_certified_into(&b, &mut x, options)?;
        assert_eq!(exact.normwise_backward_error, Some(0.));

        // Only the upper slot changes. The factor and x are identical, but
        // the first residual and the largest absolute row sum both change.
        ws.refactor(&[2., 1., 1. + delta, -1.])?;
        let cert = ws.solve_certified_into(&b, &mut x, options)?;
        assert_eq!(x, [1., -1.]);
        assert_eq!(cert.normwise_backward_error, Some(bound));
        assert_eq!(cert.report.backward_error, delta / (4. + delta));
        assert_eq!(ws.stats().max_backward_error, cert.report.backward_error);
        let disabled = ws.solve_certified_into(&b, &mut x, LdltCertOptions::default())?;
        assert_eq!(disabled.normwise_backward_error, None);
        assert_eq!(disabled.refinement_steps, 0);
        assert_eq!(disabled.report, ws.solve_into(&b, &mut x)?);
        let zero = ws.solve_certified_into(&[0.; 2], &mut x, options)?;
        assert_eq!(zero.normwise_backward_error, Some(0.));
        assert_eq!(x, [0.; 2]);
        Ok(())
    }

    #[test]
    fn invalid_limits_exhaustion_and_overflow_leave_output_and_stats_intact() -> TestResult {
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 1, 2],
            row_idx: vec![0, 1],
        };
        let plan = SparseLdltSymbolic::analyze(&pattern)?;
        let mut ws = plan.workspace();
        let b = [1., 0.];
        let mut x = [42.; 2];
        let options = |limit| LdltCertOptions {
            max_backward_error: Some(limit),
            ..Default::default()
        };
        ws.refactor(&[3., 1.])?;
        let before = ws.stats();
        for bad in [0., -0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(
                ws.solve_certified_into(&b, &mut x, options(bad)),
                Err(LdltCertError::InvalidMaxBackwardError)
            );
        }
        assert_eq!(
            ws.solve_certified_into(&[f64::NAN, 0.], &mut x, options(1e-12)),
            Err(LdltCertError::Solve(LdltError::NonFinite))
        );

        // Rounded multiplication hides the residual of 3 * (1/3).
        // Neither correction can move x to a better representable value.
        ALLOCATIONS.set(Some(0));
        let failure = ws.solve_certified_into(&b, &mut x, options(1e-30));
        assert_eq!(ALLOCATIONS.take(), Some(0));
        assert_eq!(
            failure,
            Err(LdltCertError::CertificationFailed {
                backward_error: f64::EPSILON / 8.,
                max_backward_error: 1e-30,
                refinement_steps: 2,
            })
        );
        assert_eq!(ws.stats(), before);
        assert_eq!(x, [42.; 2]);

        // Both equations have finite scales, but the product of the
        // separate matrix and solution norms overflows.
        ws.refactor(&[1e200, 2e186])?;
        let before = ws.stats();
        assert_eq!(
            ws.solve_certified_into(&[0., 1e296], &mut x, options(1e-12)),
            Err(LdltCertError::CertificationFailed {
                backward_error: f64::INFINITY,
                max_backward_error: 1e-12,
                refinement_steps: 2,
            })
        );
        assert_eq!(x, [42.; 2]);
        assert_eq!(ws.stats(), before);
        ws.solve_certified_into(&b, &mut x, options(1e-12))?;
        assert_eq!(ws.stats().solve_count, 1);
        Ok(())
    }
}
