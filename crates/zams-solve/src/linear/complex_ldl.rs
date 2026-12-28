//! Non-conjugate complex-symmetric LDLᵀ sparse direct solver.
//!
//! Tailored for PEX P1 passive RC AC / `.noise` analyses, where the MNA
//! stamp at angular frequency `w` is `A(w) = G + j·w·C = Aᵀ` but **not**
//! Hermitian (`Aᴴ ≠ A`). A standard Hermitian Cholesky or LDLᴴ would feed
//! the wrong complex conjugates into every update and silently give the
//! wrong answer; this file performs the strictly symmetric factorisation
//! `A = P L D Lᵀ Pᵀ` with **no conjugation anywhere**.
//!
//! Keep low-fill input orders and use deterministic minimum degree otherwise,
//! deferring MNA branch currents until after the terminal voltages.
//! Isotropic complex zero pivots still fall back to unsymmetric complex LU.

use super::factor_trait::{FactorError, NumericFactor, SymbolicFactor};
use crate::sparse_lu::{ordering, CscPattern};
use crate::Complex64;
use std::sync::Arc;

/// Locked tag for this arithmetic schedule. Bump on any order-of-ops change.
pub const COMPLEX_FINGERPRINT: u64 = 0x434c_444c;

/// Relative pivot tolerance against the running max |D| seen so far and
/// against the largest input entry in the pivot's own column.
const PIVOT_TOL: f64 = 1e-13;

const NO_PARENT: usize = usize::MAX;
const UNMARKED: usize = usize::MAX;

/// Immutable complex-symmetric symbolic analysis (elimination tree + up-looking
/// L CSC pattern).
#[derive(Debug)]
pub struct ComplexSymPlan {
    n: usize,
    // First branch in an AMD-ordered MNA matrix, or n for unscaled plans.
    first_branch: usize,
    // Elimination column and CSC slot to caller coordinates.
    order: Vec<usize>,
    sources: Vec<usize>,
    a_col_ptr: Vec<usize>,
    a_row_idx: Vec<usize>,
    reach_ptr: Vec<usize>,
    reach: Vec<usize>,
    l_col_ptr: Vec<usize>,
    l_row_idx: Vec<usize>,
}

impl ComplexSymPlan {
    /// Analyse the symmetric sparsity of a complex-symmetric interior
    /// block and produce a reusable symbolic plan. `col_ptr` / `row_idx`
    /// describe the full (or at least upper-triangular) CSC pattern of
    /// `A(w) = G + j·w·C`; since `G` and `C` share nodes, the pattern is
    /// frequency-invariant and the analysis is amortised across the sweep.
    pub fn build_interior(
        n: usize,
        col_ptr: &[usize],
        row_idx: &[usize],
    ) -> Result<Arc<ComplexSymPlan>, FactorError> {
        Self::build_with_branches(n, col_ptr, row_idx, &[], usize::MAX)
    }

    pub(crate) fn build_with_branches(
        n: usize,
        col_ptr: &[usize],
        row_idx: &[usize],
        current_rows: &[bool],
        max_strict_l_nnz: usize,
    ) -> Result<Arc<ComplexSymPlan>, FactorError> {
        if col_ptr.len().checked_sub(1) != Some(n)
            || (!current_rows.is_empty() && current_rows.len() != n)
        {
            return Err(FactorError::DimMismatch);
        }
        if col_ptr[n] != row_idx.len() {
            return Err(FactorError::SymbolicMismatch);
        }
        if col_ptr[0] != 0 || col_ptr.windows(2).any(|w| w[0] > w[1]) {
            return Err(FactorError::SymbolicMismatch);
        }
        for &r in row_idx {
            if r >= n {
                return Err(FactorError::SymbolicMismatch);
            }
        }

        // Bound the natural-order probe by the input size. A ladder or
        // already well ordered mesh keeps its arithmetic schedule. Stop a
        // rail-first clique before allocating any of its triangular storage.
        let mut order: Vec<_> = (0..n).collect();
        let mut first_branch = n;
        let mut sources: Vec<_> = (0..row_idx.len()).collect();
        let mut a = CscPattern {
            n,
            col_ptr: col_ptr.to_vec(),
            row_idx: row_idx.to_vec(),
        };
        let column = |j: usize| row_idx[col_ptr[j]..col_ptr[j + 1]].iter().copied();
        let budget = row_idx.len().min(max_strict_l_nnz);
        let (parent, mut l_counts) = if let Some(tree) = Self::counts(n, budget, column) {
            tree
        } else {
            order = ordering::amd(&a, &order);
            let mut inverse = vec![0; n];
            let mut budget = max_strict_l_nnz;
            if current_rows.contains(&true) {
                // A mesh can exceed nnz(A) even in plain AMD order. Allow
                // twice that fill, capped at 8 nnz(A) so neither walk can
                // grow quadratically on a rail of series RLC loads.
                // MNA supplies both triangles, so probe AMD in place.
                for (k, &j) in order.iter().enumerate() {
                    inverse[j] = k;
                }
                let cap = row_idx.len().saturating_mul(4);
                let amd_column = |k: usize| column(order[k]).map(|i| inverse[i]);
                let amd_nnz = Self::counts(n, cap, amd_column)
                    .map_or(cap, |(_, counts)| counts.into_iter().sum());
                budget = budget.min(row_idx.len().max(amd_nnz.saturating_mul(2)));

                // A KVL row has low degree but a zero or -jωL diagonal. Keep
                // AMD order within each block, eliminating terminal voltages
                // before branch currents so incidence entries update the pivot.
                order.sort_by_key(|&j| current_rows[j]);
                first_branch = order.partition_point(|&j| !current_rows[j]);
                // AMD may break the last degree-one tie in favour of the
                // rail. Leave a lone grounded branch beside its terminal
                // for a 2x2 pivot, preserving AMD order on the other nodes.
                if first_branch + 1 == n {
                    let j = order[first_branch];
                    let mut pins = column(j).filter(|&i| i != j);
                    if let (Some(pin), None) = (pins.next(), pins.next()) {
                        let at = order.iter().position(|&i| i == pin).unwrap();
                        order[at..first_branch].rotate_left(1);
                    }
                }
            }
            for (k, &j) in order.iter().enumerate() {
                inverse[j] = k;
            }
            // Only the original upper triangle supplies numeric values.
            // Keep each entry on its original side, even when the edge
            // reverses. Retain the lower slots for finite and scale checks.
            let entries = (0..n).flat_map(|j| {
                let inv = &inverse;
                (col_ptr[j]..col_ptr[j + 1]).map(move |p| {
                    let i = row_idx[p];
                    let (r, c) = (inv[i], inv[j]);
                    if (i < j) == (r < c) {
                        (r, c, p)
                    } else {
                        (c, r, p)
                    }
                })
            });
            a.col_ptr.fill(0);
            for (_, c, _) in entries.clone() {
                a.col_ptr[c + 1] += 1;
            }
            for k in 0..n {
                a.col_ptr[k + 1] += a.col_ptr[k];
            }
            let mut next = a.col_ptr[..n].to_vec();
            for (r, c, p) in entries {
                a.row_idx[next[c]] = r;
                sources[next[c]] = p;
                next[c] += 1;
            }
            Self::counts(n, budget, |k| {
                a.row_idx[a.col_ptr[k]..a.col_ptr[k + 1]].iter().copied()
            })
            .ok_or(FactorError::BackendUnavailable)?
        };
        let CscPattern {
            col_ptr, row_idx, ..
        } = a;
        let mut l_col_ptr = vec![0usize; n + 1];
        for j in 0..n {
            l_col_ptr[j + 1] = l_col_ptr[j] + l_counts[j];
        }
        let nnz = l_col_ptr[n];

        // Pass 3: fill row indices via the same walk. Monotonic `k` keeps
        // each column of `L` in strictly ascending row order.
        let mut l_row_idx = vec![0usize; nnz];
        let mut flag = vec![UNMARKED; n];
        l_counts.fill(0);
        let mut lnz = l_counts;
        let mut reach_ptr = vec![0; n + 1];
        let mut reach = Vec::with_capacity(nnz);
        for k in 0..n {
            flag[k] = k;
            for &r in &row_idx[col_ptr[k]..col_ptr[k + 1]] {
                let mut i = r;
                if i >= k {
                    continue;
                }
                let path = reach.len();
                while flag[i] != k {
                    reach.push(i);
                    let slot = l_col_ptr[i] + lnz[i];
                    l_row_idx[slot] = k;
                    lnz[i] += 1;
                    flag[i] = k;
                    if parent[i] == NO_PARENT {
                        break;
                    }
                    i = parent[i];
                }
                // Numeric LDL prepends each new path to the previous ones.
                // Reverse paths, then the whole row, to retain that exact order.
                reach[path..].reverse();
            }
            reach[reach_ptr[k]..].reverse();
            reach_ptr[k + 1] = reach.len();
        }

        Ok(Arc::new(ComplexSymPlan {
            n,
            first_branch,
            order,
            sources,
            a_col_ptr: col_ptr,
            a_row_idx: row_idx,
            reach_ptr,
            reach,
            l_col_ptr,
            l_row_idx,
        }))
    }

    fn counts<I: Iterator<Item = usize>>(
        n: usize,
        mut budget: usize,
        column: impl Fn(usize) -> I,
    ) -> Option<(Vec<usize>, Vec<usize>)> {
        // Pass 1: elimination tree via Davis path compression.
        let mut parent = vec![NO_PARENT; n];
        let mut ancestor = vec![NO_PARENT; n];
        for k in 0..n {
            for mut i in column(k) {
                while i != NO_PARENT && i < k {
                    let next = ancestor[i];
                    ancestor[i] = k;
                    if next == NO_PARENT {
                        parent[i] = k;
                    }
                    i = next;
                }
            }
        }

        // Pass 2: per-column counts of `L` via etree-reach walk.
        let mut l_counts = vec![0usize; n];
        let mut flag = ancestor;
        flag.fill(UNMARKED);
        for k in 0..n {
            flag[k] = k;
            for mut i in column(k) {
                if i >= k {
                    continue;
                }
                while flag[i] != k {
                    budget = budget.checked_sub(1)?;
                    l_counts[i] += 1;
                    flag[i] = k;
                    if parent[i] == NO_PARENT {
                        break;
                    }
                    i = parent[i];
                }
            }
        }

        Some((parent, l_counts))
    }

    #[inline]
    pub fn dim(&self) -> usize {
        self.n
    }
    #[inline]
    pub fn factor_nnz(&self) -> usize {
        self.l_col_ptr[self.n]
    }
    #[inline]
    pub fn expected_values(&self) -> usize {
        self.a_col_ptr[self.n]
    }
}

impl SymbolicFactor<Complex64> for ComplexSymPlan {
    fn dim(&self) -> usize {
        self.n
    }
    fn factor_nnz(&self) -> usize {
        self.l_col_ptr[self.n]
    }
    fn fingerprint(&self) -> u64 {
        COMPLEX_FINGERPRINT
    }
}

/// Reusable per-thread complex numeric workspace. Sized once from a
/// `ComplexSymPlan`; every subsequent `factor_into` / `apply_into` /
/// `apply_multi` performs zero heap allocation.
#[derive(Debug, Clone)]
pub struct ComplexLdlWorkspace {
    l_val: Vec<Complex64>,
    d_inv: Vec<Complex64>,
    branch_scale: Vec<f64>,
    // Upper triangle of the inverse of a final 2x2 terminal/branch pivot.
    terminal_pair: Option<[Complex64; 3]>,
    y: Vec<Complex64>,
    /// Bits of each column's largest absolute component.
    col_max: Vec<u64>,
    lnz: Vec<usize>,
    /// Largest entry (max-component norm) of `L` in the last factorisation.
    max_multiplier: f64,
    factored: Option<Arc<ComplexSymPlan>>,
}

impl ComplexLdlWorkspace {
    pub fn new(plan: &ComplexSymPlan) -> Self {
        Self {
            l_val: vec![Complex64::default(); plan.factor_nnz()],
            d_inv: vec![Complex64::default(); plan.n],
            branch_scale: vec![1.; plan.n - plan.first_branch],
            terminal_pair: None,
            y: vec![Complex64::default(); plan.n],
            col_max: vec![0; plan.n],
            lnz: vec![0; plan.n],
            max_multiplier: 0.0,
            factored: None,
        }
    }

    #[inline]
    pub fn is_factored(&self) -> bool {
        self.factored.is_some()
    }

    fn matches(&self, plan: &ComplexSymPlan) -> bool {
        self.factored
            .as_deref()
            .is_some_and(|p| std::ptr::eq(p, plan))
    }

    /// Largest elimination multiplier of the last factorisation. The pivots
    /// are fixed, so this is the caller's measure of how far they may have
    /// amplified rounding errors.
    #[inline]
    pub fn max_multiplier(&self) -> f64 {
        self.max_multiplier
    }
}

impl ComplexSymPlan {
    /// Numeric factorisation in the caller's original CSC value order.
    /// Zero heap allocations.
    pub fn factor_into(
        self: &Arc<ComplexSymPlan>,
        values: &[Complex64],
        ws: &mut ComplexLdlWorkspace,
    ) -> Result<(), FactorError> {
        // Invalidate first: no early return may leave stale factors usable.
        let previous = ws.factored.take();
        ws.max_multiplier = 0.0;
        ws.terminal_pair = None;
        if values.len() != self.a_col_ptr[self.n] {
            return Err(FactorError::DimMismatch);
        }
        if ws.l_val.len() != self.l_col_ptr[self.n]
            || ws.d_inv.len() != self.n
            || ws.branch_scale.len() != self.n - self.first_branch
            || ws.y.len() != self.n
            || ws.col_max.len() != self.n
            || ws.lnz.len() != self.n
        {
            return Err(FactorError::SymbolicMismatch);
        }

        let n = self.n;
        let zero = Complex64::default();
        ws.y.fill(zero);
        ws.lnz.fill(0);

        // The pattern may hold only the upper triangle, so every entry counts
        // for both its column and its row.
        ws.col_max.fill(0);
        for k in 0..n {
            let mut largest = ws.col_max[k];
            for p in self.a_col_ptr[k]..self.a_col_ptr[k + 1] {
                let v = values[self.sources[p]];
                let i = self.a_row_idx[p];
                // Nonnegative IEEE encodings sort by magnitude, with every
                // infinity and NaN above all finite components.
                let size = v.re.abs().to_bits().max(v.im.abs().to_bits());
                if size >= f64::INFINITY.to_bits() {
                    let (r, c) = (self.order[i], self.order[k]);
                    let col = if i < k { r.max(c) } else { r.min(c) };
                    return Err(FactorError::NonFinite { col });
                }
                largest = largest.max(size);
                ws.col_max[i] = ws.col_max[i].max(size);
            }
            ws.col_max[k] = largest;
        }

        let mut d_max: f64 = 0.0;

        for k in 0..n {
            // Equilibrate the deferred KVL block by symmetric scaling S A S.
            // Use the effective terminal impedances, available only after
            // eliminating the nodes. Otherwise a 1 mS load alone makes the
            // unit incidence multiplier 1000 and trips the LU stability gate.
            let entries = self.a_col_ptr[k]..self.a_col_ptr[k + 1];
            if k >= self.first_branch {
                let mut peak = 1_f64;
                for p in entries.clone() {
                    let i = self.a_row_idx[p];
                    if i < self.first_branch {
                        peak = peak.max((values[self.sources[p]] * ws.d_inv[i]).abs());
                    }
                }
                ws.branch_scale[k - self.first_branch] = peak.recip();
            }
            // Scatter the upper triangle in input order, including duplicates.
            let mut diag = zero;
            for p in entries {
                let row = self.a_row_idx[p];
                let mut v = values[self.sources[p]];
                if k >= self.first_branch && row <= k {
                    v = v * ws.branch_scale[k - self.first_branch];
                    if row >= self.first_branch {
                        v = v * ws.branch_scale[row - self.first_branch];
                    }
                }
                if row == k {
                    diag += v;
                } else if row < k {
                    ws.y[row] += v;
                }
            }

            // --- numeric up-looking elimination (NO conjugation) -------
            let mut d = diag;
            for &i in &self.reach[self.reach_ptr[k]..self.reach_ptr[k + 1]] {
                let yi = ws.y[i];
                ws.y[i] = zero;
                let col_start = self.l_col_ptr[i];
                let col_fill = ws.lnz[i];
                for p in col_start..col_start + col_fill {
                    let r = self.l_row_idx[p];
                    ws.y[r] -= ws.l_val[p] * yi;
                }
                let l_ki = yi * ws.d_inv[i];
                ws.max_multiplier = ws.max_multiplier.max(l_ki.re.abs().max(l_ki.im.abs()));
                d -= l_ki * yi;
                let slot = col_start + col_fill;
                debug_assert_eq!(self.l_row_idx[slot], k);
                ws.l_val[slot] = l_ki;
                ws.lnz[i] += 1;
            }

            // --- fail-closed complex pivot check ----------------------
            let col = self.order[k];
            if !d.re.is_finite() || !d.im.is_finite() {
                return Err(FactorError::NonFinite { col });
            }
            // A rail and its sole remaining grounded branch form the block
            // [d, ±1; ±1, z]. When the unit incidence dominates, its inverse
            // avoids dividing by a vanishing rail admittance or recovering
            // a tiny inductor voltage by subtraction in the backsolve.
            if k + 2 == n
                && self.first_branch == k + 1
                && self.reach[self.reach_ptr[k + 1]..] == [k]
            {
                let (mut link, mut branch) = (zero, zero);
                for p in self.a_col_ptr[k + 1]..self.a_col_ptr[n] {
                    if self.a_row_idx[p] == k {
                        link += values[self.sources[p]];
                    } else {
                        branch += values[self.sources[p]];
                    }
                }
                let product = d * branch;
                if link.im == 0. && link.re.abs() == 1. && product.abs() <= 0.5 {
                    let det = product - Complex64::new(1., 0.);
                    let inverse = [branch / det, (link * -1.) / det, d / det];
                    if !inverse.iter().all(|v| v.is_finite()) {
                        return Err(FactorError::NonFinite { col });
                    }
                    ws.terminal_pair = Some(inverse);
                    ws.branch_scale[0] = 1.;
                    break;
                }
            }
            let d_norm = d.abs();
            if d_norm == 0.0 {
                return Err(FactorError::SingularPivot { col, pivot: 0.0 });
            }
            // `d_max` alone accepts any nonzero first pivot, however small it
            // is against the off-diagonal entries it has to eliminate.
            if d_norm < PIVOT_TOL * d_max.max(f64::from_bits(ws.col_max[k])) {
                return Err(FactorError::SingularPivot { col, pivot: d_norm });
            }
            if d_norm > d_max {
                d_max = d_norm;
            }
            // 1 / d = conj(d) / |d|² — provided by Complex64's Div impl,
            // which does its own scaled reciprocal. Use it as the ring
            // reciprocal, not as a conjugation step.
            let d_inv = Complex64::new(1.0, 0.0) / d;
            // The reciprocal of a subnormal pivot can overflow.
            if !d_inv.is_finite() {
                return Err(FactorError::NonFinite { col });
            }
            ws.d_inv[k] = d_inv;
        }

        ws.factored = Some(
            previous
                .filter(|p| Arc::ptr_eq(p, self))
                .unwrap_or_else(|| self.clone()),
        );
        Ok(())
    }

    /// Solve `A x = rhs` in place using the stored factorisation.
    pub fn apply_into(
        &self,
        ws: &ComplexLdlWorkspace,
        rhs: &mut [Complex64],
    ) -> Result<(), FactorError> {
        if rhs.len() != self.n {
            return Err(FactorError::DimMismatch);
        }
        if !ws.matches(self) {
            return Err(FactorError::SymbolicMismatch);
        }
        solve_single(self, ws, rhs)
    }

    /// Solve `A x_i = rhs_i` for every RHS. Produces bit-identical output
    /// to independent `apply_into` calls (same op order, same associativity).
    pub fn apply_multi(
        &self,
        ws: &ComplexLdlWorkspace,
        rhss: &mut [&mut [Complex64]],
    ) -> Result<(), FactorError> {
        if !ws.matches(self) {
            return Err(FactorError::SymbolicMismatch);
        }
        for r in rhss.iter() {
            if r.len() != self.n {
                return Err(FactorError::DimMismatch);
            }
        }
        for r in rhss {
            solve_single(self, ws, r)?;
        }
        Ok(())
    }
}

#[inline]
fn solve_single(
    plan: &ComplexSymPlan,
    ws: &ComplexLdlWorkspace,
    rhs: &mut [Complex64],
) -> Result<(), FactorError> {
    let n = if ws.terminal_pair.is_some() {
        plan.n - 2
    } else {
        plan.n
    };
    // (S A S) y = S b, x = S y.
    let scale_branches = |rhs: &mut [Complex64]| {
        for (&j, &scale) in plan.order[plan.first_branch..].iter().zip(&ws.branch_scale) {
            rhs[j] = rhs[j] * scale;
        }
    };
    scale_branches(rhs);
    // Forward substitution: L y = b, L unit lower.
    for i in 0..n {
        let xi = rhs[plan.order[i]];
        for p in plan.l_col_ptr[i]..plan.l_col_ptr[i + 1] {
            let r = plan.l_row_idx[p];
            let lv = ws.l_val[p];
            rhs[plan.order[r]] -= lv * xi;
        }
        // Later columns touch only larger indices.
        rhs[plan.order[i]] = xi * ws.d_inv[i];
    }
    if let Some([a, b, c]) = ws.terminal_pair {
        let (rail, branch) = (plan.order[n], plan.order[n + 1]);
        let (p, q) = (rhs[rail], rhs[branch]);
        rhs[rail] = a * p + b * q;
        rhs[branch] = b * p + c * q;
        if !rhs[rail].is_finite() || !rhs[branch].is_finite() {
            return Err(FactorError::NonFinite { col: branch });
        }
    }
    // Backward substitution: Lᵀ z = y (NO conjugation — complex symmetric).
    for i in (0..n).rev() {
        let mut xi = rhs[plan.order[i]];
        for p in plan.l_col_ptr[i]..plan.l_col_ptr[i + 1] {
            let r = plan.l_row_idx[p];
            let lv = ws.l_val[p];
            xi -= lv * rhs[plan.order[r]];
        }
        if !xi.is_finite() {
            return Err(FactorError::NonFinite { col: plan.order[i] });
        }
        rhs[plan.order[i]] = xi;
    }
    scale_branches(rhs);
    Ok(())
}

/// Factor and solve four frequencies that share one symbolic plan.
pub fn apply_batch_4freq(
    plan: &Arc<ComplexSymPlan>,
    values: [&[Complex64]; 4],
    rhss: [&mut [Complex64]; 4],
) -> Result<(), FactorError> {
    let mut ws = ComplexLdlWorkspace::new(plan);
    let [v0, v1, v2, v3] = values;
    let [r0, r1, r2, r3] = rhss;
    for (vals, rhs) in [(v0, r0), (v1, r1), (v2, r2), (v3, r3)] {
        plan.factor_into(vals, &mut ws)?;
        plan.apply_into(&ws, rhs)?;
    }
    Ok(())
}

/// Concrete numeric factor pairing an `Arc<ComplexSymPlan>` with a
/// per-thread workspace.
#[derive(Debug)]
pub struct ComplexSymLdlFactor {
    plan: Arc<ComplexSymPlan>,
    ws: ComplexLdlWorkspace,
}

impl ComplexSymLdlFactor {
    pub fn new(plan: Arc<ComplexSymPlan>) -> Self {
        let ws = ComplexLdlWorkspace::new(&plan);
        Self { plan, ws }
    }
    pub fn plan(&self) -> &Arc<ComplexSymPlan> {
        &self.plan
    }
    pub fn workspace(&self) -> &ComplexLdlWorkspace {
        &self.ws
    }
}

impl SymbolicFactor<Complex64> for ComplexSymLdlFactor {
    fn dim(&self) -> usize {
        self.plan.n
    }
    fn factor_nnz(&self) -> usize {
        self.plan.l_col_ptr[self.plan.n]
    }
    fn fingerprint(&self) -> u64 {
        COMPLEX_FINGERPRINT
    }
}

impl NumericFactor<Complex64> for ComplexSymLdlFactor {
    fn refactor(&mut self, values: &[Complex64]) -> Result<(), FactorError> {
        self.plan.factor_into(values, &mut self.ws)
    }
    fn solve_in_place(&self, rhs: &mut [Complex64]) -> Result<(), FactorError> {
        self.plan.apply_into(&self.ws, rhs)
    }
    fn solve_multi(&self, rhss: &mut [&mut [Complex64]]) -> Result<(), FactorError> {
        self.plan.apply_multi(&self.ws, rhss)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linear::Backend;
    use crate::sparse_lu::{ComplexGpLu, SparseLuBackend};
    use crate::{parse_netlist, Circuit, Result};

    // Eliminating n0 makes the loads a clique. A chain off the last load
    // contributes exactly one more strict L entry per link.
    fn rc_star(loads: usize, links: usize) -> Result<Circuit> {
        let mut deck = String::from("I1 0 n0 AC 1\n");
        for i in 1..=loads + links {
            let j = if i <= loads { 0 } else { i - 1 };
            deck += &format!("R{i} n{j} n{i} 1k\nRg{i} n{i} 0 10k\nC{i} n{i} 0 1p\n");
        }
        parse_netlist(&deck)
    }

    #[test]
    fn ac_fill_cap_is_inclusive_and_leaves_interior_builds_uncapped() -> Result<()> {
        // 4096 vs 4097, then either side of the eight-times-input budget.
        for (loads, links, admitted) in [
            (90, 1, true),
            (90, 2, false),
            (100, 100, false),
            (100, 120, true),
        ] {
            let view = rc_star(loads, links)?.inspect_operating_point(&Backend::Auto)?;
            let (a, _, _) = view.ac_pencil().unwrap();
            // Check the natural reach separately. AMD avoids the clique, so
            // even a star that exceeded the cap can now use the AC plan.
            let column = |j: usize| a.row_idx[a.col_ptr[j]..a.col_ptr[j + 1]].iter().copied();
            let (_, natural) = ComplexSymPlan::counts(a.n, usize::MAX, column).unwrap();
            assert_eq!(
                natural.iter().sum::<usize>(),
                loads * (loads + 1) / 2 + links
            );
            let cap = a.row_idx.len().saturating_mul(8).max(4096);
            assert_eq!(ComplexSymPlan::counts(a.n, cap, column).is_some(), admitted);
            let full = ComplexSymPlan::build_interior(a.n, &a.col_ptr, &a.row_idx).unwrap();
            assert_eq!(full.factor_nnz(), loads + links);
            assert_eq!(
                view.complex_sym_plan().unwrap().factor_nnz(),
                full.factor_nnz()
            );
            let capped = |limit| {
                ComplexSymPlan::build_with_branches(a.n, &a.col_ptr, &a.row_idx, &[], limit)
            };
            assert!(capped(full.factor_nnz()).is_ok());
            assert!(capped(full.factor_nnz() - 1).is_err());
        }
        Ok(())
    }

    #[test]
    fn ac_sweep_matches_lu_on_stars_and_keeps_the_32_node_cutoff() -> Result<()> {
        let grid: &[f64] = &[0., 1e3, 1e6, 1e9];
        let bits = |z: &Complex64| [z.re.to_bits(), z.im.to_bits()];
        for (loads, links, grid) in [
            (1, 30, grid),
            (1, 31, grid),
            (1, 999, &grid[..3]),
            (1, 999, grid),
            (1000, 0, grid),
            (2000, 0, grid),
        ] {
            let c = rc_star(loads, links)?;
            let view = c.inspect_operating_point(&Backend::Auto)?;
            let (a, g, cap) = view.ac_pencil().unwrap();
            assert_eq!(a.n, loads + links + 1);
            assert_eq!(c.inspect_node_index("n0"), Some(0));
            assert_eq!(view.complex_sym_plan().unwrap().factor_nnz(), a.n - 1);
            // At 1 GHz the long ladder's tail underflows. A failed residual
            // check sends the whole sweep to LU, including its DC point.
            let fallback = links == 999 && grid.contains(&1e9);
            let sweep =
                |workers| c.map_ac_frequencies(grid, None, workers, &Backend::Auto, |p| p.x);
            let one = sweep(1)?;
            let four = sweep(4)?;
            let mut lu = ComplexGpLu::analyze(a)?;
            for (k, &hz) in grid.iter().enumerate() {
                let single = c.ac_solve_symmetric(hz, None, &Backend::Auto)?;
                assert_eq!(single.is_none(), links == 999 && hz == 1e9);
                // The LU stamp rounds C*f before multiplying by tau.
                let values: Vec<_> = g
                    .iter()
                    .zip(cap)
                    .map(|(&g, &c)| Complex64::new(g, c * hz * std::f64::consts::TAU))
                    .collect();
                lu.factor(&values)?;
                let mut x = vec![Complex64::default(); a.n];
                x[0] = Complex64::new(1., 0.);
                lu.solve(&mut x, &mut vec![Complex64::default(); a.n]);
                let expected = if a.n <= 32 || fallback {
                    x
                } else {
                    let single = single.unwrap();
                    for (&v, &reference) in single.x.iter().zip(&x) {
                        assert!((v - reference).abs() <= 1e-12 * reference.abs());
                    }
                    single.x
                };
                for actual in [&one[k], &four[k]] {
                    assert!(
                        actual.iter().map(bits).eq(expected.iter().map(bits)),
                        "{loads} loads, {links} links, {hz} Hz"
                    );
                }
            }
        }
        Ok(())
    }
}

#[test]
fn permuted_upper_triangle_preserves_duplicate_slots_and_rhs_order() -> crate::Result<()> {
    const N: usize = 64;
    let z = Complex64::new;
    let mut cols = vec![0, 1];
    let mut rows = vec![0];
    let mut values = vec![z(N as f64, 0.)];
    for j in 1..N {
        rows.extend([0, 0, j]);
        values.extend([z(-0.25, 0.), z(-0.75, 0.), z(2., j as f64 / N as f64)]);
        cols.push(rows.len());
    }
    let plan = ComplexSymPlan::build_interior(N, &cols, &rows).unwrap();
    assert_eq!(plan.factor_nnz(), N - 1);
    let run = |workers| -> crate::Result<_> {
        let mut results = vec![Vec::new(); 4];
        super::parallel(&mut results, workers, 1, |k, bits| {
            let x = |j: usize| z(j as f64 / N as f64, k as f64);
            let mut rhs = vec![values[0] * x(0)];
            for j in 1..N {
                rhs[0] -= x(j);
                rhs.push(values[3 * j] * x(j) - x(0));
            }
            let mut ws = ComplexLdlWorkspace::new(&plan);
            plan.factor_into(&values, &mut ws).unwrap();
            plan.apply_into(&ws, &mut rhs).unwrap();
            for (j, v) in rhs.into_iter().enumerate() {
                assert!((v - x(j)).abs() < 1e-13);
                bits.push([v.re.to_bits(), v.im.to_bits()]);
            }
            Ok(())
        })?;
        Ok(results)
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}
