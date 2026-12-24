//! Non-conjugate complex-symmetric LDLᵀ sparse direct solver.
//!
//! Tailored for PEX P1 passive RC AC / `.noise` analyses, where the MNA
//! stamp at angular frequency `w` is `A(w) = G + j·w·C = Aᵀ` but **not**
//! Hermitian (`Aᴴ ≠ A`). A standard Hermitian Cholesky or LDLᴴ would feed
//! the wrong complex conjugates into every update and silently give the
//! wrong answer; this file performs the strictly symmetric factorisation
//! `A = P L D Lᵀ Pᵀ` with **no conjugation anywhere**.
//!
//! Identity ordering, deterministic by construction, zero randomness and
//! fail-closed on isotropic complex zero pivots so the outer solver can
//! cleanly fall back to unsymmetric complex LU.

use super::factor_trait::{FactorError, NumericFactor, SymbolicFactor};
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
    a_col_ptr: Vec<usize>,
    a_row_idx: Vec<usize>,
    parent: Vec<usize>,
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
        if col_ptr.len() != n + 1 {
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

        // Pass 1: elimination tree via Davis path compression.
        let mut parent = vec![NO_PARENT; n];
        let mut ancestor = vec![NO_PARENT; n];
        for k in 0..n {
            for &r in &row_idx[col_ptr[k]..col_ptr[k + 1]] {
                let mut i = r;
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
        let mut flag = vec![UNMARKED; n];
        for k in 0..n {
            flag[k] = k;
            for &r in &row_idx[col_ptr[k]..col_ptr[k + 1]] {
                let mut i = r;
                if i >= k {
                    continue;
                }
                while flag[i] != k {
                    l_counts[i] += 1;
                    flag[i] = k;
                    if parent[i] == NO_PARENT {
                        break;
                    }
                    i = parent[i];
                }
            }
        }

        let mut l_col_ptr = vec![0usize; n + 1];
        for j in 0..n {
            l_col_ptr[j + 1] = l_col_ptr[j] + l_counts[j];
        }
        let nnz = l_col_ptr[n];

        // Pass 3: fill row indices via the same walk. Monotonic `k` keeps
        // each column of `L` in strictly ascending row order.
        let mut l_row_idx = vec![0usize; nnz];
        for f in flag.iter_mut() {
            *f = UNMARKED;
        }
        let mut lnz = vec![0usize; n];
        for k in 0..n {
            flag[k] = k;
            for &r in &row_idx[col_ptr[k]..col_ptr[k + 1]] {
                let mut i = r;
                if i >= k {
                    continue;
                }
                while flag[i] != k {
                    let slot = l_col_ptr[i] + lnz[i];
                    l_row_idx[slot] = k;
                    lnz[i] += 1;
                    flag[i] = k;
                    if parent[i] == NO_PARENT {
                        break;
                    }
                    i = parent[i];
                }
            }
        }

        Ok(Arc::new(ComplexSymPlan {
            n,
            a_col_ptr: col_ptr.to_vec(),
            a_row_idx: row_idx.to_vec(),
            parent,
            l_col_ptr,
            l_row_idx,
        }))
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
    y: Vec<Complex64>,
    /// Largest entry (max-component norm) of each column of the symmetric input.
    col_max: Vec<f64>,
    pattern: Vec<usize>,
    flag: Vec<usize>,
    flag_gen: usize,
    lnz: Vec<usize>,
    /// Largest entry (max-component norm) of `L` in the last factorisation.
    max_multiplier: f64,
    factored: bool,
}

impl ComplexLdlWorkspace {
    pub fn new(plan: &ComplexSymPlan) -> Self {
        Self {
            l_val: vec![Complex64::default(); plan.factor_nnz()],
            d_inv: vec![Complex64::default(); plan.n],
            y: vec![Complex64::default(); plan.n],
            col_max: vec![0.0; plan.n],
            pattern: vec![0; plan.n],
            flag: vec![UNMARKED; plan.n],
            flag_gen: 0,
            lnz: vec![0; plan.n],
            max_multiplier: 0.0,
            factored: false,
        }
    }

    #[inline]
    pub fn is_factored(&self) -> bool {
        self.factored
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
    /// Numeric factorisation. `values[p]` corresponds to the entry at
    /// row `a_row_idx[p]`, column `k` where
    /// `a_col_ptr[k] <= p < a_col_ptr[k+1]`. Zero heap allocations.
    pub fn factor_into(
        self: &Arc<ComplexSymPlan>,
        values: &[Complex64],
        ws: &mut ComplexLdlWorkspace,
    ) -> Result<(), FactorError> {
        // Invalidate first: no early return may leave stale factors usable.
        ws.factored = false;
        if values.len() != self.a_col_ptr[self.n] {
            return Err(FactorError::DimMismatch);
        }
        if ws.l_val.len() != self.l_col_ptr[self.n]
            || ws.d_inv.len() != self.n
            || ws.y.len() != self.n
            || ws.col_max.len() != self.n
            || ws.pattern.len() != self.n
            || ws.flag.len() != self.n
            || ws.lnz.len() != self.n
        {
            return Err(FactorError::SymbolicMismatch);
        }

        let n = self.n;
        ws.flag_gen = ws.flag_gen.wrapping_add(1);
        let zero = Complex64::default();
        for v in ws.y.iter_mut() {
            *v = zero;
        }
        for f in ws.flag.iter_mut() {
            *f = UNMARKED;
        }
        for c in ws.lnz.iter_mut() {
            *c = 0;
        }

        // The pattern may hold only the upper triangle, so every entry counts
        // for both its column and its row.
        ws.col_max.fill(0.0);
        for k in 0..n {
            for p in self.a_col_ptr[k]..self.a_col_ptr[k + 1] {
                let v = values[p];
                let size = v.re.abs().max(v.im.abs());
                for i in [k, self.a_row_idx[p]] {
                    ws.col_max[i] = ws.col_max[i].max(size);
                }
            }
        }

        let mut d_max: f64 = 0.0;
        ws.max_multiplier = 0.0;

        for k in 0..n {
            // --- pattern + scatter A[:,k] upper into y -----------------
            let mut top = n;
            ws.flag[k] = k;
            let mut diag = zero;
            for p in self.a_col_ptr[k]..self.a_col_ptr[k + 1] {
                let row = self.a_row_idx[p];
                let v = values[p];
                if row == k {
                    diag += v;
                } else if row < k {
                    ws.y[row] += v;
                    let mut i = row;
                    let mut len = 0usize;
                    while ws.flag[i] != k {
                        ws.pattern[len] = i;
                        len += 1;
                        ws.flag[i] = k;
                        if self.parent[i] == NO_PARENT {
                            break;
                        }
                        i = self.parent[i];
                    }
                    while len > 0 {
                        len -= 1;
                        top -= 1;
                        ws.pattern[top] = ws.pattern[len];
                    }
                }
            }

            // --- numeric up-looking elimination (NO conjugation) -------
            let mut d = diag;
            while top < n {
                let i = ws.pattern[top];
                top += 1;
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
            if !d.re.is_finite() || !d.im.is_finite() {
                return Err(FactorError::NonFinite { col: k });
            }
            let d_norm = d.abs();
            if d_norm == 0.0 {
                return Err(FactorError::SingularPivot { col: k, pivot: 0.0 });
            }
            // `d_max` alone accepts any nonzero first pivot, however small it
            // is against the off-diagonal entries it has to eliminate.
            if d_norm < PIVOT_TOL * d_max.max(ws.col_max[k]) {
                return Err(FactorError::SingularPivot {
                    col: k,
                    pivot: d_norm,
                });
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
                return Err(FactorError::NonFinite { col: k });
            }
            ws.d_inv[k] = d_inv;
        }

        ws.factored = true;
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
        if !ws.factored {
            return Err(FactorError::SymbolicMismatch);
        }
        solve_single(self, ws, rhs);
        Ok(())
    }

    /// Solve `A x_i = rhs_i` for every RHS. Produces bit-identical output
    /// to independent `apply_into` calls (same op order, same associativity).
    pub fn apply_multi(
        &self,
        ws: &ComplexLdlWorkspace,
        rhss: &mut [&mut [Complex64]],
    ) -> Result<(), FactorError> {
        if !ws.factored {
            return Err(FactorError::SymbolicMismatch);
        }
        for r in rhss.iter() {
            if r.len() != self.n {
                return Err(FactorError::DimMismatch);
            }
        }
        const TILE: usize = 8;
        let mut base = 0usize;
        while base < rhss.len() {
            let end = (base + TILE).min(rhss.len());
            let (_head, tail) = rhss.split_at_mut(base);
            let slice = &mut tail[..end - base];
            for r in slice.iter_mut() {
                solve_single(self, ws, r);
            }
            base = end;
        }
        Ok(())
    }
}

#[inline]
fn solve_single(plan: &ComplexSymPlan, ws: &ComplexLdlWorkspace, rhs: &mut [Complex64]) {
    let n = plan.n;
    // Forward substitution: L y = b, L unit lower.
    for i in 0..n {
        let xi = rhs[i];
        for p in plan.l_col_ptr[i]..plan.l_col_ptr[i + 1] {
            let r = plan.l_row_idx[p];
            let lv = ws.l_val[p];
            rhs[r] -= lv * xi;
        }
    }
    // Diagonal scale: y <- D^{-1} y.
    for i in 0..n {
        rhs[i] = rhs[i] * ws.d_inv[i];
    }
    // Backward substitution: Lᵀ z = y (NO conjugation — complex symmetric).
    for i in (0..n).rev() {
        let mut xi = rhs[i];
        for p in plan.l_col_ptr[i]..plan.l_col_ptr[i + 1] {
            let r = plan.l_row_idx[p];
            let lv = ws.l_val[p];
            xi -= lv * rhs[r];
        }
        rhs[i] = xi;
    }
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
