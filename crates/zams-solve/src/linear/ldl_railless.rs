//! Rail-less symmetric positive-definite LDLᵀ sparse direct solver.
//!
//! Tailored for PEX P0 passive RC interior subblocks (`G + a0·C`), where the
//! voltage-source rails have already been eliminated. The factorisation is
//! strictly up-looking (Davis / Rothberg), deterministic by construction and
//! fail-closed on non-SPD input so the outer bordered block elimination
//! (`reduced.rs`) can fall back to sparse LU without silent clamping.
//!
//! Tridiagonal ladders are fill-free in natural order. Wider patterns use
//! deterministic symmetric AMD, with inputs and solutions in caller order.

use super::factor_trait::{FactorError, NumericFactor, SymbolicFactor};
use crate::sparse_lu::{ordering, CscPattern};
use std::sync::Arc;

/// Locked tag for this arithmetic schedule. Bump on any order-of-ops change.
pub const FINGERPRINT: u64 = 0x4c44_4c02;

use crate::policy::LDL_PIVOT_TOL as PIVOT_TOL;

const NO_PARENT: usize = usize::MAX;
const UNMARKED: usize = usize::MAX;

/// Immutable symbolic analysis: elimination tree and lower-triangular
/// `L` CSC sparsity pattern, along with the retained input CSC pattern
/// so numeric scatters can be done without heap allocation.
#[derive(Debug)]
pub struct Plan {
    n: usize,
    input_len: usize,
    sources: Vec<usize>,
    swaps: Vec<(usize, usize)>,
    a_col_ptr: Vec<usize>,
    a_row_idx: Vec<usize>,
    parent: Vec<usize>,
    l_col_ptr: Vec<usize>,
    l_row_idx: Vec<usize>,
}

impl Plan {
    /// Analyse the symmetric sparsity pattern of an interior block and
    /// produce a reusable symbolic plan. `col_ptr` / `row_idx` describe
    /// the full (or at least upper-triangular) CSC pattern of `A = G + a0·C`.
    pub fn build_interior(
        n: usize,
        col_ptr: &[usize],
        row_idx: &[usize],
    ) -> Result<Arc<Plan>, FactorError> {
        if n.checked_add(1) != Some(col_ptr.len()) {
            return Err(FactorError::DimMismatch);
        }
        if col_ptr[0] != 0 || col_ptr.windows(2).any(|w| w[0] > w[1]) || col_ptr[n] != row_idx.len()
        {
            return Err(FactorError::SymbolicMismatch);
        }
        for &r in row_idx {
            if r >= n {
                return Err(FactorError::SymbolicMismatch);
            }
        }

        let input_len = row_idx.len();
        let mut sources = Vec::new();
        let mut swaps = Vec::new();
        let mut a = CscPattern {
            n,
            col_ptr: col_ptr.to_vec(),
            row_idx: row_idx.to_vec(),
        };
        if (0..n).any(|j| {
            row_idx[col_ptr[j]..col_ptr[j + 1]]
                .iter()
                .any(|&i| i.abs_diff(j) > 1)
        }) {
            let mut order = ordering::amd(&a, &(0..n).collect::<Vec<_>>());
            let mut inverse = vec![0; n];
            for (k, &j) in order.iter().enumerate() {
                inverse[j] = k;
            }
            // Only the original upper triangle is authoritative. An edge
            // may cross the diagonal under symmetric permutation.
            let mut entries = Vec::new();
            for j in 0..n {
                for p in col_ptr[j]..col_ptr[j + 1] {
                    if row_idx[p] <= j {
                        let (r, c) = (inverse[row_idx[p]], inverse[j]);
                        entries.push((r.max(c), r.min(c), p));
                    }
                }
            }
            entries.sort_unstable();
            a.col_ptr.fill(0);
            a.row_idx.clear();
            for (c, r, p) in entries {
                a.col_ptr[c + 1] += 1;
                a.row_idx.push(r);
                sources.push(p);
            }
            for j in 0..n {
                a.col_ptr[j + 1] += a.col_ptr[j];
            }
            // Encode the gather as swaps so solves need no allocation.
            for i in 0..n {
                let mut j = i;
                while order[j] != i {
                    let next = order[j];
                    swaps.push((j, next));
                    order[j] = j;
                    j = next;
                }
                order[j] = j;
            }
        }
        let (col_ptr, row_idx) = (&a.col_ptr, &a.row_idx);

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

        Ok(Arc::new(Plan {
            n,
            input_len,
            sources,
            swaps,
            a_col_ptr: a.col_ptr,
            a_row_idx: a.row_idx,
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
        self.input_len
    }
}

impl SymbolicFactor<f64> for Plan {
    fn dim(&self) -> usize {
        self.n
    }
    fn factor_nnz(&self) -> usize {
        self.l_col_ptr[self.n]
    }
    fn fingerprint(&self) -> u64 {
        FINGERPRINT
    }
}

/// Reusable per-thread numeric workspace. Sized once from a `Plan`; every
/// subsequent `factor_into` / `apply_into` / `apply_multi` performs zero
/// heap allocation.
#[derive(Debug, Clone)]
pub struct LdlWorkspace {
    l_val: Vec<f64>,
    d_inv: Vec<f64>,
    y: Vec<f64>,
    rhs4: Vec<[f64; 4]>,
    pattern: Vec<usize>,
    flag: Vec<usize>,
    flag_gen: usize,
    lnz: Vec<usize>,
    factored: bool,
}

impl LdlWorkspace {
    pub(crate) fn pack(&self, arena: &mut Vec<f64>) {
        debug_assert!(self.factored);
        arena.extend_from_slice(&self.l_val);
        arena.extend_from_slice(&self.d_inv);
    }

    pub fn new(plan: &Plan) -> Self {
        Self {
            l_val: vec![0.0; plan.factor_nnz()],
            d_inv: vec![0.0; plan.n],
            y: vec![0.0; plan.n],
            rhs4: vec![[0.; 4]; plan.n],
            pattern: vec![0; plan.n],
            flag: vec![UNMARKED; plan.n],
            flag_gen: 0,
            lnz: vec![0; plan.n],
            factored: false,
        }
    }

    /// Input and output of [`Plan::apply_multi4`], indexed by original row
    /// then RHS lane. Fill all four lanes before each solve.
    pub fn rhs4_mut(&mut self) -> &mut [[f64; 4]] {
        &mut self.rhs4
    }

    #[inline]
    pub fn is_factored(&self) -> bool {
        self.factored
    }
}

impl Plan {
    pub(crate) fn bytes(&self) -> usize {
        size_of::<Self>()
            + size_of::<usize>()
                * (self.sources.capacity()
                    + 2 * self.swaps.capacity()
                    + self.a_col_ptr.capacity()
                    + self.a_row_idx.capacity()
                    + self.parent.capacity()
                    + self.l_col_ptr.capacity()
                    + self.l_row_idx.capacity())
    }

    pub(crate) fn solve_packed(&self, packed: &[f64], rhs: &mut [f64]) {
        let (l, d) = packed.split_at(self.factor_nnz());
        solve_single(self, l, d, rhs);
    }

    /// Numeric factorisation. `values[p]` must correspond to the entry at
    /// row `a_row_idx[p]`, column `k` where `a_col_ptr[k] <= p < a_col_ptr[k+1]`.
    /// Zero heap allocations.
    pub fn factor_into(
        self: &Arc<Plan>,
        values: &[f64],
        ws: &mut LdlWorkspace,
    ) -> Result<(), FactorError> {
        ws.factored = false;
        if values.len() != self.input_len {
            return Err(FactorError::DimMismatch);
        }
        if ws.l_val.len() != self.l_col_ptr[self.n]
            || ws.d_inv.len() != self.n
            || ws.y.len() != self.n
            || ws.pattern.len() != self.n
            || ws.flag.len() != self.n
            || ws.lnz.len() != self.n
        {
            return Err(FactorError::SymbolicMismatch);
        }

        let n = self.n;
        ws.flag_gen = ws.flag_gen.wrapping_add(1);
        for v in ws.y.iter_mut() {
            *v = 0.0;
        }
        for f in ws.flag.iter_mut() {
            *f = UNMARKED;
        }
        for c in ws.lnz.iter_mut() {
            *c = 0;
        }

        let mut d_max: f64 = 0.0;

        for k in 0..n {
            // --- pattern + scatter A[:,k] upper into y -----------------
            let mut top = n;
            ws.flag[k] = k;
            let mut diag = 0.0;
            for p in self.a_col_ptr[k]..self.a_col_ptr[k + 1] {
                let row = self.a_row_idx[p];
                let v = values[if self.sources.is_empty() {
                    p
                } else {
                    self.sources[p]
                }];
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

            // --- numeric up-looking elimination ------------------------
            let mut d = diag;
            while top < n {
                let i = ws.pattern[top];
                top += 1;
                let yi = ws.y[i];
                ws.y[i] = 0.0;
                let col_start = self.l_col_ptr[i];
                let col_fill = ws.lnz[i];
                for p in col_start..col_start + col_fill {
                    let r = self.l_row_idx[p];
                    ws.y[r] -= ws.l_val[p] * yi;
                }
                let l_ki = yi * ws.d_inv[i];
                d -= l_ki * yi;
                let slot = col_start + col_fill;
                // row index already fixed by symbolic phase: must equal k.
                debug_assert_eq!(self.l_row_idx[slot], k);
                ws.l_val[slot] = l_ki;
                ws.lnz[i] += 1;
            }

            // --- fail-closed SPD check ---------------------------------
            if !d.is_finite() {
                return Err(FactorError::NonFinite { col: k });
            }
            if d <= 0.0 {
                return Err(FactorError::SingularPivot { col: k, pivot: d });
            }
            if d < PIVOT_TOL * d_max {
                return Err(FactorError::SingularPivot { col: k, pivot: d });
            }
            if d.abs() > d_max {
                d_max = d.abs();
            }
            ws.d_inv[k] = 1.0 / d;
            if !ws.d_inv[k].is_finite() {
                return Err(FactorError::NonFinite { col: k });
            }
        }

        ws.factored = true;
        Ok(())
    }

    /// Solve `A x = rhs` in place using the stored factorisation.
    pub fn apply_into(&self, ws: &LdlWorkspace, rhs: &mut [f64]) -> Result<(), FactorError> {
        if rhs.len() != self.n {
            return Err(FactorError::DimMismatch);
        }
        if !ws.factored {
            return Err(FactorError::SymbolicMismatch);
        }
        solve_single(self, &ws.l_val, &ws.d_inv, rhs);
        Ok(())
    }

    /// Solve four independent columns in [`LdlWorkspace::rhs4_mut`] in place.
    /// Only the lane loop is independent. Keep the sparse traversal and
    /// separate multiply/subtract operations identical to `solve_single`.
    pub fn apply_multi4(&self, ws: &mut LdlWorkspace) -> Result<(), FactorError> {
        if ws.rhs4.len() != self.n {
            return Err(FactorError::DimMismatch);
        }
        if !ws.factored || ws.l_val.len() != self.factor_nnz() {
            return Err(FactorError::SymbolicMismatch);
        }
        let rhs = &mut ws.rhs4;
        for &(i, j) in &self.swaps {
            rhs.swap(i, j);
        }
        for i in 0..self.n {
            let xi = rhs[i];
            for p in self.l_col_ptr[i]..self.l_col_ptr[i + 1] {
                let l = ws.l_val[p];
                let row = &mut rhs[self.l_row_idx[p]];
                for lane in 0..4 {
                    row[lane] -= l * xi[lane];
                }
            }
        }
        for (row, &d) in rhs.iter_mut().zip(&ws.d_inv) {
            for x in row {
                *x *= d;
            }
        }
        for i in (0..self.n).rev() {
            let mut xi = rhs[i];
            for p in self.l_col_ptr[i]..self.l_col_ptr[i + 1] {
                let l = ws.l_val[p];
                let row = rhs[self.l_row_idx[p]];
                for lane in 0..4 {
                    xi[lane] -= l * row[lane];
                }
            }
            rhs[i] = xi;
        }
        for &(i, j) in self.swaps.iter().rev() {
            rhs.swap(i, j);
        }
        Ok(())
    }

    /// Solve `A x_i = rhs_i` for every RHS. Produces bit-identical output
    /// to independent `apply_into` calls (same op order, same associativity).
    pub fn apply_multi(
        &self,
        ws: &LdlWorkspace,
        rhss: &mut [&mut [f64]],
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
                solve_single(self, &ws.l_val, &ws.d_inv, r);
            }
            base = end;
        }
        Ok(())
    }
}

#[inline]
fn solve_single(plan: &Plan, l_val: &[f64], d_inv: &[f64], rhs: &mut [f64]) {
    let n = plan.n;
    for &(i, j) in &plan.swaps {
        rhs.swap(i, j);
    }
    // Forward substitution: L y = b, L unit lower.
    for i in 0..n {
        let xi = rhs[i];
        for p in plan.l_col_ptr[i]..plan.l_col_ptr[i + 1] {
            rhs[plan.l_row_idx[p]] -= l_val[p] * xi;
        }
    }
    // Diagonal scale: y <- D^{-1} y.
    for i in 0..n {
        rhs[i] *= d_inv[i];
    }
    // Backward substitution: Lᵀ z = y.
    for i in (0..n).rev() {
        let mut xi = rhs[i];
        for p in plan.l_col_ptr[i]..plan.l_col_ptr[i + 1] {
            xi -= l_val[p] * rhs[plan.l_row_idx[p]];
        }
        rhs[i] = xi;
    }
    for &(i, j) in plan.swaps.iter().rev() {
        rhs.swap(i, j);
    }
}

/// Concrete numeric factor pairing an `Arc<Plan>` with a per-thread workspace.
#[derive(Debug)]
pub struct LdlFactor {
    plan: Arc<Plan>,
    ws: LdlWorkspace,
}

impl LdlFactor {
    pub fn new(plan: Arc<Plan>) -> Self {
        let ws = LdlWorkspace::new(&plan);
        Self { plan, ws }
    }
    pub fn plan(&self) -> &Arc<Plan> {
        &self.plan
    }
    pub fn workspace(&self) -> &LdlWorkspace {
        &self.ws
    }
}

impl SymbolicFactor<f64> for LdlFactor {
    fn dim(&self) -> usize {
        self.plan.n
    }
    fn factor_nnz(&self) -> usize {
        self.plan.l_col_ptr[self.plan.n]
    }
    fn fingerprint(&self) -> u64 {
        FINGERPRINT
    }
}

impl NumericFactor<f64> for LdlFactor {
    fn refactor(&mut self, values: &[f64]) -> Result<(), FactorError> {
        self.plan.factor_into(values, &mut self.ws)
    }
    fn solve_in_place(&self, rhs: &mut [f64]) -> Result<(), FactorError> {
        self.plan.apply_into(&self.ws, rhs)
    }
    fn solve_multi(&self, rhss: &mut [&mut [f64]]) -> Result<(), FactorError> {
        self.plan.apply_multi(&self.ws, rhss)
    }
}
