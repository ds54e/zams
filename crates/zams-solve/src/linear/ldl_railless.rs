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
use super::{all_finite, subtract_product, two_sum};
use crate::policy::LDL_PIVOT_TOL as PIVOT_TOL;
use crate::sparse_lu::{ordering, CscPattern};
use std::sync::Arc;

/// Locked tag for this arithmetic schedule. Bump on any order-of-ops change.
pub const FINGERPRINT: u64 = 0x4c44_4c03;

const NO_PARENT: usize = usize::MAX;
const UNMARKED: usize = usize::MAX;
// Spend extra precision when scaling or cancellation costs over 16 bits
// relative to the input diagonal. The rank test is independent of this.
const COMPENSATE_BELOW: f64 = 1. / 65_536.;

/// Immutable symbolic analysis of the input CSC and the reaches of L.
/// Offsets are usize even when the number of entries exceeds u32::MAX.
#[derive(Debug)]
pub struct Plan {
    n: usize,
    input_len: usize,
    sources: Vec<usize>,
    // From elimination order to caller order.
    order: Vec<u32>,
    ladder: bool,
    a_col_ptr: Vec<usize>,
    a_row_idx: Vec<usize>,
    // L rows in elimination order, with column indices in caller order.
    l_row_ptr: Vec<usize>,
    l_col_idx: Vec<u32>,
    // L columns in caller order, with destinations in caller order.
    l_col_ptr: Vec<usize>,
    l_row_idx: Vec<u32>,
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
        if u32::try_from(n).is_err() || n.checked_add(1) != Some(col_ptr.len()) {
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
        let mut order: Vec<u32> = (0..n as u32).collect();
        let mut a = CscPattern {
            n,
            col_ptr: col_ptr.to_vec(),
            row_idx: row_idx.to_vec(),
        };
        let tridiagonal = (0..n).all(|j| {
            row_idx[col_ptr[j]..col_ptr[j + 1]]
                .iter()
                .all(|&i| i.abs_diff(j) <= 1)
        });
        if !tridiagonal {
            let perm = ordering::amd(&a, &(0..n).collect::<Vec<_>>());
            let mut inverse = vec![0; n];
            for (k, &j) in perm.iter().enumerate() {
                order[k] = j as u32;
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

        // Record each reach once, in exactly the up-looking order. The
        // paths are visited in reverse discovery order, child before parent.
        let mut flag = vec![UNMARKED; n];
        let mut l_row_ptr = vec![0; n + 1];
        let mut l_col_idx = Vec::new();
        let mut l_col_ptr = vec![0; n + 1];
        for k in 0..n {
            flag[k] = k;
            for &r in &row_idx[col_ptr[k]..col_ptr[k + 1]] {
                if r >= k {
                    continue;
                }
                let path = l_col_idx.len();
                let mut i = r;
                while i != NO_PARENT && flag[i] != k {
                    flag[i] = k;
                    l_col_idx.push(order[i]);
                    l_col_ptr[order[i] as usize + 1] += 1;
                    i = parent[i];
                }
                l_col_idx[path..].reverse();
            }
            l_col_idx[l_row_ptr[k]..].reverse();
            l_row_ptr[k + 1] = l_col_idx.len();
        }

        // Column lists only participate in numeric factorization. The
        // packed factor and both triangular solves use the row lists.
        for j in 0..n {
            l_col_ptr[j + 1] += l_col_ptr[j];
        }
        let mut l_row_idx = vec![0; l_col_idx.len()];
        let mut next = l_col_ptr[..n].to_vec();
        for (k, &dest) in order.iter().enumerate() {
            for &i in &l_col_idx[l_row_ptr[k]..l_row_ptr[k + 1]] {
                let slot = &mut next[i as usize];
                l_row_idx[*slot] = dest;
                *slot += 1;
            }
        }

        Ok(Arc::new(Plan {
            n,
            input_len,
            // An unbroken tridiagonal has exactly one entry per row after the first.
            ladder: tridiagonal && n > 1 && l_col_idx.len() == n - 1,
            sources,
            order,
            a_col_ptr: a.col_ptr,
            a_row_idx: a.row_idx,
            l_col_idx,
            l_row_ptr,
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
        self.l_col_idx.len()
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
        self.factor_nnz()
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
    // Only these two arrays are packed into the numeric cache.
    l_val: Vec<f64>,
    d_inv: Vec<f64>,
    d_lo: Vec<f64>,
    y: Vec<f64>,
    rhs4: Vec<[f64; 4]>,
    // Temporary column view for the up-looking updates.
    col_val: Vec<f64>,
    next: Vec<usize>,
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
            d_lo: vec![0.0; plan.n],
            y: vec![0.0; plan.n],
            rhs4: vec![[0.; 4]; plan.n],
            col_val: vec![0.; plan.factor_nnz()],
            next: vec![0; plan.n],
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
    pub(crate) fn solve_packed(&self, packed: &[f64], rhs: &mut [f64]) {
        let (l, d) = packed.split_at(self.factor_nnz());
        solve_single(self, l, d, rhs);
    }

    /// Factor values in the original CSC order without allocating.
    /// The upper triangle defines the symmetric matrix. The caller checks
    /// symmetry, but can supply either sign of off-diagonal coupling.
    pub fn factor_into(
        self: &Arc<Plan>,
        values: &[f64],
        ws: &mut LdlWorkspace,
    ) -> Result<(), FactorError> {
        ws.factored = false;
        if values.len() != self.input_len {
            return Err(FactorError::DimMismatch);
        }
        if ws.l_val.len() != self.factor_nnz()
            || ws.d_inv.len() != self.n
            || ws.d_lo.len() != self.n
            || ws.y.len() != self.n
            || ws.col_val.len() != self.factor_nnz()
            || ws.next.len() != self.n
        {
            return Err(FactorError::SymbolicMismatch);
        }

        if !all_finite(values) {
            // Also reject a non-finite value confined to the unused triangle.
            let p = if self.sources.is_empty() {
                values.iter().position(|v| !v.is_finite())
            } else {
                self.sources.iter().position(|&p| !values[p].is_finite())
            }
            .ok_or(FactorError::SymbolicMismatch)?;
            let col = self.a_col_ptr.partition_point(|&start| start <= p) - 1;
            return Err(FactorError::NonFinite { col });
        }
        self.factor::<false>(values, ws)?;
        ws.factored = true;
        Ok(())
    }

    fn factor<const COMPENSATE: bool>(
        &self,
        values: &[f64],
        ws: &mut LdlWorkspace,
    ) -> Result<(), FactorError> {
        ws.y.fill(0.);
        ws.next.copy_from_slice(&self.l_col_ptr[..self.n]);
        let mut d_max: f64 = 0.0;
        let mut d_min = (f64::INFINITY, 0);
        let mut diag_max = 0_f64;
        for (k, &dest) in self.order.iter().enumerate() {
            let mut d = 0.0;
            let mut tail = 0.0;
            for p in self.a_col_ptr[k]..self.a_col_ptr[k + 1] {
                let row = self.a_row_idx[p];
                let v = values[if self.sources.is_empty() {
                    p
                } else {
                    self.sources[p]
                }];
                if row == k {
                    let (sum, low) = two_sum(d, v);
                    d = sum;
                    tail += low;
                } else if row < k {
                    ws.y[self.order[row] as usize] += v;
                }
            }
            diag_max = diag_max.max(d);
            for s in self.l_row_ptr[k]..self.l_row_ptr[k + 1] {
                let i = self.l_col_idx[s] as usize;
                let yi = std::mem::take(&mut ws.y[i]);
                let slot = ws.next[i];
                for p in self.l_col_ptr[i]..slot {
                    let r = self.l_row_idx[p] as usize;
                    ws.y[r] -= ws.col_val[p] * yi;
                }
                // Keep D itself until the last column. A rounded reciprocal
                // would inject another error before the pivot subtraction.
                let di = ws.d_inv[i];
                let l_ki = yi / di;
                if COMPENSATE {
                    // For l = fl(y / D), r = y - l D, y²/D = l y + l r
                    // up to r²/D. Retain the division remainder as well as
                    // the TwoProd and TwoSum errors in d - l y.
                    let remainder = (-l_ki).mul_add(di, yi) - l_ki * ws.d_lo[i];
                    subtract_product(&mut d, &mut tail, l_ki, yi);
                    tail -= l_ki * remainder;
                } else {
                    d -= l_ki * yi;
                }
                debug_assert_eq!(self.l_row_idx[slot], dest);
                ws.col_val[slot] = l_ki;
                ws.l_val[s] = l_ki;
                ws.next[i] = slot + 1;
            }
            let (d, low) = two_sum(d, tail);
            if !d.is_finite() {
                return Err(FactorError::NonFinite { col: k });
            }
            if d < d_min.0 {
                d_min = (d, k);
            }
            // Recompute the predecessors too. Their low parts feed the
            // cancelling pivot. There is at most one replay per factor.
            if !COMPENSATE && d_min.0 < diag_max * COMPENSATE_BELOW {
                return self.factor::<true>(values, ws);
            }
            // Check the spread in either order, including a tiny first pivot.
            d_max = d_max.max(d);
            if d <= 0.0 || d_min.0 < PIVOT_TOL * d_max {
                return Err(FactorError::SingularPivot {
                    col: d_min.1,
                    pivot: d_min.0,
                });
            }
            ws.d_inv[dest as usize] = d;
            if COMPENSATE {
                ws.d_lo[dest as usize] = low;
            }
        }
        for (col, d) in ws.d_inv.iter_mut().enumerate() {
            *d = d.recip();
            if !d.is_finite() {
                return Err(FactorError::NonFinite { col });
            }
        }
        Ok(())
    }

    /// Solve `A x = rhs` in place using the stored factorisation.
    pub fn apply_into(&self, ws: &LdlWorkspace, rhs: &mut [f64]) -> Result<(), FactorError> {
        if rhs.len() != self.n {
            return Err(FactorError::DimMismatch);
        }
        if !ws.factored || ws.d_inv.len() != self.n || ws.l_val.len() != self.factor_nnz() {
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
        solve_rhs(self, &ws.l_val, &ws.d_inv, &mut ws.rhs4);
        Ok(())
    }

    /// Solve `A x_i = rhs_i` for every RHS. Produces bit-identical output
    /// to independent `apply_into` calls (same op order, same associativity).
    pub fn apply_multi(
        &self,
        ws: &LdlWorkspace,
        rhss: &mut [&mut [f64]],
    ) -> Result<(), FactorError> {
        if !ws.factored || ws.d_inv.len() != self.n || ws.l_val.len() != self.factor_nnz() {
            return Err(FactorError::SymbolicMismatch);
        }
        for r in rhss.iter() {
            if r.len() != self.n {
                return Err(FactorError::DimMismatch);
            }
        }
        for r in rhss {
            solve_single(self, &ws.l_val, &ws.d_inv, r);
        }
        Ok(())
    }
}

#[inline]
fn solve_single(plan: &Plan, l_val: &[f64], d_inv: &[f64], rhs: &mut [f64]) {
    solve_rhs(plan, l_val, d_inv, rhs.as_chunks_mut::<1>().0);
}

// Map both ends of each edge at plan construction. Only the traversal
// order is permuted, so forward/backward substitution can work in place.
#[inline]
fn solve_rhs<const LANES: usize>(
    plan: &Plan,
    l_val: &[f64],
    d_inv: &[f64],
    rhs: &mut [[f64; LANES]],
) {
    if plan.ladder {
        // The only dependency is the adjacent row. Carry it in a register
        // and fold the diagonal scale into backward substitution.
        let mut prev = rhs[0];
        for (row, &l) in rhs[1..].iter_mut().zip(l_val) {
            for lane in 0..LANES {
                prev[lane] = row[lane] - l * prev[lane];
            }
            *row = prev;
        }
        let last = plan.n - 1;
        for x in &mut prev {
            *x *= d_inv[last];
        }
        rhs[last] = prev;
        for i in (0..last).rev() {
            for lane in 0..LANES {
                prev[lane] = rhs[i][lane] * d_inv[i] - l_val[i] * prev[lane];
            }
            rhs[i] = prev;
        }
        return;
    }
    let rows = plan.order.iter().zip(plan.l_row_ptr.windows(2));
    // Gather L y = b. A hub can accumulate thousands of small currents
    // into a large RHS. Keep the sum's low part on these long rows.
    for (&i, ptr) in rows.clone() {
        let mut xi = rhs[i as usize];
        let mut tail = [0.; LANES];
        let long = ptr[1] - ptr[0] > 256;
        for p in ptr[0]..ptr[1] {
            let l = l_val[p];
            let row = rhs[plan.l_col_idx[p] as usize];
            for lane in 0..LANES {
                if long {
                    let (sum, low) = two_sum(xi[lane], -l * row[lane]);
                    tail[lane] += low;
                    xi[lane] = sum;
                } else {
                    xi[lane] -= l * row[lane];
                }
            }
        }
        if long {
            for lane in 0..LANES {
                xi[lane] += tail[lane];
            }
        }
        rhs[i as usize] = xi;
    }
    // Scale in caller order, then scatter Lᵀ x = D⁻¹ y in reverse.
    for (row, &d) in rhs.iter_mut().zip(d_inv) {
        for x in row {
            *x *= d;
        }
    }
    for (&i, ptr) in rows.rev() {
        let xi = rhs[i as usize];
        for p in ptr[0]..ptr[1] {
            let l = l_val[p];
            let row = &mut rhs[plan.l_col_idx[p] as usize];
            for lane in 0..LANES {
                row[lane] -= l * xi[lane];
            }
        }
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
        self.plan.factor_nnz()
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linear::Matrix;

    // Unit branches and a short feed to a grounded terminal. At a flat
    // voltage v the only injected currents are the shunts times v.
    fn rc(n: usize, shunt: f64, ground: f64) -> (Matrix, Vec<f64>) {
        let mut a = Matrix::new(n);
        let mut b = vec![shunt; n];
        for i in 1..n {
            let (j, g) = if ground == 0. {
                (i - 1, 1.)
            } else {
                (0, if i == 1 { 1_048_576. } else { 1. })
            };
            a.add(j, j, g);
            a.add(i, i, g);
            a.add(j, i, -g);
            a.add(i, j, -g);
        }
        a.add(1, 1, ground);
        b[1] += ground;
        for i in 0..n {
            a.add(i, i, shunt);
        }
        (a, b)
    }

    fn symmetric_csc(a: &Matrix) -> (Arc<Plan>, Vec<f64>) {
        let mut ptr = vec![0];
        let mut rows = Vec::new();
        let mut values = Vec::new();
        for j in 0..a.dim() {
            for &(i, v) in a.row(j) {
                rows.push(i);
                values.push(v);
            }
            ptr.push(values.len());
        }
        (Plan::build_interior(a.dim(), &ptr, &rows).unwrap(), values)
    }

    #[test]
    fn flat_rc_stars_and_ladder_pass_without_refinement() {
        const N: usize = 6132;
        for ground in [0., 1., 1_048_576.] {
            for shunt in [1e-6, 1e-7, 1e-8, 1e-9, 1e-10] {
                let (a, current) = rc(N, shunt, ground);
                let (plan, values) = symmetric_csc(&a);
                let mut ws = LdlWorkspace::new(&plan);
                plan.factor_into(&values, &mut ws).unwrap();
                if ground != 0. {
                    // Independent GTH reference using the *stored* diagonal
                    // excesses, including rounding from adding the shunts.
                    let feed = -a.get(0, 1);
                    let leaves = (N - 2) as f64;
                    let hub = a.get(0, 0) - (feed + leaves);
                    let terminal = (a.get(1, 1) - feed) * (feed / a.get(1, 1));
                    let leaf = (a.get(2, 2) - 1.) / a.get(2, 2);
                    let pivot = hub + terminal + leaves * leaf;
                    assert!((pivot * ws.d_inv[0] - 1.).abs() <= 4. * f64::EPSILON);
                }
                for v in [0.4433, 1., -1.8] {
                    let b: Vec<_> = current.iter().map(|&i| i * v).collect();
                    let mut x = b.clone();
                    plan.apply_into(&ws, &mut x).unwrap();
                    let eta = a.backward_error(&x, &b);
                    assert!(eta <= 8. * f64::EPSILON, "{ground} {shunt:e} {v} {eta:e}");
                }
            }
        }
    }

    #[test]
    fn packed_factor_and_solutions_match_at_every_worker_count() {
        let (a, b) = rc(6132, 1e-9, 1.);
        let (plan, values) = symmetric_csc(&a);
        let trace = || {
            let mut ws = LdlWorkspace::new(&plan);
            plan.factor_into(&values, &mut ws).unwrap();
            let mut packed = Vec::new();
            ws.pack(&mut packed);
            let mut bits: Vec<_> = packed.iter().map(|v| v.to_bits()).collect();
            for (row, &v) in ws.rhs4_mut().iter_mut().zip(&b) {
                *row = [v, -v, v * 0.4433, 0.];
            }
            let input = ws.rhs4_mut().to_vec();
            plan.apply_multi4(&mut ws).unwrap();
            for lane in 0..4 {
                let mut x: Vec<_> = input.iter().map(|row| row[lane]).collect();
                plan.solve_packed(&packed, &mut x);
                for (v, row) in x.into_iter().zip(ws.rhs4_mut()) {
                    assert_eq!(v.to_bits(), row[lane].to_bits());
                    bits.push(v.to_bits());
                }
            }
            bits
        };
        let expected = trace();
        for workers in [1, 4, 8, 20] {
            std::thread::scope(|scope| {
                let tasks: Vec<_> = (0..workers).map(|_| scope.spawn(trace)).collect();
                for task in tasks {
                    assert_eq!(task.join().unwrap(), expected);
                }
            });
        }
    }

    #[test]
    fn positive_coupling_retains_division_remainder_and_rejects_bad_pivots() {
        let plan = Plan::build_interior(2, &[0, 1, 3], &[0, 0, 1]).unwrap();
        let mut ws = LdlWorkspace::new(&plan);
        let d: f64 = 1. / 3. + 1e-9;
        let good = [3., 1., d];
        // The FMA computes the small determinant without rounding 1/3 first.
        let pivot = d.mul_add(3., -1.) / 3.;
        for bad in [
            [1., 1., 1.],
            [1., 2., 1.],
            [1., 1., 1. + f64::EPSILON],
            [1e-16, 0., 1.],
            [1., 0., 1e-16],
            [1., f64::NAN, 1.],
            [1., f64::INFINITY, 1.],
            [f64::from_bits(1), 0., f64::from_bits(1)],
        ] {
            plan.factor_into(&good, &mut ws).unwrap();
            assert!((pivot * ws.d_inv[1] - 1.).abs() <= 2. * f64::EPSILON);
            let mut x = [1., -1.];
            plan.apply_into(&ws, &mut x).unwrap();
            assert!((x[0] * pivot - (1. + d) / 3.).abs() < 4. * f64::EPSILON);
            assert!(plan.factor_into(&bad, &mut ws).is_err());
            assert!(!ws.is_factored());
            assert!(plan.apply_into(&ws, &mut x).is_err());
        }
    }
}
