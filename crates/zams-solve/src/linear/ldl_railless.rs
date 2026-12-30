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
// Replay when a pivot loses over 16 bits to cancellation against its
// own diagonal. Independent scaling of unrelated nodes is harmless.
const COMPENSATE_BELOW: f64 = 1. / 65_536.;
const LONG_ROW: usize = 256;

// Parallel column solves share an immutable workspace. Bound each call's
// private bitset to 16 KiB and use the dense kernel outside that range.
const REACH_WORDS: usize = 2048;

#[derive(Debug)]
struct EliminationTree {
    // Caller index -> elimination row. Parents are in elimination order.
    row: Vec<u32>,
    parent: Vec<u32>,
}

/// Immutable symbolic analysis of the input CSC and the reaches of L.
/// Offsets are usize even when the number of entries exceeds u32::MAX.
#[derive(Debug)]
pub struct Plan {
    n: usize,
    // Keep the original CSC boundaries, including the unused lower triangle.
    input_col_ptr: Vec<usize>,
    pattern: Pattern,
    // From elimination order to caller order.
    order: Vec<u32>,
    tree: Option<EliminationTree>,
    ladder: bool,
    // L rows in elimination order, with column indices in caller order.
    l_row_ptr: Vec<usize>,
    l_col_idx: Vec<u32>,
}

// If each column of L has at most one entry, it never updates another
// off-diagonal. Read each edge directly in reach order for these forests.
#[derive(Debug)]
enum Pattern {
    Forest {
        diag: Vec<usize>,
        edge: Vec<usize>,
        hubs: Vec<usize>,
    },
    Sparse {
        a: CscPattern,
        sources: Vec<usize>,
        // One column prefix per L entry in elimination order. Its end
        // is the slot for the multiplier produced by that elimination.
        updates: Vec<std::ops::Range<usize>>,
        row_idx: Vec<u32>,
    },
}

impl Pattern {
    fn forest(a: &CscPattern, sources: &[usize], row_ptr: &[usize], reach: &[u32]) -> Option<Self> {
        let mut diag = Vec::with_capacity(a.n);
        let mut edge = Vec::with_capacity(reach.len());
        let mut hubs = Vec::new();
        for k in 0..a.n {
            let mut diagonal = None;
            // Each path in a forest's reach contains just one predecessor.
            // Match the reversed upper triangle, falling back on duplicates.
            for p in (a.col_ptr[k]..a.col_ptr[k + 1]).rev() {
                let i = a.row_idx[p];
                let source = if sources.is_empty() { p } else { sources[p] };
                if i == k {
                    if diagonal.replace(source).is_some() {
                        return None;
                    }
                } else if i < k {
                    if edge.len() == row_ptr[k + 1] || reach[edge.len()] as usize != i {
                        return None;
                    }
                    edge.push(source);
                }
            }
            if edge.len() != row_ptr[k + 1] {
                return None;
            }
            diag.push(diagonal?);
            if row_ptr[k + 1] - row_ptr[k] > LONG_ROW {
                hubs.push(k);
            }
        }
        Some(Self::Forest { diag, edge, hubs })
    }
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

        let input_col_ptr = col_ptr.to_vec();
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
        // A complete ladder has exactly one predecessor per noninitial
        // row. Validate those slots before allocating the general tree.
        if tridiagonal && n > 1 {
            let l_col_idx: Vec<_> = (0..n as u32 - 1).collect();
            let l_row_ptr: Vec<_> = std::iter::once(0).chain(0..n).collect();
            if let Some(pattern) = Pattern::forest(&a, &[], &l_row_ptr, &l_col_idx) {
                return Ok(Arc::new(Plan {
                    n,
                    input_col_ptr,
                    ladder: true,
                    tree: None,
                    pattern,
                    order,
                    l_col_idx,
                    l_row_ptr,
                }));
            }
        }
        let mut inverse: Vec<_> = (0..n).collect();
        if !tridiagonal {
            let perm = ordering::amd(&a, &inverse);
            for (k, &j) in perm.iter().enumerate() {
                order[k] = j as u32;
                inverse[j] = k;
            }
            // Only the original upper triangle is authoritative. An edge
            // may cross the diagonal under symmetric permutation.
            // Count into column starts, then advance each to its end.
            // Sorting within a column retains source-slot order on ties.
            a.col_ptr.fill(0);
            for j in 0..n {
                for &i in &row_idx[col_ptr[j]..col_ptr[j + 1]] {
                    if i <= j {
                        a.col_ptr[inverse[i].max(inverse[j]) + 1] += 1;
                    }
                }
            }
            let mut count = 0;
            for k in &mut a.col_ptr[1..] {
                let size = std::mem::replace(k, count);
                count += size;
            }
            sources.resize(count, 0);
            for j in 0..n {
                for p in col_ptr[j]..col_ptr[j + 1] {
                    if row_idx[p] <= j {
                        let (r, c) = (inverse[row_idx[p]], inverse[j]);
                        let slot = &mut a.col_ptr[r.max(c) + 1];
                        a.row_idx[p] = r.min(c);
                        sources[*slot] = p;
                        *slot += 1;
                    }
                }
            }
            for bounds in a.col_ptr.windows(2) {
                sources[bounds[0]..bounds[1]].sort_unstable_by_key(|&p| (a.row_idx[p], p));
            }
            a.row_idx = sources.iter().map(|&p| a.row_idx[p]).collect();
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
        let mut flag = ancestor;
        flag.fill(UNMARKED);
        let mut l_row_ptr = vec![0; n + 1];
        let mut l_col_idx = Vec::with_capacity(row_idx.len());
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
                    l_col_idx.push(i as u32);
                    l_col_ptr[i + 1] += 1;
                    i = parent[i];
                }
                l_col_idx[path..].reverse();
            }
            l_col_idx[l_row_ptr[k]..].reverse();
            l_row_ptr[k + 1] = l_col_idx.len();
        }

        let forest = if l_col_ptr.iter().all(|&count| count <= 1) {
            Pattern::forest(&a, &sources, &l_row_ptr, &l_col_idx)
        } else {
            None
        };
        let ladder = tridiagonal && n > 1 && l_col_idx.len() == n - 1;
        // Preserve the tree before the symbolic scatter reuses both arrays.
        // n is the sentinel for a root, outside the range of row indices.
        let tree = (!ladder && !l_col_idx.is_empty() && (256..=64 * REACH_WORDS).contains(&n))
            .then(|| EliminationTree {
                row: inverse.iter().map(|&k| k as u32).collect(),
                parent: parent.iter().map(|&p| p.min(n) as u32).collect(),
            });
        let pattern = forest.unwrap_or_else(|| {
            for j in 0..n {
                l_col_ptr[j + 1] += l_col_ptr[j];
            }
            let mut row_idx = vec![0; l_col_idx.len()];
            let mut updates = Vec::with_capacity(l_col_idx.len());
            let mut next = parent;
            next.copy_from_slice(&l_col_ptr[..n]);
            for k in 0..n {
                for &i in &l_col_idx[l_row_ptr[k]..l_row_ptr[k + 1]] {
                    let slot = &mut next[i as usize];
                    updates.push(l_col_ptr[i as usize]..*slot);
                    row_idx[*slot] = order[k];
                    *slot += 1;
                }
            }
            Pattern::Sparse {
                a,
                sources,
                updates,
                row_idx,
            }
        });

        // The solve traverses rows in elimination order but reads and
        // writes its right-hand side directly in caller coordinates.
        for i in &mut l_col_idx {
            *i = order[*i as usize];
        }
        Ok(Arc::new(Plan {
            n,
            input_col_ptr,
            ladder,
            tree,
            pattern,
            order,
            l_col_idx,
            l_row_ptr,
        }))
    }

    // Bind only for a full symmetric interior. Its CSC slots are also
    // the CSR slots used for grounding, before any AMD permutation.
    pub(crate) fn grounding_slots(&self, row_idx: &[usize]) -> GroundingSlots {
        let diagonal = self
            .input_col_ptr
            .windows(2)
            .enumerate()
            .map(|(i, w)| {
                (w[0]..w[1])
                    .find(|&p| row_idx[p] == i)
                    .unwrap_or(usize::MAX)
            })
            .collect();
        GroundingSlots { diagonal }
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
        self.input_col_ptr[self.n]
    }
}

pub(crate) struct GroundingSlots {
    diagonal: Box<[usize]>,
}

impl GroundingSlots {
    // Match Matrix::get for a missing diagonal, including its zero sign.
    pub(crate) fn diagonal(&self, values: &[f64], i: usize) -> f64 {
        values.get(self.diagonal[i]).copied().unwrap_or(0.)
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
    // High and low pivot parts for the compensated kernel only.
    d_parts: Vec<(f64, f64)>,
    y: Vec<f64>,
    rhs4: Vec<[f64; 4]>,
    // Temporary column view for the up-looking updates.
    col_val: Vec<f64>,
    factored: bool,
    sparse_ok: bool,
}

impl LdlWorkspace {
    pub(crate) fn pack(&self, arena: &mut Vec<f64>) {
        debug_assert!(self.factored);
        arena.extend_from_slice(&self.l_val);
        arena.extend_from_slice(&self.d_inv);
    }

    pub fn new(plan: &Plan) -> Self {
        let (cols, slots) = plan.scatter_sizes();
        Self {
            l_val: vec![0.0; plan.factor_nnz()],
            d_inv: vec![0.0; plan.n],
            d_parts: vec![(0., 0.); plan.n],
            y: vec![0.0; cols],
            rhs4: vec![[0.; 4]; plan.n],
            col_val: vec![0.; slots],
            factored: false,
            sparse_ok: false,
        }
    }

    #[inline]
    fn eliminate<const COMPENSATE: bool>(
        &self,
        i: usize,
        y: f64,
        d: &mut f64,
        tail: &mut f64,
        long: bool,
    ) -> f64 {
        let l = y * self.d_inv[i];
        if COMPENSATE {
            // For a rounded multiplier l, y²/D = l y + l (y - l D)
            // up to (y - l D)²/D. Include the low part of D as well.
            let (hi, lo) = self.d_parts[i];
            let remainder = (-l).mul_add(hi, y) - l * lo;
            subtract_product(d, tail, l, y);
            *tail -= l * remainder;
        } else if long {
            let (sum, low) = two_sum(*d, -l * y);
            *d = sum;
            *tail += low;
        } else {
            *d -= l * y;
        }
        l
    }

    #[inline]
    fn accept_pivot<const COMPENSATE: bool>(
        &mut self,
        col: usize,
        d: f64,
        low: f64,
        d_max: &mut f64,
    ) -> Result<f64, FactorError> {
        if !d.is_finite() {
            return Err(FactorError::NonFinite { col });
        }
        // Only compare with previously accepted pivots. A tiny stub
        // eliminated before a strong metal connection is valid.
        if d <= 0.0 || d < PIVOT_TOL * *d_max {
            return Err(FactorError::SingularPivot { col, pivot: d });
        }
        if d > *d_max {
            *d_max = d;
        }
        let inv_d = 1. / d;
        if !inv_d.is_finite() {
            return Err(FactorError::NonFinite { col });
        }
        self.d_inv[col] = inv_d;
        if COMPENSATE {
            self.d_parts[col] = (d, low);
        }
        Ok(inv_d)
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
    fn scatter_sizes(&self) -> (usize, usize) {
        match self.pattern {
            Pattern::Forest { .. } => (0, 0),
            Pattern::Sparse { .. } => (self.n, self.factor_nnz()),
        }
    }

    pub(crate) fn solve_packed(&self, packed: &[f64], rhs: &mut [f64]) {
        let (l, d) = packed.split_at(self.factor_nnz());
        // Packed factors carry no cached finiteness check.
        solve_rhs(self, l, d, rhs.as_chunks_mut::<1>().0, false);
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
        if values.len() != self.expected_values() {
            return Err(FactorError::DimMismatch);
        }
        let (cols, slots) = self.scatter_sizes();
        if ws.l_val.len() != self.factor_nnz()
            || ws.d_inv.len() != self.n
            || ws.d_parts.len() != self.n
            || ws.y.len() != cols
            || ws.col_val.len() != slots
        {
            return Err(FactorError::SymbolicMismatch);
        }

        if !all_finite(values) {
            let p = values.iter().position(|v| !v.is_finite()).unwrap();
            let col = self.input_col_ptr.partition_point(|&start| start <= p) - 1;
            return Err(FactorError::NonFinite { col });
        }
        // A wide hub can lose many small branches against a strong feed
        // even when its final pivot is large. Check only its own edges
        // and start compensated in that case to avoid a second traversal.
        let sensitive_hub = match &self.pattern {
            Pattern::Forest { diag, edge, hubs } => hubs.iter().any(|&k| {
                let limit = values[diag[k]] * COMPENSATE_BELOW;
                edge[self.l_row_ptr[k]..self.l_row_ptr[k + 1]]
                    .iter()
                    .any(|&p| values[p] != 0. && values[p].abs() < limit)
            }),
            Pattern::Sparse { .. } => false,
        };
        if sensitive_hub {
            self.factor::<true>(values, ws)?;
        } else {
            self.factor::<false>(values, ws)?;
        }
        // Check the final factors once per refactor, never per column.
        ws.sparse_ok = self.tree.is_some() && can_skip_zeros(&ws.l_val, &ws.d_inv);
        ws.factored = true;
        Ok(())
    }

    // A passive hub can lose almost its entire diagonal to its branches.
    // GTH form: remove each conductance g and add back g (D - g) / D.
    // Sum the hub and branch excesses separately, requiring both to be
    // nonnegative. Other SPD rows use the general compensated update.
    fn passive_hub(
        &self,
        ws: &mut LdlWorkspace,
        row: std::ops::Range<usize>,
        diag: f64,
        edge: &[usize],
        values: &[f64],
    ) -> Option<(f64, f64)> {
        let (mut slack, mut slack_lo) = (diag, 0.);
        let (mut branches, mut branches_lo) = (0., 0.);
        for s in row {
            let i = self.l_col_idx[s] as usize;
            let g = -values[edge[s]];
            let (hi, lo) = ws.d_parts[i];
            let excess = (hi - g) + lo;
            let ratio = g * ws.d_inv[i];
            if ratio < f64::MIN_POSITIVE || excess < 0. {
                return None;
            }
            ws.l_val[s] = -ratio;
            let (next, low) = two_sum(slack, -g);
            slack = next;
            slack_lo += low;
            let (next, low) = two_sum(branches, ratio * excess);
            branches = next;
            branches_lo += low;
        }
        if slack + slack_lo < 0. {
            return None;
        }
        let (d, low) = two_sum(slack, branches);
        Some(two_sum(d, low + (slack_lo + branches_lo)))
    }

    fn factor<const COMPENSATE: bool>(
        &self,
        values: &[f64],
        ws: &mut LdlWorkspace,
    ) -> Result<(), FactorError> {
        if let Pattern::Sparse { .. } = &self.pattern {
            ws.y.fill(0.);
        }
        let mut d_max: f64 = 0.0;
        let mut previous_inv = 0.;
        for (k, &dest) in self.order.iter().enumerate() {
            let col = dest as usize;
            let row = self.l_row_ptr[k]..self.l_row_ptr[k + 1];
            let long = row.len() > LONG_ROW;
            let mut d = 0.;
            let mut tail = 0.;
            let diag;
            match &self.pattern {
                Pattern::Forest {
                    diag: pos, edge, ..
                } => {
                    diag = values[pos[k]];
                    if row.is_empty() {
                        previous_inv = ws.accept_pivot::<COMPENSATE>(col, diag, 0., &mut d_max)?;
                        continue;
                    }
                    if COMPENSATE && long {
                        if let Some((hi, lo)) =
                            self.passive_hub(ws, row.clone(), diag, edge, values)
                        {
                            ws.accept_pivot::<true>(col, hi, lo, &mut d_max)?;
                            continue;
                        }
                    }
                    d = diag;
                    if !COMPENSATE && self.ladder {
                        // Carry the single dependency in a register.
                        let y = values[edge[k - 1]];
                        let l = y * previous_inv;
                        ws.l_val[k - 1] = l;
                        d -= l * y;
                    } else {
                        for s in row {
                            let i = self.l_col_idx[s] as usize;
                            ws.l_val[s] = ws.eliminate::<COMPENSATE>(
                                i,
                                values[edge[s]],
                                &mut d,
                                &mut tail,
                                false,
                            );
                        }
                    }
                }
                Pattern::Sparse {
                    a,
                    sources,
                    updates,
                    row_idx,
                } => {
                    for p in a.col_ptr[k]..a.col_ptr[k + 1] {
                        let i = a.row_idx[p];
                        let v = values[if sources.is_empty() { p } else { sources[p] }];
                        if i == k {
                            let (sum, low) = two_sum(d, v);
                            d = sum;
                            tail += low;
                        } else if i < k {
                            ws.y[self.order[i] as usize] += v;
                        }
                    }
                    diag = d;
                    for s in row {
                        let i = self.l_col_idx[s] as usize;
                        let yi = std::mem::take(&mut ws.y[i]);
                        // Replay the same prefix on every refactor and
                        // compensated retry, without mutable column cursors.
                        let start = updates[s].start;
                        let slot = updates[s].end;
                        let mut idx = &row_idx[start..slot];
                        let mut vals = &ws.col_val[start..slot];
                        while let Some((r, rest)) = idx.split_first_chunk::<8>() {
                            let (v, tail_vals) = vals.split_first_chunk::<8>().unwrap();
                            for lane in 0..8 {
                                ws.y[r[lane] as usize] -= v[lane] * yi;
                            }
                            idx = rest;
                            vals = tail_vals;
                        }
                        for (&r, &v) in idx.iter().zip(vals) {
                            ws.y[r as usize] -= v * yi;
                        }
                        let l = ws.eliminate::<COMPENSATE>(i, yi, &mut d, &mut tail, long);
                        debug_assert_eq!(row_idx[slot] as usize, col);
                        ws.col_val[slot] = l;
                        ws.l_val[s] = l;
                    }
                    if !COMPENSATE {
                        d += tail;
                    }
                }
            }
            let (d, low) = if COMPENSATE {
                two_sum(d, tail)
            } else {
                (d, 0.)
            };
            // Recompute the predecessors too. Their low parts feed the
            // cancelling pivot. There is at most one replay per factor.
            if !COMPENSATE && d < diag * COMPENSATE_BELOW && d.is_finite() {
                return self.factor::<true>(values, ws);
            }
            previous_inv = ws.accept_pivot::<COMPENSATE>(col, d, low, &mut d_max)?;
        }
        Ok(())
    }

    // Reject a bad RHS before touching any lane, including in a batch.
    fn check_rhs(rhs: &[f64], lanes: usize) -> Result<(), FactorError> {
        if !all_finite(rhs) {
            let index = rhs.iter().position(|v| !v.is_finite()).unwrap();
            return Err(FactorError::NonFinite { col: index / lanes });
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
        Self::check_rhs(rhs, 1)?;
        solve_single(self, ws, rhs);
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
        Self::check_rhs(ws.rhs4.as_flattened(), 4)?;
        solve_rhs(self, &ws.l_val, &ws.d_inv, &mut ws.rhs4, ws.sparse_ok);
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
            Self::check_rhs(r, 1)?;
        }
        for r in rhss {
            solve_single(self, ws, r);
        }
        Ok(())
    }
}

#[inline]
fn solve_single(plan: &Plan, ws: &LdlWorkspace, rhs: &mut [f64]) {
    solve_rhs(
        plan,
        &ws.l_val,
        &ws.d_inv,
        rhs.as_chunks_mut::<1>().0,
        ws.sparse_ok,
    );
}

#[inline]
fn scale<const LANES: usize>(rhs: &mut [[f64; LANES]], d_inv: &[f64]) {
    for (row, &d) in rhs.iter_mut().zip(d_inv) {
        for x in row {
            *x *= d;
        }
    }
}

fn can_skip_zeros(l_val: &[f64], d_inv: &[f64]) -> bool {
    all_finite(l_val) && d_inv.iter().all(|&d| d.is_finite() && d > 0.)
}

// Both forward paths gather the full row in its original order, including
// zero terms. A hub can accumulate thousands of small currents into a large
// RHS, so keep the sum's low part on long rows.
#[inline(always)]
fn gather<const LANES: usize>(
    plan: &Plan,
    l_val: &[f64],
    rhs: &mut [[f64; LANES]],
    i: u32,
    ptr: &[usize],
) {
    let mut xi = rhs[i as usize];
    let mut tail = [0.; LANES];
    let long = ptr[1] - ptr[0] > LONG_ROW;
    let range = ptr[0]..ptr[1];
    for (&j, &l) in plan.l_col_idx[range.clone()].iter().zip(&l_val[range]) {
        let row = rhs[j as usize];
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

impl EliminationTree {
    // For L[i,k] below the diagonal, i is an ancestor of k. Walk each
    // seed to the first marked ancestor, taking the union across RHS lanes.
    // Leave the RHS intact until we know the entire reach.
    fn mark<const LANES: usize>(&self, rhs: &[[f64; LANES]], bits: &mut [u64]) -> bool {
        let n = rhs.len();
        // Avoid walking deep paths on dense columns. Sample up to 16
        // rows for cost only. A sparse candidate still checks every bit.
        let sample = rhs.iter().step_by(n.div_ceil(16));
        if sample
            .filter(|r| r.iter().any(|v| v.to_bits() != 0))
            .count()
            >= 8
        {
            return false;
        }
        // Prefer a sequential traversal once the union exceeds a quarter
        // of the block, even when it came from just one nonzero entry.
        let mut budget = n / 4;
        for (i, row) in rhs.iter().enumerate() {
            if row.iter().all(|x| x.to_bits() == 0) {
                continue;
            }
            if row
                .iter()
                .any(|x| !x.is_finite() || x.to_bits() == (-0.0f64).to_bits())
            {
                return false;
            }
            let mut k = self.row[i] as usize;
            while k < n {
                let word = &mut bits[k / 64];
                let bit = 1u64 << (k % 64);
                if *word & bit != 0 {
                    break;
                }
                if budget == 0 {
                    return false;
                }
                budget -= 1;
                *word |= bit;
                k = self.parent[k] as usize;
            }
        }
        true
    }
}

fn reached(bits: &[u64]) -> impl Iterator<Item = usize> + '_ {
    bits.iter().enumerate().flat_map(|(word, &mask)| {
        let mut rest = mask;
        std::iter::from_fn(move || {
            if rest == 0 {
                return None;
            }
            let k = word * 64 + rest.trailing_zeros() as usize;
            rest &= rest - 1;
            Some(k)
        })
    })
}

// Keep the reach bitset out of the dense solve stack frame.
#[inline(never)]
fn sparse_forward<const LANES: usize>(
    plan: &Plan,
    tree: &EliminationTree,
    l_val: &[f64],
    d_inv: &[f64],
    rhs: &mut [[f64; LANES]],
) -> bool {
    let mut storage = [0; REACH_WORDS];
    let bits = &mut storage[..plan.n.div_ceil(64)];
    if !tree.mark(rhs, bits) {
        return false;
    }
    // Visit ascending elimination rows. Each omitted gather starts at +0
    // and sees only finite multiples of +0. Positive D preserves that sign.
    for k in reached(bits) {
        gather(plan, l_val, rhs, plan.order[k], &plan.l_row_ptr[k..k + 2]);
    }
    // Defer all scaling until no gather can read an unscaled predecessor.
    for k in reached(bits) {
        let i = plan.order[k] as usize;
        for x in &mut rhs[i] {
            *x *= d_inv[i];
        }
    }
    true
}

#[inline]
fn forward<const LANES: usize>(
    plan: &Plan,
    l_val: &[f64],
    d_inv: &[f64],
    rhs: &mut [[f64; LANES]],
    sparse_ok: bool,
) {
    if sparse_ok
        && plan
            .tree
            .as_ref()
            .is_some_and(|tree| sparse_forward(plan, tree, l_val, d_inv, rhs))
    {
        return;
    }
    for (&i, ptr) in plan.order.iter().zip(plan.l_row_ptr.windows(2)) {
        gather(plan, l_val, rhs, i, ptr);
    }
    scale(rhs, d_inv);
}

// Map both ends of each edge at plan construction. Only the traversal
// order is permuted, so forward/backward substitution can work in place.
#[inline]
fn solve_rhs<const LANES: usize>(
    plan: &Plan,
    l_val: &[f64],
    d_inv: &[f64],
    rhs: &mut [[f64; LANES]],
    sparse_ok: bool,
) {
    if l_val.is_empty() {
        scale(rhs, d_inv);
        return;
    }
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
    forward(plan, l_val, d_inv, rhs, sparse_ok);
    // Lᵀ can reach descendants outside the forward set. Scatter in reverse.
    let rows = plan.order.iter().zip(plan.l_row_ptr.windows(2));
    for (&i, ptr) in rows.rev() {
        let xi = rhs[i as usize];
        let range = ptr[0]..ptr[1];
        for (&j, &l) in plan.l_col_idx[range.clone()].iter().zip(&l_val[range]) {
            let row = &mut rhs[j as usize];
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

    fn bits<const N: usize>(x: &[[f64; N]]) -> Vec<u64> {
        x.as_flattened().iter().map(|v| v.to_bits()).collect()
    }

    fn check_forward<const N: usize>(
        plan: &Plan,
        ws: &LdlWorkspace,
        input: &[[f64; N]],
        sparse: bool,
    ) {
        assert!(ws.sparse_ok);
        let mut mask = vec![0; plan.n.div_ceil(64)];
        assert_eq!(plan.tree.as_ref().unwrap().mark(input, &mut mask), sparse);
        if sparse {
            // Derive the structural closure independently from the L rows.
            let mut active: Vec<_> = input.iter().map(|r| r.iter().any(|&v| v != 0.)).collect();
            let mut expected = Vec::new();
            for (k, &i) in plan.order.iter().enumerate() {
                let row = &plan.l_col_idx[plan.l_row_ptr[k]..plan.l_row_ptr[k + 1]];
                let i = i as usize;
                if active[i] || row.iter().any(|&j| active[j as usize]) {
                    active[i] = true;
                    expected.push(k);
                }
            }
            assert_eq!(reached(&mask).collect::<Vec<_>>(), expected);
        }
        let mut dense = input.to_vec();
        let mut actual = input.to_vec();
        forward(plan, &ws.l_val, &ws.d_inv, &mut dense, false);
        forward(plan, &ws.l_val, &ws.d_inv, &mut actual, ws.sparse_ok);
        assert_eq!(bits(&actual), bits(&dense));
    }

    #[test]
    fn sparse_forward_matches_every_seed_and_random_four_lane_unions() {
        // Disconnected meshes, a partial bitset word, AMD fill, and both
        // signs of coupling. All seeds in a component share ancestors.
        const N: usize = 1025;
        let mut a = Matrix::new(N);
        let mut seed = 0x16_5eed_u64;
        let mut random = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for i in 0..N {
            a.add(i, i, 1e-4);
            for offset in [1, 4] {
                if i % 16 < offset {
                    continue;
                }
                let j = i - offset;
                let g = 2f64.powi((random() % 24) as i32 - 12);
                let off = if random() & 1 == 0 { g } else { -g };
                a.add(i, i, g);
                a.add(j, j, g);
                a.add(i, j, off);
                a.add(j, i, off);
            }
        }
        let (plan, values) = symmetric_csc(&a);
        assert!(matches!(plan.pattern, Pattern::Sparse { .. }));
        assert!(plan.order.windows(2).any(|p| p[0] > p[1]));
        let mut ws = LdlWorkspace::new(&plan);
        plan.factor_into(&values, &mut ws).unwrap();
        let mut b = vec![[0.]; N];
        check_forward(&plan, &ws, &b, true);
        for i in 0..N {
            b[i][0] = -1.;
            check_forward(&plan, &ws, &b, true);
            b[i][0] = 0.;
        }
        for _ in 0..64 {
            let mut rhs = vec![[0.; 4]; N];
            for slot in 0..12 {
                let i = random() as usize % N;
                rhs[i][slot % 4] = (random() as i64 as f64) * 1e-20;
            }
            check_forward(&plan, &ws, &rhs, true);
        }
        b[..N / 3].fill([1.]);
        check_forward(&plan, &ws, &b, false);
        b.fill([1.]);
        check_forward(&plan, &ws, &b, false);
    }

    #[test]
    fn stiff_sparse_hub_retains_low_terms_and_worker_bits() {
        let (a, _) = rc(4099, 1e-10, 1_048_576.);
        let (plan, values) = symmetric_csc(&a);
        let mut ws = LdlWorkspace::new(&plan);
        plan.factor_into(&values, &mut ws).unwrap();
        let hub = plan
            .l_row_ptr
            .windows(2)
            .position(|r| r[1] - r[0] > LONG_ROW)
            .unwrap();
        let leaves: Vec<_> = plan.l_col_idx[plan.l_row_ptr[hub]..plan.l_row_ptr[hub + 1]]
            .iter()
            .copied()
            .filter(|&j| j > 1)
            .collect();
        let mut packed = Vec::new();
        ws.pack(&mut packed);
        let mut inputs = Vec::new();
        for batch in leaves[..96].as_chunks::<12>().0 {
            let mut rhs = vec![[0.; 4]; plan.n];
            for (lane, triple) in batch.as_chunks::<3>().0.iter().enumerate() {
                // The middle term disappears without long-row compensation.
                for (&j, v) in triple.iter().zip([2f64.powi(54), 1., -2f64.powi(54)]) {
                    rhs[j as usize][lane] = v;
                }
            }
            check_forward(&plan, &ws, &rhs, true);
            ws.rhs4_mut().copy_from_slice(&rhs);
            plan.apply_multi4(&mut ws).unwrap();
            for lane in 0..4 {
                let col: Vec<_> = rhs.iter().map(|x| x[lane]).collect();
                let mut dense = col.clone();
                plan.solve_packed(&packed, &mut dense);
                assert_ne!(dense[plan.order[hub] as usize], 0.);
                for (row, v) in ws.rhs4.iter().zip(&dense) {
                    assert_eq!(row[lane].to_bits(), v.to_bits());
                }
                inputs.push((col, dense));
            }
        }
        let (plan, ws) = (&plan, &ws);
        for workers in [1, 4, 8] {
            std::thread::scope(|scope| {
                for chunk in inputs.chunks(inputs.len() / workers) {
                    scope.spawn(move || {
                        for (col, dense) in chunk {
                            let mut x = col.clone();
                            plan.apply_into(ws, &mut x).unwrap();
                            for (&v, &reference) in x.iter().zip(dense) {
                                assert_eq!(v.to_bits(), reference.to_bits());
                            }
                        }
                    });
                }
            });
        }
    }

    #[test]
    fn sparse_guards_preserve_signed_zero_and_nonfinite_behavior() {
        let (a, _) = rc(513, 1e-7, 1.);
        let (plan, values) = symmetric_csc(&a);
        let mut ws = LdlWorkspace::new(&plan);
        plan.factor_into(&values, &mut ws).unwrap();
        for v in [
            -0.,
            f64::from_bits(0x7ff8_0000_0000_1234),
            f64::INFINITY,
            f64::NEG_INFINITY,
        ] {
            let mut rhs = vec![[0.; 4]; plan.n];
            rhs[1][0] = 1.;
            rhs[512][3] = v;
            check_forward(&plan, &ws, &rhs, false);
            let mut scalar = vec![[0.]; plan.n];
            scalar[512][0] = v;
            check_forward(&plan, &ws, &scalar, false);
            ws.rhs4_mut().copy_from_slice(&rhs);
            if !v.is_finite() {
                // The checked API must still reject the entire batch before writing.
                assert_eq!(
                    plan.apply_multi4(&mut ws),
                    Err(FactorError::NonFinite { col: 512 })
                );
                assert_eq!(bits(&ws.rhs4), bits(&rhs));
            }
        }
        for d in [0., -0., -1., f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            assert!(!can_skip_zeros(&[1.], &[d]));
            if !d.is_finite() {
                assert!(!can_skip_zeros(&[d], &[1.]));
            }
        }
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
                    assert!(eta < 1e-15, "{ground} {shunt:e} {v} {eta:e}");
                }
            }
        }
    }

    #[test]
    fn packed_factor_and_solutions_match_at_every_worker_count() {
        let (a, b) = rc(6132, 1e-9, 1.);
        let (plan, values) = symmetric_csc(&a);
        check_packed_solutions(plan, values, b);
    }

    #[test]
    fn sparse_elimination_schedule_is_zero_ulp() {
        // Cross-links force fill and nonempty scatter prefixes. The small
        // shunt forces the cancelling final pivot to replay the schedule.
        let (mut a, b) = rc(137, 1e-9, 0.);
        for i in 11..a.dim() {
            a.add(i, i, 0.125);
            a.add(i - 11, i - 11, 0.125);
            a.add(i, i - 11, -0.125);
            a.add(i - 11, i, -0.125);
        }
        let (plan, values) = symmetric_csc(&a);
        let Pattern::Sparse { updates, .. } = &plan.pattern else {
            panic!("expected sparse updates");
        };
        assert_eq!(updates.len(), plan.factor_nnz());
        assert!(updates.iter().any(|prefix| prefix.len() >= 8));
        check_packed_solutions(plan, values, b);
    }

    fn check_packed_solutions(plan: Arc<Plan>, values: Vec<f64>, b: Vec<f64>) {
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
        plan.factor_into(&[1e-16, 0., 1.], &mut ws).unwrap();
    }

    #[test]
    fn pivot_spread_only_rejects_small_after_large() {
        let plan = Plan::build_interior(2, &[0, 1, 2], &[0, 1]).unwrap();
        let mut ws = LdlWorkspace::new(&plan);
        plan.factor_into(&[1e-16, 1.], &mut ws).unwrap();
        plan.factor_into(&[1., PIVOT_TOL], &mut ws).unwrap();
        assert_eq!(
            plan.factor_into(&[1., 1e-16], &mut ws),
            Err(FactorError::SingularPivot {
                col: 1,
                pivot: 1e-16
            })
        );
        assert!(!ws.is_factored());

        // A leaking stub precedes a grounded 1 kS metal ladder. Even with
        // the connection to the ladder, its pivot is below tol * D[1].
        let leak = 1e-11;
        let link = 1e-12;
        let metal = 1e3;
        let plan = Plan::build_interior(4, &[0, 1, 3, 5, 7], &[0, 0, 1, 1, 2, 2, 3]).unwrap();
        let values = [
            leak + link,
            -link,
            link + 2. * metal,
            -metal,
            2. * metal,
            -metal,
            metal,
        ];
        let mut ws = LdlWorkspace::new(&plan);
        plan.factor_into(&values, &mut ws).unwrap();
        let mut x = [leak, metal, 0., 0.];
        plan.apply_into(&ws, &mut x).unwrap();
        assert!(x.iter().all(|v| (v - 1.).abs() < 1e-14));
    }

    #[test]
    fn replay_depends_on_local_cancellation() {
        let plan = Plan::build_interior(3, &[0, 1, 3, 6], &[0, 0, 1, 0, 1, 2]).unwrap();
        let mut ws = LdlWorkspace::new(&plan);
        // Diagonal congruence stretches the pivots by 2^40 without
        // changing their ratios to the corresponding input diagonals.
        for s in [1., 1024.] {
            let a = [4. / (s * s), -1. / s, 4., -1., -s, 4. * s * s];
            plan.factor_into(&a, &mut ws).unwrap();
            assert_eq!(ws.d_parts, [(0., 0.); 3]);
        }
        let d: f64 = 1. / 3. + 1e-9;
        plan.factor_into(&[3., 1., d, 0., 0., 1.], &mut ws).unwrap();
        let pivot = d.mul_add(3., -1.) / 3.;
        assert!((pivot * ws.d_inv[1] - 1.).abs() <= 2. * f64::EPSILON);
    }

    #[test]
    fn duplicate_stamps_and_signed_branches_use_general_updates() {
        // Multiple stamps per edge or diagonal require a scatter and sum.
        let plan = Plan::build_interior(2, &[0, 3, 6], &[0, 0, 0, 0, 0, 1]).unwrap();
        let mut ws = LdlWorkspace::new(&plan);
        plan.factor_into(&[1e16, 1., -1e16, -0.5, -0.5, 2.], &mut ws)
            .unwrap();
        let mut x = [0., 1.];
        plan.apply_into(&ws, &mut x).unwrap();
        assert_eq!(x, [1., 1.]);

        // Reversing one leaf's sign preserves SPD but invalidates the
        // nonnegative conductance assumption partway through the hub.
        let (mut a, mut b) = rc(1024, 1e-9, 1.);
        a.add(0, 2, 2.);
        a.add(2, 0, 2.);
        b[2] = -b[2];
        let (plan, values) = symmetric_csc(&a);
        let mut ws = LdlWorkspace::new(&plan);
        plan.factor_into(&values, &mut ws).unwrap();
        let mut x = b.clone();
        plan.apply_into(&ws, &mut x).unwrap();
        assert!(a.backward_error(&x, &b) < 1e-15);
    }

    #[test]
    fn grounding_diagonals_keep_caller_slots_and_zero_signs() {
        let rows = [0, 1, 2, 0, 0, 2];
        let plan = Plan::build_interior(3, &[0, 3, 4, 6], &rows).unwrap();
        let slots = plan.grounding_slots(&rows);
        for d in [-0., 0.125, -1.] {
            let values = [d, 2., 3., 2., 3., -d];
            for (i, expected) in [d, 0., -d].into_iter().enumerate() {
                assert_eq!(slots.diagonal(&values, i).to_bits(), expected.to_bits());
            }
        }
    }

    #[test]
    fn factor_errors_use_caller_columns_even_for_unused_entries() {
        // AMD discards the sole lower entry, leaving an empty upper triangle.
        let empty = Plan::build_interior(3, &[0, 1, 1, 1], &[2]).unwrap();
        let mut ws = LdlWorkspace::new(&empty);
        assert_eq!(
            empty.factor_into(&[f64::NAN], &mut ws),
            Err(FactorError::NonFinite { col: 0 })
        );

        // The hub (column 0) moves behind the first leaf during elimination.
        let ptr = [0, 4, 6, 8, 10];
        let plan = Plan::build_interior(4, &ptr, &[0, 1, 2, 3, 0, 1, 0, 2, 0, 3]).unwrap();
        let mut ws = LdlWorkspace::new(&plan);
        let good = [4., -1., -1., -1., -1., 2., -1., 2., -1., 2.];
        for col in 0..4 {
            for p in ptr[col]..ptr[col + 1] {
                let mut bad = good;
                bad[p] = f64::INFINITY;
                assert_eq!(
                    plan.factor_into(&bad, &mut ws),
                    Err(FactorError::NonFinite { col })
                );
            }
        }
        let mut bad = good;
        bad[5] = -1.;
        assert_eq!(
            plan.factor_into(&bad, &mut ws),
            Err(FactorError::SingularPivot { col: 1, pivot: -1. })
        );
        bad[5] = f64::from_bits(1);
        assert_eq!(
            plan.factor_into(&bad, &mut ws),
            Err(FactorError::NonFinite { col: 1 })
        );
        bad = good;
        bad[4] = f64::MAX;
        assert_eq!(
            plan.factor_into(&bad, &mut ws),
            Err(FactorError::NonFinite { col: 0 })
        );
    }
}
