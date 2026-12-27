//! Matched upper block triangular form for real MNA stamps.
//!
//! The graph uses the live nonzeros, including for stamps with reserved zero
//! slots. A column points to the column owning each of its incident rows.
//! Tarjan emits sinks first, so every inter-component entry is above the
//! block diagonal. Only diagonal blocks enter the numeric factorizations.
//!
//! HELIX already uses BTF internally. [`BtfPlan`] exposes the decomposition
//! independently of LU and reports the exact structural rank on failure.
//! [`BtfLu`] reuses the plan, factors and couplings for ordinary and transpose
//! solves. A 1×1 block needs only a scalar factor, with no HELIX setup.

use crate::linear::{all_finite, check_live_rank, parallel_batches, rank_threshold, Matrix};
use crate::sparse_lu::{max_abs, CscPattern, HelixLu};
use crate::{api::AmsError, error};
use std::fmt;

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum BtfError {
    InvalidPattern,
    DimensionMismatch,
    NonFinite,
    InvalidWorkers,
    StructuralRankDeficient { rank: usize, n: usize },
    Numeric(AmsError),
    Unfactored,
}

impl fmt::Display for BtfError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidPattern => f.write_str("invalid square sparse pattern"),
            Self::DimensionMismatch => f.write_str("wrong BTF value or vector length"),
            Self::NonFinite => f.write_str("non-finite BTF input or result"),
            Self::InvalidWorkers => f.write_str("empty BTF worker set"),
            Self::StructuralRankDeficient { rank, n } => {
                write!(f, "structural rank {rank} below dimension {n}")
            }
            Self::Numeric(e) => e.fmt(f),
            Self::Unfactored => f.write_str("BTF requires a successful numeric factorization"),
        }
    }
}

impl std::error::Error for BtfError {}

type Result<T> = std::result::Result<T, BtfError>;

fn check_values(values: &[f64], expected: usize) -> Result<()> {
    if values.len() != expected {
        Err(BtfError::DimensionMismatch)
    } else if !all_finite(values) {
        Err(BtfError::NonFinite)
    } else {
        Ok(())
    }
}

// Keep the caller's slot numbers even for unsorted columns and CSR input.
// Canonical row order fixes DFS ties independently of stamp assembly order.
#[derive(Clone)]
struct Columns {
    ptr: Vec<usize>,
    entries: Vec<(usize, usize)>,
}

impl Columns {
    fn from_csc(a: &CscPattern) -> Result<Self> {
        Self::new(
            a.n,
            a.col_ptr.clone(),
            a.row_idx.iter().copied().zip(0..).collect(),
        )
    }

    fn new(n: usize, ptr: Vec<usize>, mut entries: Vec<(usize, usize)>) -> Result<Self> {
        if n.checked_add(1) != Some(ptr.len())
            || ptr.first() != Some(&0)
            || ptr.last() != Some(&entries.len())
            || ptr.windows(2).any(|p| p[0] > p[1])
        {
            return Err(BtfError::InvalidPattern);
        }
        for p in ptr.windows(2) {
            let column = &mut entries[p[0]..p[1]];
            column.sort_unstable();
            if column.last().is_some_and(|&(i, _)| i >= n)
                || column.windows(2).any(|w| w[0].0 == w[1].0)
            {
                return Err(BtfError::InvalidPattern);
            }
        }
        Ok(Self { ptr, entries })
    }

    fn column(&self, j: usize) -> &[(usize, usize)] {
        &self.entries[self.ptr[j]..self.ptr[j + 1]]
    }

    fn order(&self, values: &[f64]) -> Result<BtfPlan> {
        check_values(values, self.entries.len())?;
        let n = self.ptr.len() - 1;
        let mut graph = CscPattern {
            n,
            col_ptr: Vec::with_capacity(n + 1),
            row_idx: Vec::with_capacity(values.len()),
        };
        graph.col_ptr.push(0);
        for j in 0..n {
            for &(row, slot) in self.column(j) {
                if values[slot] != 0. {
                    graph.row_idx.push(row);
                }
            }
            graph.col_ptr.push(graph.row_idx.len());
        }

        let matched = maximum_transversal(&graph)?;
        let owner = inverse(&matched);
        for row in &mut graph.row_idx {
            *row = owner[*row];
        }
        // diagonal_blocks runs the solver's iterative Tarjan DFS. Its
        // symmetric permutation now acts on the row-matched graph.
        let mut col_perm = Vec::with_capacity(n);
        let mut block_ptr = vec![0];
        for component in graph.diagonal_blocks() {
            col_perm.extend(component);
            block_ptr.push(col_perm.len());
        }
        let row_perm = col_perm.iter().map(|&j| matched[j]).collect();
        Ok(BtfPlan {
            row_perm,
            col_perm,
            block_ptr,
        })
    }
}

fn inverse(order: &[usize]) -> Vec<usize> {
    let mut position = vec![0; order.len()];
    for (i, &v) in order.iter().enumerate() {
        position[v] = i;
    }
    position
}

// Grow a maximum matching of the columns admitted so far. A failed search
// proves only that adding THIS column cannot increase cardinality. Continue
// through every remaining root to obtain the exact rank even on failure.
fn maximum_transversal(a: &CscPattern) -> Result<Vec<usize>> {
    const FREE: usize = usize::MAX;
    let rows = |j: usize| &a.row_idx[a.col_ptr[j]..a.col_ptr[j + 1]];
    let mut matched = vec![FREE; a.n];
    let mut owner = vec![FREE; a.n];
    for j in 0..a.n {
        if rows(j).binary_search(&j).is_ok() {
            matched[j] = j;
            owner[j] = j;
        }
    }
    let mut seen = vec![FREE; a.n];
    let mut parent = vec![FREE; a.n];
    let mut queue = Vec::new();
    'roots: for root in 0..a.n {
        if matched[root] != FREE {
            continue;
        }
        queue.clear();
        queue.push(root);
        let mut head = 0;
        while head < queue.len() {
            let j = queue[head];
            head += 1;
            for &i in rows(j) {
                if seen[i] == root {
                    continue;
                }
                seen[i] = root;
                parent[i] = j;
                if owner[i] == FREE {
                    // Reverse the alternating path. Each displaced row
                    // already has a predecessor in this breadth-first tree.
                    let mut row = i;
                    while row != FREE {
                        let col = parent[row];
                        owner[row] = col;
                        row = std::mem::replace(&mut matched[col], row);
                    }
                    continue 'roots;
                }
                queue.push(owner[i]);
            }
        }
    }
    let rank = matched.iter().filter(|&&i| i != FREE).count();
    if rank != a.n {
        return Err(BtfError::StructuralRankDeficient { rank, n: a.n });
    }
    Ok(matched)
}

/// In permuted coordinates entry (i, j) is A[row_perm[i], col_perm[j]].
/// Each consecutive pair of boundaries delimits one irreducible block.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct BtfPlan {
    pub row_perm: Vec<usize>,
    pub col_perm: Vec<usize>,
    pub block_ptr: Vec<usize>,
}

impl BtfPlan {
    /// Compute the zero-free transversal and SCC ordering without numeric LU.
    pub fn analyze(a: &CscPattern, values: &[f64]) -> Result<Self> {
        Columns::from_csc(a)?.order(values)
    }

    pub fn num_blocks(&self) -> usize {
        self.block_ptr.len() - 1
    }

    pub fn max_block_size(&self) -> usize {
        self.block_ptr
            .windows(2)
            .map(|p| p[1] - p[0])
            .max()
            .unwrap_or(0)
    }
}

/// Factor counts use the same convention as HELIX. L and U each include
/// their own diagonal, and inter-block couplings are stored separately.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct BtfStats {
    /// Successful symbolic rebuilds after the initial factorization.
    pub rebuilds: u64,
    pub num_blocks: usize,
    pub max_block_size: usize,
    pub singletons: usize,
    pub nnz_l: usize,
    pub nnz_u: usize,
    pub nnz_off_block: usize,
}

struct SparseBlock {
    pattern: CscPattern,
    slots: Vec<usize>,
    values: Vec<f64>,
    lu: HelixLu,
    inner_workers: usize,
    rank_work: Vec<f64>,
}

enum Scalar {
    Reciprocal(f64),
    Divisor(f64),
}

enum Block {
    Singleton {
        slot: usize,
        column: usize,
        factor: Scalar,
    },
    Sparse(Box<SparseBlock>),
}

impl Block {
    fn uses_inner_workers(&self) -> bool {
        matches!(self, Self::Sparse(b) if b.inner_workers > 1)
    }

    fn update(
        &mut self,
        values: &[f64],
        off_ptr: &[usize],
        off: &[Coupling],
        limit: f64,
    ) -> crate::Result<()> {
        match self {
            Self::Singleton {
                slot,
                column,
                factor,
            } => {
                let j = *column;
                let upper = &off[off_ptr[j]..off_ptr[j + 1]];
                let upper_max = max_abs(0., upper.iter().map(|e| e.value));
                let pivot = values[*slot];
                if upper_max > 0. && pivot.abs() <= limit * upper_max {
                    return Err(error("numerically singular BTF singleton"));
                }
                // The live pivot is finite and nonzero. Its reciprocal can
                // overflow even when the eventual quotient is exactly one.
                let reciprocal = pivot.recip();
                *factor = if reciprocal.is_finite() {
                    Scalar::Reciprocal(reciprocal)
                } else {
                    Scalar::Divisor(pivot)
                };
            }
            Self::Sparse(block) => {
                for (v, &s) in block.values.iter_mut().zip(&block.slots) {
                    *v = values[s];
                }
                if block.lu.is_valid() {
                    block.lu.refactor(&block.values)?;
                } else {
                    block.lu.factor(&block.values)?;
                }
                // Mirror HELIX's guarded factor entry on every refactor too.
                // Roundoff can leave a tiny nonzero pivot on a floating island.
                let a = &block.pattern;
                let (diagonal, queue) = block.rank_work.split_at_mut(a.n);
                if block.lu.rank_warning(a.n)
                    || a.weak_reference_warning(&block.values, diagonal, queue)
                {
                    let mut live = Matrix::new(a.n);
                    for (j, p) in a.col_ptr.windows(2).enumerate() {
                        for s in p[0]..p[1] {
                            live.add(a.row_idx[s], j, block.values[s]);
                        }
                    }
                    check_live_rank(&live)?;
                }
            }
        }
        Ok(())
    }

    fn solve(&self, rhs: &mut [f64], work: &mut [f64], transpose: bool) {
        match self {
            Self::Singleton { factor, .. } => match factor {
                Scalar::Reciprocal(r) => rhs[0] *= r,
                Scalar::Divisor(pivot) => rhs[0] /= pivot,
            },
            Self::Sparse(block) if transpose => block.lu.solve_transpose(rhs, work),
            Self::Sparse(block) => block.lu.solve(rhs, work),
        }
    }
}

struct Coupling {
    row: usize,
    slot: usize,
    value: f64,
}

/// Reusable real factorization. All solves take and return original coordinates.
/// Blocks share the worker budget unless HELIX can factor their panels in parallel.
/// Block substitution has a fixed order.
pub struct BtfLu {
    input: Columns,
    active: Vec<bool>,
    plan: BtfPlan,
    blocks: Vec<Block>,
    off_ptr: Vec<usize>,
    off: Vec<Coupling>,
    workers: usize,
    rebuilds: u64,
    valid: bool,
}

impl BtfLu {
    pub fn factor(a: &CscPattern, values: &[f64]) -> Result<Self> {
        Self::factor_with_workers(a, values, 1)
    }

    /// CSC rows may be unsorted. Duplicate coordinates are rejected.
    pub fn factor_with_workers(a: &CscPattern, values: &[f64], workers: usize) -> Result<Self> {
        Self::build(Columns::from_csc(a)?, values, workers)
    }

    /// CSR columns may be unsorted. Duplicate coordinates are rejected.
    /// Subsequent refactors take the same CSR slot order.
    pub fn factor_csr(
        n: usize,
        row_ptr: &[usize],
        col_idx: &[usize],
        values: &[f64],
        workers: usize,
    ) -> Result<Self> {
        let map =
            CscPattern::from_csr(n, row_ptr, col_idx).map_err(|_| BtfError::InvalidPattern)?;
        let mut entries = vec![(0, 0); col_idx.len()];
        for (src, dst) in map.csr_to_csc.into_iter().enumerate() {
            entries[dst] = (map.pattern.row_idx[dst], src);
        }
        let input = Columns::new(n, map.pattern.col_ptr, entries)?;
        Self::build(input, values, workers)
    }

    fn build(input: Columns, values: &[f64], workers: usize) -> Result<Self> {
        if workers == 0 {
            return Err(BtfError::InvalidWorkers);
        }
        let plan = input.order(values)?;
        let position = inverse(&plan.row_perm);
        let mut blocks = Vec::with_capacity(plan.num_blocks());
        let mut off = Vec::new();
        let mut off_ptr = Vec::with_capacity(position.len() + 1);
        off_ptr.push(0);
        for bounds in plan.block_ptr.windows(2) {
            let (start, end) = (bounds[0], bounds[1]);
            let n = end - start;
            let mut singleton = None;
            let mut slots = Vec::new();
            let mut row_idx = Vec::new();
            let mut col_ptr = Vec::new();
            for &j in &plan.col_perm[start..end] {
                if n > 1 {
                    col_ptr.push(slots.len());
                }
                for &(row, slot) in input.column(j) {
                    if values[slot] == 0. {
                        continue;
                    }
                    let row = position[row];
                    if row < start {
                        off.push(Coupling {
                            row,
                            slot,
                            value: values[slot],
                        });
                    } else if row >= end {
                        return Err(BtfError::InvalidPattern);
                    } else if n == 1 {
                        singleton = Some(slot);
                    } else {
                        row_idx.push(row - start);
                        slots.push(slot);
                    }
                }
                off_ptr.push(off.len());
            }
            if n == 1 {
                blocks.push(Block::Singleton {
                    slot: singleton.ok_or(BtfError::InvalidPattern)?,
                    column: start,
                    factor: Scalar::Reciprocal(0.),
                });
            } else {
                col_ptr.push(slots.len());
                let pattern = CscPattern {
                    n,
                    col_ptr,
                    row_idx,
                };
                let local: Vec<_> = slots.iter().map(|&s| values[s]).collect();
                let mut lu = HelixLu::analyze(&pattern, &local, 1).map_err(BtfError::Numeric)?;
                // This irreducible block has no internal BTF couplings. HELIX
                // counts two solve flops per strict L/U slot and one per pivot.
                let factor_slots = (lu.symbolic_cost_model().solve_flops + n as u64) / 2;
                let inner_workers = if !lu.is_compact() && factor_slots > 65_536 {
                    workers
                } else {
                    1
                };
                lu.set_workers(inner_workers);
                blocks.push(Block::Sparse(Box::new(SparseBlock {
                    pattern,
                    slots,
                    values: local,
                    lu,
                    inner_workers,
                    rank_work: vec![0.; 2 * n],
                })));
            }
        }
        let mut factor = Self {
            input,
            active: values.iter().map(|&v| v != 0.).collect(),
            plan,
            blocks,
            off_ptr,
            off,
            workers,
            rebuilds: 0,
            valid: false,
        };
        factor.update(values)?;
        Ok(factor)
    }

    fn update(&mut self, values: &[f64]) -> Result<()> {
        // Refresh the upper columns before applying HELIX's local pivot screen.
        for entry in &mut self.off {
            entry.value = values[entry.slot];
        }
        let limit = 4. * rank_threshold(self.plan.col_perm.len());
        // Keep each multi-worker HELIX call outside the pool it dispatches
        // to. Contiguous runs of small blocks can still update in parallel.
        for batch in self
            .blocks
            .chunk_by_mut(|a, b| !a.uses_inner_workers() && !b.uses_inner_workers())
        {
            parallel_batches(batch, self.workers, |b| {
                b.update(values, &self.off_ptr, &self.off, limit)
            })
            .map_err(BtfError::Numeric)?;
        }
        self.valid = true;
        Ok(())
    }

    /// Reuse every slot map and HELIX analysis for unchanged nonzero support.
    /// A zero crossing can change both matching and SCCs, so rebuild on that
    /// transition. A failed update disables both solves until a successful one.
    pub fn refactor(&mut self, values: &[f64]) -> Result<()> {
        self.valid = false;
        check_values(values, self.active.len())?;
        if self
            .active
            .iter()
            .copied()
            .ne(values.iter().map(|&v| v != 0.))
        {
            let mut next = Self::build(self.input.clone(), values, self.workers)?;
            next.rebuilds = self.rebuilds + 1;
            *self = next;
            return Ok(());
        }
        self.update(values)
    }

    pub fn plan(&self) -> &BtfPlan {
        &self.plan
    }

    pub fn stats(&self) -> BtfStats {
        let mut stats = BtfStats {
            rebuilds: self.rebuilds,
            num_blocks: self.plan.num_blocks(),
            max_block_size: self.plan.max_block_size(),
            nnz_off_block: self.off.len(),
            ..Default::default()
        };
        for block in &self.blocks {
            match block {
                Block::Singleton { .. } => {
                    stats.singletons += 1;
                    stats.nnz_l += 1;
                    stats.nnz_u += 1;
                }
                Block::Sparse(b) => {
                    let s = b.lu.stats();
                    stats.nnz_l += s.nnz_l;
                    stats.nnz_u += s.nnz_u;
                    stats.nnz_off_block += s.nnz_off_block;
                }
            }
        }
        stats
    }

    /// Solve A x = b by block back-substitution.
    pub fn solve(&self, b: &[f64]) -> Result<Vec<f64>> {
        self.substitute(b, false)
    }

    /// Solve Aᵀ y = c by block forward-substitution with the same factors.
    pub fn solve_transpose(&self, c: &[f64]) -> Result<Vec<f64>> {
        self.substitute(c, true)
    }

    fn substitute(&self, b: &[f64], transpose: bool) -> Result<Vec<f64>> {
        if !self.valid {
            return Err(BtfError::Unfactored);
        }
        let p = &self.plan;
        check_values(b, p.col_perm.len())?;
        let (gather, scatter) = if transpose {
            (&p.col_perm, &p.row_perm)
        } else {
            (&p.row_perm, &p.col_perm)
        };
        let mut x: Vec<_> = gather.iter().map(|&i| b[i]).collect();
        let mut work = vec![0.; b.len()];
        for step in 0..self.blocks.len() {
            let k = if transpose {
                step
            } else {
                self.blocks.len() - 1 - step
            };
            let range = p.block_ptr[k]..p.block_ptr[k + 1];
            // The same coupling columns gather known y_i before a transpose
            // solve and scatter known x_j after an ordinary solve.
            if transpose {
                for j in range.clone() {
                    for e in &self.off[self.off_ptr[j]..self.off_ptr[j + 1]] {
                        x[j] -= e.value * x[e.row];
                    }
                }
            }
            self.blocks[k].solve(&mut x[range.clone()], &mut work[range.clone()], transpose);
            if !transpose {
                for j in range {
                    for e in &self.off[self.off_ptr[j]..self.off_ptr[j + 1]] {
                        x[e.row] -= e.value * x[j];
                    }
                }
            }
        }
        if !all_finite(&x) {
            return Err(BtfError::NonFinite);
        }
        for (&i, value) in scatter.iter().zip(x) {
            work[i] = value;
        }
        Ok(work)
    }
}

#[cfg(test)]
#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the shared portable SHA-256 implementation private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linear::Csc;

    const STAGES: usize = 48;
    const WIDTH: usize = 5;
    const BITS: usize = 1 + WIDTH * STAGES;
    const BRANCHES: usize = BITS + STAGES;
    const N: usize = BRANCHES + STAGES;

    // Small-signal MNA in SI units. A current DAC drives a common bias
    // bus (node 0). Each CMOS transconductor drives a loaded RC ladder
    // with local output feedback. Only its last tap drives the next gate.
    // Ideal bit drivers add KCL current columns and zero-diagonal KVL rows.
    fn pipeline(bias: f64) -> Matrix {
        let mut a = Matrix::new(N);
        a.add(0, 0, 0.01);
        for stage in 0..STAGES {
            let bit = BITS + stage;
            let branch = BRANCHES + stage;
            a.add(bit, bit, 1e-4);
            a.add(bit, branch, 1.);
            a.add(branch, bit, 1.);
            a.add(0, bit, -1e-4);

            let first = 1 + stage * WIDTH;
            let gate = if stage == 0 { bit } else { first - 1 };
            let v = bias + (stage % 7) as f64 * 0.01;
            let gm = 0.002 * (1. + v);
            let gds = 0.001 * (1. + v * v);
            a.add(first, gate, gm);
            a.add(first, 0, -0.25 * gm);
            a.add(first, first + WIDTH - 1, 0.1 * gm);
            a.add(first, first, gds);
            for tap in first..first + WIDTH {
                // Shunt load includes the capacitor companion C / dt.
                a.add(tap, tap, 0.0015);
                if tap > first {
                    let g = 0.003;
                    a.add(tap, tap, g);
                    a.add(tap - 1, tap - 1, g);
                    a.add(tap, tap - 1, -g);
                    a.add(tap - 1, tap, -g);
                }
            }
        }
        a
    }

    fn csc(a: &Matrix) -> (CscPattern, Vec<f64>) {
        let stamp = Csc::from(a);
        (
            CscPattern {
                n: a.dim(),
                col_ptr: stamp.offsets,
                row_idx: stamp.row_indices,
            },
            stamp.values,
        )
    }

    fn drives() -> (Vec<f64>, Vec<f64>) {
        let mut b = vec![0.; N];
        b[0] = 0.002;
        for stage in 0..STAGES {
            b[BRANCHES + stage] = if stage % 3 == 0 { 0. } else { 1.2 };
            b[1 + stage * WIDTH] = 0.001 + 1e-5 * stage as f64;
        }
        let c = (0..N).map(|i| ((17 * i % 53) as f64 - 26.) / 26.).collect();
        (b, c)
    }

    fn norm(v: &[f64]) -> f64 {
        max_abs(0., v.iter().copied())
    }

    fn difference(actual: &[f64], expected: &[f64]) -> f64 {
        assert_eq!(actual.len(), expected.len());
        assert!(all_finite(actual) && all_finite(expected));
        max_abs(0., actual.iter().zip(expected).map(|(x, y)| x - y))
    }

    fn relative(actual: &[f64], expected: &[f64]) -> f64 {
        difference(actual, expected) / norm(expected)
    }

    // Check the residual on the original stamps and return the normwise
    // backward error. For Aᵀ the induced infinity norm uses A's column sums.
    fn backward_error(a: &Matrix, x: &[f64], b: &[f64], transpose: bool) -> f64 {
        let mut product = vec![0.; a.dim()];
        let mut sums = vec![0.; a.dim()];
        for i in 0..a.dim() {
            for &(j, v) in a.row(i) {
                let (row, col) = if transpose { (j, i) } else { (i, j) };
                product[row] += v * x[col];
                sums[row] += v.abs();
            }
        }
        let residual = difference(&product, b);
        let rhs = norm(b);
        assert!(residual <= 1e-13 * rhs, "residual={residual:e} rhs={rhs:e}");
        let scale = norm(&sums) * norm(x) + rhs;
        if scale == 0. {
            0.
        } else {
            residual / scale
        }
    }

    fn certify_order(a: &Matrix, p: &BtfPlan) -> usize {
        let n = a.dim();
        let mut block = vec![0; n];
        assert_eq!(p.block_ptr[0], 0);
        assert_eq!(p.block_ptr[p.num_blocks()], n);
        for (k, pair) in p.block_ptr.windows(2).enumerate() {
            assert!(pair[0] < pair[1]);
            block[pair[0]..pair[1]].fill(k);
        }
        for order in [&p.row_perm, &p.col_perm] {
            let mut ids = order.clone();
            ids.sort_unstable();
            assert!(ids.into_iter().eq(0..n));
        }
        let col_pos = inverse(&p.col_perm);
        let mut below = 0;
        for (i, &row) in p.row_perm.iter().enumerate() {
            assert_ne!(a.get(row, p.col_perm[i]), 0.);
            for &(j, v) in a.row(row) {
                below += usize::from(v != 0. && block[i] > block[col_pos[j]]);
            }
        }
        below
    }

    #[test]
    fn pipeline_mna_matches_full_helix_factors_and_solves() {
        let a = pipeline(0.25);
        let (pattern, values) = csc(&a);
        let (b, c) = drives();
        let lu = BtfLu::factor(&pattern, &values).unwrap();
        let stats = lu.stats();
        assert_eq!(stats.num_blocks, 3 * STAGES + 1);
        assert_eq!(stats.max_block_size, WIDTH);
        assert_eq!(stats.singletons, 2 * STAGES + 1);
        assert_eq!(lu.plan(), &BtfPlan::analyze(&pattern, &values).unwrap());
        for i in BRANCHES..N {
            assert_eq!(a.get(i, i), 0.);
        }
        let lower_block_nnz = certify_order(&a, lu.plan());
        assert_eq!(lower_block_nnz, 0);
        let x = lu.solve(&b).unwrap();
        let y = lu.solve_transpose(&c).unwrap();

        let mut full = HelixLu::analyze(&pattern, &values, 1).unwrap();
        full.factor(&values).unwrap();
        let mut x_ref = b.clone();
        let mut y_ref = c.clone();
        let mut work = vec![0.; N];
        full.solve(&mut x_ref, &mut work);
        full.solve_transpose(&mut y_ref, &mut work);
        let rx = backward_error(&a, &x, &b, false);
        let ry = backward_error(&a, &y, &c, true);
        let ex = relative(&x, &x_ref);
        let ey = relative(&y, &y_ref);
        // Include couplings and count the shared diagonal once on both sides.
        let full_stats = full.stats();
        let btf_nnz = stats.nnz_l + stats.nnz_u + stats.nnz_off_block - N;
        let full_nnz = full_stats.nnz_l + full_stats.nnz_u + full_stats.nnz_off_block - N;
        println!("n={N} lower_block_nnz={lower_block_nnz} BTF nnz={btf_nnz} {stats:?}");
        println!("HELIX (internal BTF) nnz={full_nnz} {full_stats:?}");
        println!("backward error Ax={rx:e} ATy={ry:e} relative error x={ex:e} y={ey:e}");
        assert!([rx, ry, ex, ey].iter().all(|&v| v <= 1e-13));
        assert_eq!(btf_nnz, full_nnz);
    }

    fn bias_sweep(workers: usize) -> (BtfPlan, Vec<u64>, String) {
        let (pattern, values) = csc(&pipeline(0.));
        let (b, c) = drives();
        let mut lu = BtfLu::factor_with_workers(&pattern, &values, workers).unwrap();
        let original = lu.plan().clone();
        let addresses = |lu: &BtfLu| {
            let p = lu.plan();
            [
                p.row_perm.as_ptr(),
                p.col_perm.as_ptr(),
                p.block_ptr.as_ptr(),
                lu.off_ptr.as_ptr(),
            ]
        };
        let initial = addresses(&lu);
        let mut solutions = Vec::new();
        let mut peak = 0_f64;
        for step in 1..=5 {
            let a = pipeline(step as f64 * 0.1);
            let (next, values) = csc(&a);
            assert_eq!(next.col_ptr, pattern.col_ptr);
            assert_eq!(next.row_idx, pattern.row_idx);
            lu.refactor(&values).unwrap();
            assert_eq!(lu.stats().rebuilds, 0);
            assert_eq!(lu.plan(), &original);
            assert_eq!(addresses(&lu), initial);
            for block in &lu.blocks {
                if let Block::Sparse(s) = block {
                    assert_eq!(s.lu.stats().factor_calls, 1);
                    assert_eq!(s.lu.stats().refactor_calls, step);
                }
            }
            let x = lu.solve(&b).unwrap();
            let y = lu.solve_transpose(&c).unwrap();
            peak = peak
                .max(backward_error(&a, &x, &b, false))
                .max(backward_error(&a, &y, &c, true));
            solutions.extend(x.into_iter().chain(y).map(f64::to_bits));
        }
        let mut transcript = Vec::new();
        for indices in [&original.row_perm, &original.col_perm, &original.block_ptr] {
            transcript.extend_from_slice(&(indices.len() as u64).to_le_bytes());
            for &i in indices {
                transcript.extend_from_slice(&(i as u64).to_le_bytes());
            }
        }
        for word in &solutions {
            transcript.extend_from_slice(&word.to_le_bytes());
        }
        let digest = portable_sha::hex(&portable_sha::sha256_bytes(&transcript));
        println!("{workers}T 5 refactors peak_backward_error={peak:e} sha256={digest}");
        assert!(peak <= 1e-13);
        (original, solutions, digest)
    }

    #[test]
    fn nonlinear_refactors_reuse_symbolics_and_match_across_workers() {
        let (serial, bits, digest) = bias_sweep(1);
        let (parallel, other_bits, other_digest) = bias_sweep(4);
        assert_eq!(serial, parallel);
        assert_eq!(bits, other_bits);
        assert_eq!(digest, other_digest);
    }

    // The pool belongs to its caller and starts helpers on first dispatch.
    // On a fresh thread, an allocation-free follow-up batch proves the
    // preceding operation already dispatched to all the requested lanes.
    fn check_workers<T: Send>(workers: usize, op: impl FnOnce() -> T + Send) -> T {
        use crate::circuit::workspace_tests::ALLOCATIONS;
        std::thread::scope(|scope| {
            scope
                .spawn(|| {
                    let result = op();
                    ALLOCATIONS.set(Some(0));
                    crate::linear::parallel_jobs(0..workers, workers, |_| Ok(())).unwrap();
                    assert_eq!(ALLOCATIONS.take(), Some(0), "expected {workers} workers");
                    result
                })
                .join()
                .unwrap()
        })
    }

    #[test]
    fn medium_blocks_share_the_outer_worker_pool() {
        const BLOCKS: usize = 64;
        const SIZE: usize = 40;
        let mut a = Matrix::new(BLOCKS * SIZE);
        for i in 0..a.dim() {
            a.add(i, i, 4.);
            if i % SIZE != 0 {
                a.add(i, i - 1, -1.);
                a.add(i - 1, i, -0.5);
            }
        }
        let (pattern, mut values) = csc(&a);
        let mut serial = BtfLu::factor(&pattern, &values).unwrap();
        let mut parallel = check_workers(4, || {
            BtfLu::factor_with_workers(&pattern, &values, 4).unwrap()
        });
        assert_eq!(parallel.stats().num_blocks, BLOCKS);
        assert_eq!(parallel.stats().max_block_size, SIZE);
        assert!(!parallel.blocks.iter().any(Block::uses_inner_workers));
        let b: Vec<_> = (0..a.dim()).map(|i| (i % 23) as f64 - 11.).collect();
        for v in &mut values {
            *v *= 2.;
        }
        serial.refactor(&values).unwrap();
        check_workers(4, || parallel.refactor(&values).unwrap());
        assert!(crate::sparse_lu::same_stamp(
            &serial.solve(&b).unwrap(),
            &parallel.solve(&b).unwrap()
        ));
        assert!(crate::sparse_lu::same_stamp(
            &serial.solve_transpose(&b).unwrap(),
            &parallel.solve_transpose(&b).unwrap()
        ));
    }

    #[test]
    fn grounded_source_keeps_parallel_mesh_solves_bit_exact() {
        // Clamp one corner of a shunted resistor mesh with an ideal source.
        // The remaining mesh exceeds HELIX's compact and serial panel limits.
        const SIDE: usize = 96;
        let branch = SIDE * SIDE;
        let mut a = Matrix::new(branch + 1);
        for i in 0..branch {
            a.add(i, i, 0.5);
            for (present, stride) in [(i % SIDE != 0, 1), (i >= SIDE, SIDE)] {
                if present {
                    let j = i - stride;
                    a.add(i, i, 1.);
                    a.add(j, j, 1.);
                    a.add(i, j, -1.);
                    a.add(j, i, -1.);
                }
            }
        }
        a.add(0, branch, 1.);
        a.add(branch, 0, 1.);
        let (pattern, values) = csc(&a);
        let b: Vec<_> = (0..a.dim()).map(|i| (i % 23) as f64 / 23. - 0.5).collect();
        // Even the complete CSC load has fewer than twelve grains. With
        // just two singletons, only HELIX's panel work can reach 12 lanes.
        assert!(values.len() < 12 * crate::linear::CHUNK_CSC);
        let run = |workers| {
            let lu = check_workers(workers, || {
                BtfLu::factor_with_workers(&pattern, &values, workers).unwrap()
            });
            let stats = lu.stats();
            assert_eq!(stats.num_blocks, 3);
            assert_eq!(stats.singletons, 2);
            assert_eq!(stats.max_block_size, branch - 1);
            for block in &lu.blocks {
                if let Block::Sparse(s) = block {
                    assert_eq!(s.inner_workers, workers);
                    let shape = s.lu.shape().unwrap();
                    assert_eq!(shape.kind.name(), "panel");
                    assert!(shape.factor_nnz > 65_536);
                }
            }
            let x = lu.solve(&b).unwrap();
            let y = lu.solve_transpose(&b).unwrap();
            assert!(backward_error(&a, &x, &b, false) <= 1e-13);
            assert!(backward_error(&a, &y, &b, true) <= 1e-13);
            (lu.plan, x, y)
        };
        let (plan, x, y) = run(1);
        for workers in [4, 12] {
            let (parallel, xp, yp) = run(workers);
            assert_eq!(plan, parallel);
            assert!(crate::sparse_lu::same_stamp(&x, &xp));
            assert!(crate::sparse_lu::same_stamp(&y, &yp));
        }
    }

    #[test]
    fn parallel_voltage_sources_and_floating_node_report_exact_rank() {
        // Two ideal sources on one terminal compete for one KCL row.
        // Another independent source follows the deficient prefix. The
        // final floating node has no incident elements.
        let mut a = Matrix::new(6);
        for (node, branch) in [(0, 1), (0, 2), (3, 4)] {
            a.add(node, branch, 1.);
            a.add(branch, node, 1.);
        }
        a.add(0, 0, 1e-3);
        let (pattern, values) = csc(&a);
        let issue = BtfLu::factor(&pattern, &values).err().unwrap();
        println!("structural failure {issue:?}");
        assert_eq!(issue, BtfError::StructuralRankDeficient { rank: 4, n: 6 });
    }

    #[test]
    fn all_three_by_three_supports_have_exact_rank() {
        // Any partial transversal can be completed to a permutation if the
        // added pairs may be zeros. Enumerate those permutations independently.
        let permutations = [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ];
        for mask in 0..512 {
            let mut a = Matrix::new(3);
            for i in 0..3 {
                for j in 0..3 {
                    if mask & (1 << (3 * i + j)) != 0 {
                        a.add(i, j, 0.125);
                    }
                }
            }
            let rank = permutations
                .iter()
                .map(|p| (0..3).filter(|&j| a.get(p[j], j) != 0.).count())
                .max()
                .unwrap();
            let (pattern, values) = csc(&a);
            let plan = BtfPlan::analyze(&pattern, &values);
            if rank < 3 {
                assert_eq!(plan, Err(BtfError::StructuralRankDeficient { rank, n: 3 }));
                continue;
            }
            let p = plan.unwrap();
            assert_eq!(certify_order(&a, &p), 0);
            // In a three-vertex graph every reachable pair has a simple
            // path of at most two edges. Check each block independently.
            let edge = |u: usize, v: usize| a.get(p.row_perm[v], p.col_perm[u]) != 0.;
            for pair in p.block_ptr.windows(2) {
                let nodes = pair[0]..pair[1];
                for u in nodes.clone() {
                    for v in nodes.clone() {
                        assert!(
                            edge(u, v) || nodes.clone().any(|k| edge(u, k) && edge(k, v)),
                            "mask={mask:09b} missing path {u} -> {v}"
                        );
                    }
                }
            }
            // Give every perfect support a well-conditioned numeric example.
            for (&i, &j) in p.row_perm.iter().zip(&p.col_perm) {
                a.add(i, j, 0.875);
            }
            let (_, values) = csc(&a);
            let lu = BtfLu::factor(&pattern, &values).unwrap();
            let b = [0.25, 2., -3.];
            assert!(backward_error(&a, &lu.solve(&b).unwrap(), &b, false) <= 1e-13);
            assert!(backward_error(&a, &lu.solve_transpose(&b).unwrap(), &b, true) <= 1e-13);
        }
    }

    #[test]
    fn long_alternating_path_and_deep_scc_search_are_iterative() {
        let n = 20_000;
        // Column zero displaces the last match and so on back to row zero.
        let mut a = CscPattern {
            n,
            col_ptr: vec![0, 1],
            row_idx: vec![n - 1],
        };
        for j in 1..n {
            a.row_idx.extend([j - 1, j]);
            a.col_ptr.push(a.row_idx.len());
        }
        let p = BtfPlan::analyze(&a, &vec![1.; a.row_idx.len()]).unwrap();
        assert_eq!(p.num_blocks(), n);
        assert!(p
            .row_perm
            .iter()
            .zip(p.col_perm)
            .all(|(&i, j)| (i + 1) % n == j));
    }

    #[test]
    fn unsorted_csr_and_csc_handle_zero_crossings_and_failed_updates() {
        let ptr = [0, 2, 4];
        let index = [1, 0, 1, 0];
        let a = CscPattern {
            n: 2,
            col_ptr: ptr.to_vec(),
            row_idx: index.to_vec(),
        };
        let csc = BtfLu::factor(&a, &[4., -0., 3., 2.]).unwrap();
        let mut lu = BtfLu::factor_csr(2, &ptr, &index, &[2., 0., 3., 4.], 1).unwrap();
        assert_eq!(csc.plan(), lu.plan());
        assert_eq!(lu.stats().singletons, 2);
        for f in [&csc, &lu] {
            assert_eq!(f.solve(&[4., 10.]).unwrap(), [1., 2.]);
            assert_eq!(f.solve_transpose(&[8., 8.]).unwrap(), [1., 2.]);
        }
        lu.refactor(&[3., 0., -1., 2.]).unwrap();
        assert_eq!(lu.stats().rebuilds, 0);
        assert_eq!(lu.solve(&[6., 0.]).unwrap(), [1., 2.]);
        assert_eq!(lu.solve_transpose(&[4., 1.]).unwrap(), [1., 2.]);

        let good = [1., 3., 3., 1.];
        lu.refactor(&good).unwrap();
        assert_eq!(lu.stats().max_block_size, 2);
        assert_eq!(lu.stats().rebuilds, 1);
        assert!(matches!(lu.refactor(&[1.; 4]), Err(BtfError::Numeric(_))));
        assert_eq!(lu.solve(&[0.; 2]), Err(BtfError::Unfactored));
        assert_eq!(lu.solve_transpose(&[0.; 2]), Err(BtfError::Unfactored));
        lu.refactor(&good).unwrap();
        assert!(relative(&lu.solve(&[5., 7.]).unwrap(), &[1., 2.]) <= 1e-13);
        assert_eq!(
            lu.refactor(&[1., 0., 2., 0.]),
            Err(BtfError::StructuralRankDeficient { rank: 1, n: 2 })
        );
        assert_eq!(lu.solve(&[0.; 2]), Err(BtfError::Unfactored));
        assert_eq!(lu.stats().rebuilds, 1);
        lu.refactor(&[0., 1., 2., 0.]).unwrap();
        assert_eq!(lu.stats().rebuilds, 2);
        assert_eq!(lu.stats().singletons, 2);
        assert_eq!(lu.solve(&[1., 4.]).unwrap(), [1., 2.]);
    }

    #[test]
    fn singleton_subnormal_matches_helix_on_factor_and_refactor() {
        let n = 512;
        let pattern = CscPattern {
            n,
            col_ptr: (0..=n).collect(),
            row_idx: (0..n).collect(),
        };
        let mut values = vec![4.; n];
        let mut full =
            HelixLu::factor_with_policy(&pattern, &values, 1, CscPattern::AMD_DEFAULT).unwrap();
        let mut lu = BtfLu::factor(&pattern, &values).unwrap();
        // HELIX retries in original units when the old 1/4 scale underflows.
        values[n - 1] = f64::MIN_POSITIVE * f64::EPSILON;
        full.refactor(&values).unwrap();
        let mut x = values.clone();
        full.solve(&mut x, &mut vec![0.; n]);
        assert_eq!(x, vec![1.; n]);
        let cold =
            HelixLu::factor_with_policy(&pattern, &values, 1, CscPattern::AMD_DEFAULT).unwrap();
        let mut scaled = values.clone();
        cold.solve(&mut scaled, &mut vec![0.; n]);
        // A fresh HELIX analysis equilibrates the tiny column before solving.
        assert!(difference(&scaled, &x) <= f64::EPSILON);
        lu.refactor(&values).unwrap();
        assert_eq!(lu.stats().rebuilds, 0);
        for factor in [lu, BtfLu::factor(&pattern, &values).unwrap()] {
            assert_eq!(factor.solve(&values).unwrap(), x);
            assert_eq!(factor.solve_transpose(&values).unwrap(), x);
        }
    }

    #[test]
    fn isolated_gigaohm_node_matches_helix_beside_milliohm_ladder() {
        let mut a = Matrix::new(21);
        a.add(0, 0, 1e-9);
        for i in 1..a.dim() {
            a.add(i, i, 1e3);
            if i > 1 {
                a.add(i, i, 1e3);
                a.add(i - 1, i - 1, 1e3);
                a.add(i - 1, i, -1e3);
                a.add(i, i - 1, -1e3);
            }
        }
        let (pattern, values) = csc(&a);
        let full =
            HelixLu::factor_with_policy(&pattern, &values, 1, CscPattern::AMD_DEFAULT).unwrap();
        let lu = BtfLu::factor(&pattern, &values).unwrap();
        assert_eq!(lu.stats().singletons, 1);
        let mut b = vec![1e3; a.dim()];
        b[0] = 1e-9;
        let mut expected = b.clone();
        full.solve(&mut expected, &mut vec![0.; a.dim()]);
        let x = lu.solve(&b).unwrap();
        assert!((x[0] - 1.).abs() <= f64::EPSILON);
        assert!(difference(&x, &expected) <= 1e-13);
    }

    #[test]
    fn singleton_rejects_roundoff_relative_to_the_live_stamp() {
        let a = CscPattern {
            n: 3,
            col_ptr: vec![0, 2, 3, 5],
            row_idx: vec![0, 1, 1, 1, 2],
        };
        // Column zero moves behind column one. Only its own coupling sets
        // the threshold, even with a much larger coupling in column two.
        let stamp = |pivot, coupling| [pivot, coupling, 1., 1e9, 1e9];
        let limit = 4. * rank_threshold(a.n) * 2.;
        for pivot in [-limit, f64::EPSILON] {
            assert!(matches!(
                BtfLu::factor(&a, &stamp(pivot, -2.)),
                Err(BtfError::Numeric(_))
            ));
        }
        let mut lu = BtfLu::factor(&a, &stamp(limit.next_up(), -2.)).unwrap();
        assert!(matches!(
            lu.refactor(&stamp(limit.next_up(), 4.)),
            Err(BtfError::Numeric(_))
        ));
        assert_eq!(lu.solve(&[0.; 3]), Err(BtfError::Unfactored));
        assert_eq!(lu.solve_transpose(&[0.; 3]), Err(BtfError::Unfactored));
        lu.refactor(&stamp(1e-20, 2e-20)).unwrap();
        assert_eq!(lu.stats().rebuilds, 0);
    }

    #[test]
    fn invalid_csr_patterns_fail_closed() {
        let invalid: &[(&[usize], &[usize])] = &[
            (&[0, 3, 4], &[0, 1, 0, 1]), // duplicate, even in a reserved zero slot
            (&[0, 1, 2], &[0, 2]),       // out-of-range column
            (&[0, 2], &[0, 1]),          // missing offset
            (&[1, 1, 2], &[0, 1]),       // nonzero start
            (&[0, 3, 2], &[0, 1]),       // decreasing offsets
            (&[0, 1, 1], &[0, 1]),       // unclaimed slot
        ];
        for &(ptr, index) in invalid {
            let values = [1., 1., 0., 2.];
            assert_eq!(
                BtfLu::factor_csr(2, ptr, index, &values[..index.len()], 1).err(),
                Some(BtfError::InvalidPattern)
            );
        }
    }

    #[test]
    fn invalid_patterns_dimensions_and_nonfinite_data_fail_closed() {
        for (col_ptr, row_idx) in [
            (vec![0, 1], vec![0]),
            (vec![0, 3, 1], vec![0]),
            (vec![0, 1, 2], vec![0, 2]),
            (vec![0, 2, 2], vec![0, 0]),
        ] {
            let a = CscPattern {
                n: 2,
                col_ptr,
                row_idx,
            };
            assert_eq!(
                BtfPlan::analyze(&a, &[1., 2.]),
                Err(BtfError::InvalidPattern)
            );
        }
        let a = CscPattern {
            n: 1,
            col_ptr: vec![0, 1],
            row_idx: vec![0],
        };
        assert_eq!(
            BtfLu::factor_with_workers(&a, &[1.], 0).err(),
            Some(BtfError::InvalidWorkers)
        );
        assert_eq!(
            BtfLu::factor(&a, &[]).err(),
            Some(BtfError::DimensionMismatch)
        );
        assert_eq!(
            BtfLu::factor(&a, &[f64::NAN]).err(),
            Some(BtfError::NonFinite)
        );
        let mut lu = BtfLu::factor(&a, &[0.5]).unwrap();
        assert_eq!(lu.solve(&[]), Err(BtfError::DimensionMismatch));
        assert_eq!(lu.solve(&[f64::MAX]), Err(BtfError::NonFinite));
        assert_eq!(
            lu.solve_transpose(&[f64::INFINITY]),
            Err(BtfError::NonFinite)
        );
        assert_eq!(lu.refactor(&[f64::NEG_INFINITY]), Err(BtfError::NonFinite));
        assert_eq!(lu.solve(&[1.]), Err(BtfError::Unfactored));
        assert_eq!(lu.refactor(&[]), Err(BtfError::DimensionMismatch));
    }
}
