//! Matched upper block triangular form for real MNA stamps.
//!
//! The graph uses the live nonzeros, including for stamps with reserved zero
//! slots. A column points to the column owning each of its incident rows.
//! Tarjan emits sinks first, so every inter-component entry is above the
//! block diagonal. Only diagonal blocks enter the numeric factorizations.

use crate::linear::{all_finite, check_live_rank, parallel_batches, Matrix};
use crate::sparse_lu::{CscPattern, HelixLu};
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
        if a.n.checked_add(1) != Some(a.col_ptr.len())
            || a.col_ptr.first() != Some(&0)
            || a.col_ptr.last() != Some(&a.row_idx.len())
            || a.col_ptr.windows(2).any(|p| p[0] > p[1])
        {
            return Err(BtfError::InvalidPattern);
        }
        let mut entries: Vec<_> = a.row_idx.iter().copied().zip(0..).collect();
        for p in a.col_ptr.windows(2) {
            let column = &mut entries[p[0]..p[1]];
            column.sort_unstable();
            if column.last().is_some_and(|&(i, _)| i >= a.n)
                || column.windows(2).any(|w| w[0].0 == w[1].0)
            {
                return Err(BtfError::InvalidPattern);
            }
        }
        Ok(Self {
            ptr: a.col_ptr.clone(),
            entries,
        })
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
    rank_work: Vec<f64>,
}

enum Block {
    Singleton { slot: usize, reciprocal: f64 },
    Sparse(Box<SparseBlock>),
}

impl Block {
    fn update(&mut self, values: &[f64]) -> crate::Result<()> {
        match self {
            Self::Singleton { slot, reciprocal } => {
                *reciprocal = values[*slot].recip();
                if !reciprocal.is_finite() {
                    return Err(error("singular or overflowing BTF singleton"));
                }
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
            Self::Singleton { reciprocal, .. } => rhs[0] *= reciprocal,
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
/// The worker budget applies to independent numeric blocks, or to HELIX
/// itself when the matrix is irreducible. Substitution has a fixed order.
pub struct BtfLu {
    input: Columns,
    active: Vec<bool>,
    plan: BtfPlan,
    blocks: Vec<Block>,
    off_ptr: Vec<usize>,
    off: Vec<Coupling>,
    workers: usize,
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

    /// Factor a CSR stamp. Subsequent refactors take the same CSR slot order.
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
        let input = Columns {
            ptr: map.pattern.col_ptr,
            entries,
        };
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
        let inner_workers = if plan.num_blocks() == 1 { workers } else { 1 };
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
                    reciprocal: 0.,
                });
            } else {
                col_ptr.push(slots.len());
                let pattern = CscPattern {
                    n,
                    col_ptr,
                    row_idx,
                };
                let local: Vec<_> = slots.iter().map(|&s| values[s]).collect();
                let lu =
                    HelixLu::analyze(&pattern, &local, inner_workers).map_err(BtfError::Numeric)?;
                blocks.push(Block::Sparse(Box::new(SparseBlock {
                    pattern,
                    slots,
                    values: local,
                    lu,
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
            valid: false,
        };
        factor.update(values)?;
        Ok(factor)
    }

    fn update(&mut self, values: &[f64]) -> Result<()> {
        parallel_batches(&mut self.blocks, self.workers, |b| b.update(values))
            .map_err(BtfError::Numeric)?;
        for entry in &mut self.off {
            entry.value = values[entry.slot];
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
            *self = Self::build(self.input.clone(), values, self.workers)?;
            return Ok(());
        }
        self.update(values)
    }

    pub fn plan(&self) -> &BtfPlan {
        &self.plan
    }

    pub fn stats(&self) -> BtfStats {
        let mut stats = BtfStats {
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

    fn relative(actual: &[f64], expected: &[f64]) -> f64 {
        assert_eq!(actual.len(), expected.len());
        assert!(all_finite(actual) && all_finite(expected));
        let norm = |v: &[f64]| v.iter().map(|x| x.abs()).fold(0., f64::max);
        let diff = actual
            .iter()
            .zip(expected)
            .map(|(x, y)| (x - y).abs())
            .fold(0., f64::max);
        diff / norm(expected)
    }

    // Multiply the original row stamps without using any BTF slot maps.
    fn residual(a: &Matrix, x: &[f64], b: &[f64], transpose: bool) -> f64 {
        let mut product = vec![0.; a.dim()];
        for i in 0..a.dim() {
            for &(j, v) in a.row(i) {
                if transpose {
                    product[j] += v * x[i];
                } else {
                    product[i] += v * x[j];
                }
            }
        }
        relative(&product, b)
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

    // HELIX already uses BTF internally. For an independent monolithic
    // baseline actually eliminate A in input column order with partial row
    // pivoting. Count nonzeros of the combined factors, excluding unit L.
    fn monolithic_nnz(a: &Matrix) -> usize {
        let n = a.dim();
        let mut lu = vec![vec![0_f64; n]; n];
        for (i, row) in lu.iter_mut().enumerate() {
            for &(j, v) in a.row(i) {
                row[j] = v;
            }
        }
        for k in 0..n {
            let pivot = (k..n)
                .max_by(|&i, &j| lu[i][k].abs().total_cmp(&lu[j][k].abs()))
                .unwrap();
            lu.swap(k, pivot);
            let (top, below) = lu.split_at_mut(k + 1);
            let upper = &top[k];
            assert!(upper[k].is_finite() && upper[k] != 0.);
            for row in below.iter_mut().filter(|row| row[k] != 0.) {
                row[k] /= upper[k];
                for j in k + 1..n {
                    row[j] -= row[k] * upper[j];
                }
            }
        }
        lu.iter().flatten().filter(|&&v| v != 0.).count()
    }

    #[test]
    fn pipeline_mna_matches_full_helix_and_reduces_fill() {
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
        let rx = residual(&a, &x, &b, false);
        let ry = residual(&a, &y, &c, true);
        let ex = relative(&x, &x_ref);
        let ey = relative(&y, &y_ref);
        let combined = stats.nnz_l + stats.nnz_u - N + stats.nnz_off_block;
        let baseline = monolithic_nnz(&a);
        println!("n={N} {stats:?} lower_block_nnz={lower_block_nnz} BTF_with_couplings={combined} monolithic={baseline}");
        println!("relative infinity norms Ax={rx:e} ATy={ry:e} x_error={ex:e} y_error={ey:e}");
        assert!([rx, ry, ex, ey].iter().all(|&v| v <= 1e-13));
        assert!(combined * 5 < baseline);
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
                .max(residual(&a, &x, &b, false))
                .max(residual(&a, &y, &c, true));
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
        println!("{workers}T 5 refactors peak_residual={peak:e} sha256={digest}");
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
            // Give every perfect support a well-conditioned numeric example.
            for (&i, &j) in p.row_perm.iter().zip(&p.col_perm) {
                a.add(i, j, 0.875);
            }
            let (_, values) = csc(&a);
            let lu = BtfLu::factor(&pattern, &values).unwrap();
            let b = [0.25, 2., -3.];
            assert!(residual(&a, &lu.solve(&b).unwrap(), &b, false) <= 1e-13);
            assert!(residual(&a, &lu.solve_transpose(&b).unwrap(), &b, true) <= 1e-13);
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
        assert_eq!(lu.solve(&[6., 0.]).unwrap(), [1., 2.]);
        assert_eq!(lu.solve_transpose(&[4., 1.]).unwrap(), [1., 2.]);

        let good = [1., 3., 3., 1.];
        lu.refactor(&good).unwrap();
        assert_eq!(lu.stats().max_block_size, 2);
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
        lu.refactor(&[0., 1., 2., 0.]).unwrap();
        assert_eq!(lu.stats().singletons, 2);
        assert_eq!(lu.solve(&[1., 4.]).unwrap(), [1., 2.]);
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
