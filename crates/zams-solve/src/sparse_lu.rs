//! Scalar Gilbert–Peierls LU for a fixed structural CSC pattern.
//!
//! Stage entry uses fresh-factor pivot semantics. Cached numeric columns may
//! implement that factorization when their inputs and pivot choices agree.
//! Later Newton iterations can refactor in the locked elimination order.

use crate::{
    complex::ComplexSum,
    error,
    linear::{Matrix, RankPolicy},
    Complex64, Result,
};
mod compact;
mod helix;
pub(crate) mod ldl;
mod ordering;
mod panel;
mod solve_plan;
mod triplets;
pub use helix::HelixLu;
pub(crate) use helix::{storage_slots, JacobianChanges, PackedPlan, Symbolic};
pub(crate) use solve_plan::Reach;
use std::fmt::Write;
use std::ops::Range;
use std::sync::Arc;

const NONE: usize = usize::MAX;
const PIVOT_TOL: f64 = 0.1;
// Four unsuccessful Newton solves warrant a new pivot search.
pub(crate) const REPIVOT_ITER: usize = 4;

// Compare a run of slots per branch on repeated CSC stamps. Integer
// equality preserves the sign of zero and every bit of the final tail.
pub(crate) fn same_stamp(a: &[f64], b: &[f64]) -> bool {
    if a.len() != b.len() {
        return false;
    }
    let (a, tail_a) = a.as_chunks::<4>();
    let (b, tail_b) = b.as_chunks::<4>();
    a.iter().zip(b).all(|(x, y)| {
        (x[0].to_bits() == y[0].to_bits())
            & (x[1].to_bits() == y[1].to_bits())
            & (x[2].to_bits() == y[2].to_bits())
            & (x[3].to_bits() == y[3].to_bits())
    }) && tail_a
        .iter()
        .zip(tail_b)
        .all(|(x, y)| x.to_bits() == y.to_bits())
}

#[derive(Clone, Debug)]
pub struct CscPattern {
    pub n: usize,
    pub col_ptr: Vec<usize>,
    pub row_idx: Vec<usize>,
}

#[derive(Clone, Debug)]
pub struct PatternMap {
    pub pattern: CscPattern,
    pub csr_to_csc: Vec<usize>,
}

fn check_offsets(n: usize, ptr: &[usize], slots: usize) -> Result<()> {
    if n.checked_add(1) != Some(ptr.len())
        || ptr.first() != Some(&0)
        || ptr.last() != Some(&slots)
        || ptr.windows(2).any(|p| p[0] > p[1])
    {
        return Err(error("invalid sparse matrix offsets"));
    }
    Ok(())
}

impl CscPattern {
    /// Strongly connected components under a simultaneous row/column permutation.
    pub fn diagonal_blocks(&self) -> Vec<Vec<usize>> {
        ordering::btf(self, &(0..self.n).collect::<Vec<_>>())
    }

    fn column(&self, j: usize) -> Range<usize> {
        self.col_ptr[j]..self.col_ptr[j + 1]
    }

    // For a reciprocal island the columns are also its KCL rows.
    // Use the current numeric stamp, including after a refactor.
    pub(crate) fn weak_reference_warning(
        &self,
        values: &[f64],
        diagonal: &mut [f64],
        queue: &mut [f64],
    ) -> bool {
        crate::linear::weak_reference_warning(
            |j| self.column(j).map(|s| (self.row_idx[s], values[s])),
            diagonal,
            queue,
        )
    }

    /// CSR columns may be unsorted. Each coordinate must have one declared slot.
    pub fn from_csr(n: usize, row_ptr: &[usize], col_idx: &[usize]) -> Result<PatternMap> {
        check_offsets(n, row_ptr, col_idx.len())?;
        Self::from_rows(n, col_idx.len(), |i| {
            col_idx[row_ptr[i]..row_ptr[i + 1]].iter().copied()
        })
    }

    pub fn from_matrix(matrix: &Matrix) -> Result<PatternMap> {
        Self::from_rows(matrix.dim(), matrix.nnz(), |i| {
            matrix.row(i).iter().map(|&(j, _)| j)
        })
    }

    // Walk the original rows twice so a frozen matrix never needs a second
    // copy of its CSR offsets and columns just to bind the scatter slots.
    fn from_rows<I: Iterator<Item = usize>>(
        n: usize,
        nnz: usize,
        columns: impl Fn(usize) -> I,
    ) -> Result<PatternMap> {
        let mut col_ptr = vec![0; n + 1];
        let mut seen = vec![NONE; n];
        for i in 0..n {
            for j in columns(i) {
                if j >= n || seen[j] == i {
                    return Err(error("out-of-range or duplicate CSR column"));
                }
                seen[j] = i;
                col_ptr[j + 1] += 1;
            }
        }
        for j in 0..n {
            col_ptr[j + 1] += col_ptr[j];
        }
        let mut next = seen;
        next.copy_from_slice(&col_ptr[..n]);
        let mut row_idx = vec![0; nnz];
        let mut csr_to_csc = Vec::with_capacity(nnz);
        for i in 0..n {
            for j in columns(i) {
                let dst = &mut next[j];
                row_idx[*dst] = i;
                csr_to_csc.push(*dst);
                *dst += 1;
            }
        }
        Ok(PatternMap {
            pattern: Self {
                n,
                col_ptr,
                row_idx,
            },
            csr_to_csc,
        })
    }
}

/// Scatter into the slots returned by `CscPattern::from_csr`.
pub fn scatter_csr_values<T: Copy>(csr_values: &[T], csr_to_csc: &[usize], csc_values: &mut [T]) {
    assert_eq!(csr_values.len(), csr_to_csc.len());
    assert_eq!(csr_values.len(), csc_values.len());
    for (&value, &dst) in csr_values.iter().zip(csr_to_csc) {
        csc_values[dst] = value;
    }
}

/// Sparse LU policy for Newton and continuation stages.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SparseLuMode {
    /// Start each stage with a full pivot search.
    FullFactorPerStage,
    /// Reuse columns with unchanged inputs and certify the first-iteration pivots.
    /// Linear stages can also reuse the entire factor for an identical stamp.
    #[default]
    CrossStageRefactor,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RefactorStatus {
    Reused,
    Repivoted,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct LuStats {
    /// Structural factor sizes, each including its diagonal.
    pub nnz_l: usize,
    pub nnz_u: usize,
    /// Couplings outside BTF diagonal blocks, stored separately from U.
    pub nnz_off_block: usize,
    pub min_pivot_ratio: f64,
    pub repivots: u64,
    /// Successful full factorizations, including automatic repivots.
    pub factor_calls: u64,
    /// Successful fixed-pivot updates.
    pub refactor_calls: u64,
    /// Successful fixed-pivot updates, by number of columns recomputed.
    pub refactor_identity: u64,
    pub refactor_partial: u64,
    pub refactor_full: u64,
    /// Successful updates requiring a fresh pivot search (outside refactor_calls).
    pub refactor_repivot: u64,
    /// Columns numerically updated by successful partial refactors.
    pub updated_columns: u64,
}

impl LuStats {
    fn record_refactor(&mut self, updated: u64, n: usize) {
        self.refactor_calls += 1;
        if updated == 0 {
            self.refactor_identity += 1;
        } else if updated < n as u64 {
            self.refactor_partial += 1;
        } else {
            self.refactor_full += 1;
        }
    }
}

pub trait SparseLuBackend<T = f64>: Sized + Send {
    fn analyze(pattern: &CscPattern) -> Result<Self>;
    fn factor(&mut self, values: &[T]) -> Result<()>;
    fn refactor(&mut self, values: &[T]) -> Result<RefactorStatus>;
    /// Requires a successful factorization and two vectors of dimension n.
    fn solve(&self, rhs: &mut [T], work: &mut [T]);
    fn stats(&self) -> LuStats;
}

/// Hall witness from an exhausted alternating-path search on the MNA pattern.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct StructuralSingularity {
    /// Column for which matching failed.
    pub unmatched: usize,
    /// Columns competing for the rows below, in original matrix order.
    pub columns: Vec<usize>,
    /// All structural neighbors of those columns. Fewer rows than columns
    /// proves the matrix has no perfect matching, for any numerical values.
    pub rows: Vec<usize>,
}

impl std::fmt::Display for StructuralSingularity {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "structurally singular matrix at column {}: columns {:?} share only rows {:?}",
            self.unmatched, self.columns, self.rows
        )
    }
}

fn matching(a: &CscPattern) -> Result<Vec<usize>> {
    match_columns(a).map_err(|witness| error(witness.to_string()))
}

// Start with natural diagonal matches, then greedily match free endpoints.
// An explicit DFS stack avoids recursion for long alternating paths.
pub(crate) fn match_columns(
    a: &CscPattern,
) -> std::result::Result<Vec<usize>, StructuralSingularity> {
    let mut matched = vec![NONE; a.n];
    let mut owner = vec![NONE; a.n];
    for j in 0..a.n {
        if a.row_idx[a.column(j)].binary_search(&j).is_ok() {
            matched[j] = j;
            owner[j] = j;
        }
    }
    for (j, row) in matched.iter_mut().enumerate() {
        if *row == NONE {
            if let Some(&i) = a.row_idx[a.column(j)].iter().find(|&&i| owner[i] == NONE) {
                *row = i;
                owner[i] = j;
            }
        }
    }
    let mut seen = vec![NONE; a.n];
    let mut stack = Vec::with_capacity(a.n);
    for root in 0..a.n {
        if matched[root] != NONE {
            continue;
        }
        stack.push((root, a.column(root)));
        loop {
            let Some((_, edges)) = stack.last_mut() else {
                // The exhausted alternating search is a Hall witness: these
                // columns can reach fewer distinct rows than they require.
                let rows: Vec<_> = (0..a.n).filter(|&i| seen[i] == root).collect();
                let mut columns: Vec<_> = rows.iter().map(|&i| owner[i]).collect();
                columns.push(root);
                columns.sort_unstable();
                return Err(StructuralSingularity {
                    unmatched: root,
                    columns,
                    rows,
                });
            };
            let Some(slot) = edges.next() else {
                stack.pop();
                continue;
            };
            let i = a.row_idx[slot];
            if seen[i] == root {
                continue;
            }
            seen[i] = root;
            if owner[i] == NONE {
                let mut row = i;
                while let Some((j, _)) = stack.pop() {
                    owner[row] = j;
                    row = std::mem::replace(&mut matched[j], row);
                }
                break;
            }
            stack.push((owner[i], a.column(owner[i])));
        }
    }
    Ok(matched)
}

/// Matched (row, column) pairs in dependency-first order for nonlinear block solves.
pub(crate) fn dc_blocks(matrix: &Matrix) -> Result<Vec<Vec<(usize, usize)>>> {
    let a = CscPattern::from_matrix(matrix)?.pattern;
    let rows = matching(&a)?;
    Ok(ordering::btf(&a, &rows)
        .into_iter()
        .rev()
        .map(|block| block.into_iter().map(|col| (rows[col], col)).collect())
        .collect())
}

// Retain at most one live graph per thread. Also cap the stored entries
// and factor fill, since even sparse inputs can produce dense factors.
pub(crate) const VERIFY_ROWS: usize = 65_536;
pub(crate) const VERIFY_ENTRIES: usize = 2_097_152;

#[derive(Default)]
struct VerificationScratch {
    offsets: Vec<usize>,
    indices: Vec<usize>,
    reciprocal: Vec<usize>,
    blocks: Option<Vec<VerificationBlock>>,
    ends: Vec<usize>,
    lanes: Vec<BlockWork>,
}

#[derive(Default)]
struct BlockWork {
    matching: ordering::MatchingScratch,
    values: Vec<f64>,
    rhs: Vec<f64>,
    work: Vec<f64>,
    probe: Vec<f64>,
}

struct VerificationBlock {
    pairs: Vec<(usize, usize)>,
    pattern: CscPattern,
    // In matched row order, NONE marks a coupling to an earlier block.
    slots: Vec<usize>,
    factor: Option<Box<GpLu>>,
    certificate: BlockCertificate,
}

// The owning block fixes the ordered row/column pairs and CSC slots.
// bind() drops all certificates if any live CSR row or column changes.
#[derive(Default)]
struct BlockCertificate {
    original: Vec<f64>,
    scales: ordering::Assignment,
    norm: f64,
    rcond: f64,
    valid: bool,
    #[cfg(test)]
    hits: usize,
}

impl VerificationBlock {
    fn bind(a: &Matrix, pairs: Vec<(usize, usize)>, local: &mut [usize]) -> Result<Self> {
        let n = pairs.len();
        for (k, &(_, j)) in pairs.iter().enumerate() {
            local[j] = k;
        }
        let mut slots = Vec::new();
        let PatternMap {
            pattern,
            csr_to_csc,
        } = CscPattern::from_rows(
            n,
            pairs
                .iter()
                .map(|&(i, _)| a.row(i).iter().filter(|&&(j, _)| local[j] != NONE).count())
                .sum(),
            |k| {
                a.row(pairs[k].0)
                    .iter()
                    .filter_map(|&(j, _)| (local[j] != NONE).then_some(local[j]))
            },
        )?;
        let mut targets = csr_to_csc.into_iter();
        for &(i, _) in &pairs {
            for &(j, _) in a.row(i) {
                slots.push(if local[j] == NONE {
                    NONE
                } else {
                    targets.next().unwrap()
                });
            }
        }
        for &(_, j) in &pairs {
            local[j] = NONE;
        }
        Ok(Self {
            pairs,
            pattern,
            slots,
            factor: None,
            certificate: BlockCertificate::default(),
        })
    }
}

thread_local! {
    static VERIFICATION: std::cell::Cell<Option<Box<VerificationScratch>>> = const { std::cell::Cell::new(None) };
}

impl VerificationScratch {
    fn bind(&mut self, a: &Matrix) {
        // Row lengths alone or a digest could alias a different graph.
        if self.offsets.len() == a.dim() + 1
            && self.offsets.windows(2).enumerate().all(|(i, p)| {
                let row = a.row(i);
                row.len() == p[1] - p[0]
                    && row
                        .iter()
                        .zip(&self.indices[p[0]..p[1]])
                        .all(|(&(j, _), &old)| j == old)
            })
        {
            return;
        }
        self.blocks = None;
        self.lanes.clear();
        self.reciprocal.clear();
        self.offsets.clear();
        self.indices.clear();
        self.offsets.push(0);
        for i in 0..a.dim() {
            self.indices.extend(a.row(i).iter().map(|&(j, _)| j));
            self.offsets.push(self.indices.len());
        }
    }

    fn prepare(&mut self, a: &Matrix) -> Result<()> {
        if self.blocks.is_none() {
            let mut local = vec![NONE; a.dim()];
            self.blocks = Some(
                dc_blocks(a)?
                    .into_iter()
                    .filter(|pairs| pairs.len() > 1)
                    .map(|pairs| VerificationBlock::bind(a, pairs, &mut local))
                    .collect::<Result<_>>()?,
            );
            self.ends.clear();
            let mut total = 0;
            for block in self.blocks.as_ref().unwrap() {
                total += block.slots.len();
                self.ends.push(total);
            }
        }
        Ok(())
    }
}

fn with_verification<T>(a: &Matrix, run: impl FnOnce(&mut VerificationScratch) -> T) -> T {
    let retain = a.dim() <= VERIFY_ROWS && a.nnz() <= VERIFY_ENTRIES;
    let mut scratch = if retain { VERIFICATION.take() } else { None }.unwrap_or_default();
    scratch.bind(a);
    let result = run(&mut scratch);
    if retain {
        VERIFICATION.set(Some(scratch));
    }
    result
}

// Bind the reciprocal row offsets once. Eligibility still depends on the
// exact current values, including one-sided and positive couplings.
pub(crate) fn reciprocal_rows(a: &Matrix) -> Vec<bool> {
    with_verification(a, |scratch| {
        if scratch.reciprocal.is_empty() {
            for i in 0..a.dim() {
                scratch.reciprocal.extend(a.row(i).iter().map(|&(j, _)| {
                    a.row(j)
                        .binary_search_by_key(&i, |entry| entry.0)
                        .unwrap_or(NONE)
                }));
            }
        }
        let mut eligible = vec![true; a.dim()];
        for i in 0..a.dim() {
            let reverse = &scratch.reciprocal[scratch.offsets[i]..scratch.offsets[i + 1]];
            for (&(j, v), &slot) in a.row(i).iter().zip(reverse) {
                if i != j && (v > 0. || a.row(j).get(slot).map_or(0., |p| p.1) != v) {
                    eligible[i] = false;
                    eligible[j] = false;
                }
            }
        }
        eligible
    })
}

// Use the live nonzeros, not a union of all possible Newton stamps. In
// particular a zero coupling must not merge two unrelated RHS norms.
#[cold]
pub(crate) fn verify_blocks(
    a: &Matrix,
    b: &[f64],
    x: &[f64],
    residual: &[f64],
    referenced: &[crate::linear::Reference],
    require_rank: bool,
    policy: RankPolicy,
) -> Result<()> {
    verify_blocks_with_workers(a, b, x, residual, referenced, require_rank, policy, 1)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn verify_blocks_with_workers(
    a: &Matrix,
    b: &[f64],
    x: &[f64],
    residual: &[f64],
    referenced: &[crate::linear::Reference],
    require_rank: bool,
    policy: RankPolicy,
    workers: usize,
) -> Result<()> {
    with_verification(a, |scratch| {
        scratch.prepare(a)?;
        let blocks = scratch.blocks.as_mut().unwrap();
        let ends = &scratch.ends;
        let Some(&total) = ends.last() else {
            return Ok(());
        };
        let count = crate::linear::workers_for(workers.min(blocks.len()), total, 256);
        if scratch.lanes.len() < count {
            scratch.lanes.resize_with(count, BlockWork::default);
        }
        // Split only between blocks. Contiguous, increasing ranges and
        // the pool's ordered errors preserve the first failure in BTF order.
        let mut rest = blocks.as_mut_slice();
        let jobs = scratch.lanes[..count]
            .iter_mut()
            .enumerate()
            .map(|(i, lane)| {
                let start = ends.len() - rest.len();
                let end = if i + 1 == count {
                    ends.len()
                } else {
                    let target = (i + 1) * total / count;
                    (ends.partition_point(|&v| v < target) + 1)
                        .clamp(start + 1, ends.len() - (count - i - 1))
                };
                let (group, tail) = std::mem::take(&mut rest).split_at_mut(end - start);
                rest = tail;
                (group, lane)
            });
        let result = crate::linear::parallel_jobs(jobs, count, |(group, lane)| {
            check_blocks(
                a,
                b,
                x,
                residual,
                referenced,
                (require_rank, policy),
                group,
                lane,
            )
        });
        let fill: usize = scratch
            .blocks
            .iter()
            .flatten()
            .filter_map(|block| block.factor.as_ref())
            .map(|lu| lu.l.entries.capacity() + lu.u.entries.capacity())
            .sum();
        if fill > VERIFY_ENTRIES {
            scratch.blocks = None;
        }
        result
    })
}

#[allow(clippy::too_many_arguments)]
fn check_blocks(
    a: &Matrix,
    b: &[f64],
    x: &[f64],
    residual: &[f64],
    referenced: &[crate::linear::Reference],
    (require_rank, policy): (bool, RankPolicy),
    blocks: &mut [VerificationBlock],
    scratch: &mut BlockWork,
) -> Result<()> {
    let BlockWork {
        matching,
        rhs,
        work,
        probe,
        values: v,
        ..
    } = scratch;
    for block in blocks {
        let VerificationBlock {
            pairs,
            pattern,
            slots,
            factor,
            certificate,
        } = block;
        let n = pairs.len();
        v.resize(pattern.row_idx.len(), 0.);
        rhs.clear();
        rhs.reserve(n);
        let mut targets = slots.iter();
        for &(i, _) in pairs.iter() {
            // Preserve the original CSR order for compensated subtraction.
            let mut sum = b[i];
            let mut tail = 0.;
            for &(j, value) in a.row(i) {
                let slot = *targets.next().unwrap();
                if slot != NONE {
                    v[slot] = value;
                } else {
                    let t = -value * x[j];
                    let (next, low) = crate::linear::two_sum(sum, t);
                    tail += low + (-value).mul_add(x[j], -t);
                    sum = next;
                }
            }
            rhs.push(sum + tail);
        }
        // Off-block couplings were subtracted afresh above. Only the
        // complete, unscaled diagonal block is an input to MC64 and GP.
        let hit = certificate.valid && same_stamp(&certificate.original, v);
        if !hit {
            certificate.valid = false;
            // Refill this block's existing assignment vectors, including
            // on the first coefficient change after a cache hit.
            std::mem::swap(&mut certificate.scales, &mut matching.assignment);
            let assigned = ordering::weighted_into(pattern, v, matching);
            std::mem::swap(&mut certificate.scales, &mut matching.assignment);
            assigned.ok_or_else(|| error("singular numeric block"))?;
        }
        #[cfg(test)]
        if hit {
            certificate.hits += 1;
        }
        let scales = &certificate.scales;
        let mut rmax = 0_f64;
        let mut bmax = 0_f64;
        for (k, &(i, _)) in pairs.iter().enumerate() {
            let d = scales.row_scale[k];
            rmax = rmax.max(residual[i].abs() * d);
            bmax = bmax.max(rhs[k].abs() * d);
        }
        use crate::linear::Reference;
        let weak_tie = pairs
            .iter()
            .any(|&(i, _)| matches!(referenced[i], Reference::WeakTie(_)));
        // Away from weak cuts an exact solution certifies consistency
        // even at numerical rank loss. A sensitivity also requires uniqueness,
        // including on blocks where the selector is identically zero.
        // Newton must rule out a zero rcond even for an exact correction.
        if policy == RankPolicy::Strict
            && !require_rank
            && !weak_tie
            && rmax == 0.
            && pairs.iter().all(|&(i, _)| residual[i] == 0.)
        {
            continue;
        }
        let relative = if rmax == 0. { 0. } else { rmax / bmax };
        // For B=RAC the unknown is C^-1 x. Form R(b-Ax) from the
        // compensated original residual, never from rounded B times C^-1 x.
        work.resize(n, 0.);
        if !hit {
            certificate.original.clone_from(v);
            let mut norm = 0_f64;
            for j in 0..n {
                let mut sum = 0.;
                for s in pattern.column(j) {
                    v[s] *= scales.row_scale[pattern.row_idx[s]];
                    v[s] *= scales.col_scale[j];
                    sum += v[s].abs();
                }
                norm = norm.max(sum);
            }
            if factor.is_none() {
                *factor = Some(Box::new(GpLu::analyze(pattern)?));
            }
            let lu = factor.as_mut().unwrap();
            lu.load(v)?;
            certificate.norm = norm;
            certificate.rcond = if lu.factor_fresh_loaded().is_err() {
                0.
            } else {
                probe.resize(n, 0.);
                let inv = inverse_norm_1(probe, |z, transpose| {
                    if transpose {
                        lu.solve_transpose(z, work)
                    } else {
                        lu.solve(z, work)
                    }
                });
                (norm * inv).recip()
            };
        }
        let lu = factor.as_ref().unwrap();
        let (norm, rcond) = (certificate.norm, certificate.rcond);
        // A one-way load outside this block can prevent restoring its
        // common voltage. Only exempt nodes verified on the full stamp.
        let grounded = pairs.iter().all(|&(i, j)| {
            matches!(referenced[i], Reference::Restored { .. })
                && matches!(referenced[j], Reference::Restored { .. })
        });
        // A weakly tied island can follow an erroneous active voltage
        // exactly, leaving no residual on the island itself. Propagate the
        // signed residual of the whole block through the equilibrated LU.
        // Projecting the correction onto each island accounts for the actual
        // coupling without amplifying unrelated roundoff by the worst mode.
        let unresolved_cut = if !weak_tie {
            false
        } else if rcond <= 2. * crate::linear::rank_threshold(n) {
            true
        } else {
            #[derive(Default)]
            struct Island {
                residual_norm: f64,
                correction: f64,
                scale: f64,
            }
            for (k, &(i, _)) in pairs.iter().enumerate() {
                rhs[k] = residual[i] * scales.row_scale[k];
            }
            lu.solve(rhs, work);
            let mut block_max_scale = 0_f64;
            let mut islands = std::collections::BTreeMap::<_, Island>::new();
            for (k, &(i, j)) in pairs.iter().enumerate() {
                let scale = x[j].abs() / scales.col_scale[k];
                block_max_scale = block_max_scale.max(scale);
                if let Reference::WeakTie(root) = referenced[i] {
                    islands.entry(root).or_default().residual_norm +=
                        residual[i].abs() * scales.row_scale[k];
                }
                if let Reference::WeakTie(root) = referenced[j] {
                    let island = islands.entry(root).or_default();
                    island.scale += scale;
                    island.correction += rhs[k].abs();
                }
            }
            let floor = crate::linear::BACKWARD_LIMIT * block_max_scale;
            islands.values().any(|island| {
                // Retain the conservative local bound even if signed
                // residuals cancel in the computed correction.
                let drift = island.residual_norm / (norm * rcond);
                let limit = (crate::linear::RELATIVE_LIMIT * island.scale).max(floor);
                !drift.is_finite()
                    || !island.correction.is_finite()
                    || drift > limit
                    || island.correction > limit
            })
        };
        // Asymmetric device stamps cannot use reciprocal reference
        // restoration. A Newton correction can still be useful below
        // the rank threshold if the block is nonsingular and accurate.
        let rank_loss = !grounded && rcond <= crate::linear::rank_threshold(n);
        let reject_rank = match policy {
            RankPolicy::Strict => rank_loss,
            RankPolicy::NonlinearNewton | RankPolicy::InteriorNewton => {
                let accurate = !weak_tie && relative <= crate::linear::RELATIVE_LIMIT;
                !rcond.is_finite() || rcond <= 0. || (rank_loss && !accurate)
            }
        };
        if unresolved_cut
            || reject_rank
            || (rcond <= f64::EPSILON.sqrt() && relative > crate::linear::RELATIVE_LIMIT)
        {
            return Err(error(format!("singular matrix block (size={n}, MC64 rcond={rcond:e}, relative residual={relative:e})")));
        }
        // A failed or short-circuited verification never publishes new
        // factors. Rank policy and weak-cut tests run even on exact hits.
        certificate.valid = lu.valid && rcond.is_finite() && rcond > 0.;
    }
    Ok(())
}

fn inverse(order: &[usize]) -> Vec<usize> {
    let mut inv = vec![0; order.len()];
    for (k, &j) in order.iter().enumerate() {
        inv[j] = k;
    }
    inv
}

// Bound fill for *any* numeric row pivot sequence. In the bipartite graph
// of columns 0..=k and their incident rows, a column's entire elimination
// reach lies in its connected component. Each past pivot consumes one row.
// A future column can use pivot k only if it touches this component before
// step k. Counting its remaining input incidences bounds that row of U.
// Reserve capacity only; numeric factorization writes only actual fill.
fn fill_bounds(a: &CscPattern) -> Result<(usize, usize)> {
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let mut parent: Vec<_> = (0..a.n).collect();
    let mut free = vec![1usize; a.n];
    let mut future = vec![0usize; a.n];
    for &i in &a.row_idx {
        future[i] += 1;
    }
    let (mut l, mut u) = (0usize, 0usize);
    for k in 0..a.n {
        let rows = &a.row_idx[a.column(k)];
        let group = root(&mut parent, rows[0]);
        for &i in &rows[1..] {
            let other = root(&mut parent, i);
            if other != group {
                parent[other] = group;
                free[group] += free[other];
                future[group] += future[other];
            }
        }
        free[group] -= 1;
        future[group] -= rows.len();
        l = l
            .checked_add(free[group])
            .ok_or_else(|| error("L capacity overflow"))?;
        u = u
            .checked_add(future[group].min(a.n - 1 - k))
            .ok_or_else(|| error("U capacity overflow"))?;
    }
    Ok((l, u))
}

// Both numeric kernels use the same reach and pivot policy.
mod scalar {
    use crate::Complex64;
    use std::ops::{Div, Mul, SubAssign};

    pub trait Scalar:
        Copy + Default + Send + Div<Output = Self> + Mul<Output = Self> + SubAssign
    {
        const BLOCK_AMD: bool;
        fn abs(self) -> f64;
        fn is_finite(self) -> bool;
        fn same_bits(self, other: Self) -> bool;
        /// Return the column maximum and pivot ratio for an acceptable locked pivot.
        fn fixed_pivot(self, lower: impl Iterator<Item = Self>) -> Option<(f64, f64)>;
    }

    impl Scalar for f64 {
        const BLOCK_AMD: bool = true;

        fn abs(self) -> f64 {
            self.abs()
        }
        fn is_finite(self) -> bool {
            self.is_finite()
        }
        fn same_bits(self, other: Self) -> bool {
            self.to_bits() == other.to_bits()
        }
        #[inline]
        fn fixed_pivot(self, lower: impl Iterator<Item = Self>) -> Option<(f64, f64)> {
            let diag = self.abs();
            let max = super::max_abs(diag, lower);
            if !max.is_finite() || diag == 0. {
                return None;
            }
            // A column maximum passes and its ratio is exactly one.
            if diag == max {
                return Some((max, 1.));
            }
            super::passes_threshold(diag, max).then(|| (max, diag / max))
        }
    }

    impl Scalar for Complex64 {
        // Frequency-domain solves depend on the rounding of global AMD.
        const BLOCK_AMD: bool = false;

        fn abs(self) -> f64 {
            self.abs()
        }
        fn is_finite(self) -> bool {
            self.is_finite()
        }
        fn same_bits(self, other: Self) -> bool {
            self.re.to_bits() == other.re.to_bits() && self.im.to_bits() == other.im.to_bits()
        }
        fn fixed_pivot(self, lower: impl Iterator<Item = Self>) -> Option<(f64, f64)> {
            // Check components separately as even finite inputs can overflow hypot.
            let diag = self.abs();
            let mut max = diag;
            for v in lower {
                if !v.is_finite() {
                    return None;
                }
                max = max.max(v.abs());
            }
            (self.is_finite() && diag != 0. && super::passes_threshold(diag, max))
                .then(|| (max, diag / max))
        }
    }
}
use scalar::Scalar;
type Entry<T> = (usize, T);

struct Columns<T = f64> {
    ptr: Vec<usize>,
    entries: Vec<Entry<T>>,
}

impl<T> Columns<T> {
    fn new(n: usize, capacity: usize) -> Result<Self> {
        let mut entries = Vec::new();
        entries
            .try_reserve_exact(capacity)
            .map_err(|_| error("insufficient sparse factor capacity"))?;
        Ok(Self {
            ptr: vec![0; n + 1],
            entries,
        })
    }

    fn column(&self, k: usize) -> &[Entry<T>] {
        &self.entries[self.ptr[k]..self.ptr[k + 1]]
    }

    fn column_mut(&mut self, k: usize) -> &mut [Entry<T>] {
        &mut self.entries[self.ptr[k]..self.ptr[k + 1]]
    }

    fn finish(&mut self, k: usize) {
        self.ptr[k + 1] = self.entries.len();
    }
}

/// Immutable triangular solves. Retain the shared ordering and numeric
/// factors, releasing all scatter, pivot-search and refactor storage.
pub(crate) struct StoredLu(GpLu);

/// Sign only, without forming a potentially overflowing product.
pub(crate) fn determinant_sign(matrix: &Matrix) -> Result<i8> {
    let map = CscPattern::from_matrix(matrix)?;
    let mut values = vec![0.; matrix.nnz()];
    let rows = (0..matrix.dim()).flat_map(|i| matrix.row(i));
    for (slot, &(_, value)) in map.csr_to_csc.into_iter().zip(rows) {
        values[slot] = value;
    }
    let mut lu = GpLu::analyze(&map.pattern)?;
    lu.factor(&values)?;
    let mut negative = lu.u_diag.iter().filter(|v| v.is_sign_negative()).count();
    for perm in [
        &lu.symbolic.col_perm,
        &lu.symbolic.original_row,
        &lu.row_perm,
    ] {
        let mut visited = vec![false; perm.len()];
        for i in 0..perm.len() {
            if visited[i] {
                continue;
            }
            // A cycle of length k is k-1 transpositions.
            visited[i] = true;
            let mut j = perm[i];
            while j != i {
                visited[j] = true;
                negative += 1;
                j = perm[j];
            }
        }
    }
    Ok(if negative.is_multiple_of(2) { 1 } else { -1 })
}

impl GpLu {
    pub(crate) fn into_stored(mut self) -> StoredLu {
        self.values = Vec::new();
        self.pivot_ratio = Vec::new();
        self.check_pivot = Vec::new();
        self.lower_changed = Vec::new();
        self.x = Vec::new();
        self.mark = Vec::new();
        self.stack = Vec::new();
        self.reach = Vec::new();
        self.diagnostic = String::new();
        self.l.entries.shrink_to_fit();
        self.u.entries.shrink_to_fit();
        StoredLu(self)
    }
}

impl StoredLu {
    pub(crate) fn nnz(&self) -> usize {
        self.0.stats.nnz_l + self.0.stats.nnz_u
    }
    pub(crate) fn solve(&self, x: &mut [f64], work: &mut [f64]) {
        self.0.solve(x, work);
    }
    pub(crate) fn solve_transpose(&self, x: &mut [f64], work: &mut [f64]) {
        self.0.solve_transpose(x, work);
    }
}

pub type GpLu = GilbertPeierls<f64>;
pub type ComplexGpLu = GilbertPeierls<crate::Complex64>;

// Independent numeric workspaces on the same pattern share the matching,
// elimination order, CSC scatter map and initial factor capacities.
struct GpSymbolic {
    ordered: CscPattern,
    scatter: Vec<usize>,
    col_perm: Vec<usize>,
    // original_row[matched row coordinate] -> original RHS coordinate
    original_row: Vec<usize>,
    l_capacity: usize,
    u_capacity: usize,
}

pub struct GilbertPeierls<T> {
    fill_limit: usize,
    symbolic: Arc<GpSymbolic>,
    values: Vec<T>,
    // row_perm[pivot column] -> matched row coordinate
    row_perm: Vec<usize>,
    inv_row_perm: Vec<usize>,
    l: Columns<T>, // unit diagonal implicit; entries in matched row coordinates
    u: Columns<T>, // entries in pivot coordinates, in DFS triangular-solve order
    u_diag: Vec<T>,
    pivot_ratio: Vec<f64>,
    // A locked, off-diagonal pivot may no longer be the fresh-factor choice.
    check_pivot: Vec<bool>,
    lower_changed: Vec<bool>,
    x: Vec<T>,
    mark: Vec<usize>,
    stack: Vec<(usize, Range<usize>)>,
    reach: Vec<usize>,
    // AmsError owns its diagnostic. Reserve space before Newton iterations
    // so even a singular numeric repivot can return it without allocation.
    diagnostic: String,
    valid: bool,
    stats: LuStats,
}

/// Hager–Higham estimate of the inverse 1-norm. The callback applies the
/// inverse or its transpose in place, in the same coordinates as the norm.
pub(crate) fn inverse_norm_1(probe: &mut [f64], mut solve: impl FnMut(&mut [f64], bool)) -> f64 {
    let n = probe.len();
    if n == 0 {
        return 0.;
    }
    probe.fill(1. / n as f64);
    let mut estimate = 0.;
    let mut previous = None;
    for _ in 0..5 {
        solve(probe, false);
        let candidate = probe.iter().map(|v| v.abs()).sum::<f64>();
        if !candidate.is_finite() {
            return f64::INFINITY;
        }
        if candidate <= estimate {
            break;
        }
        estimate = candidate;
        for v in probe.iter_mut() {
            *v = if *v < 0. { -1. } else { 1. };
        }
        solve(probe, true);
        if probe.iter().any(|v| !v.is_finite()) {
            return f64::INFINITY;
        }
        let mut j = 0;
        for k in 1..n {
            if probe[k].abs() > probe[j].abs() {
                j = k;
            }
        }
        // dot(A⁻ᵀ sign(A⁻¹x), x) = ‖A⁻¹x‖₁.
        if previous == Some(j) || probe[j].abs() <= estimate {
            break;
        }
        probe.fill(0.);
        probe[j] = 1.;
        previous = Some(j);
    }
    if n > 1 {
        // Higham's final alternating probe guards against cancellation in
        // the uniform start. Its 1-norm is 3n/2.
        for (k, v) in probe.iter_mut().enumerate() {
            let magnitude = 1. + k as f64 / (n - 1) as f64;
            let normalized = magnitude * ((2. / 3.) / n as f64);
            *v = if k % 2 == 0 { normalized } else { -normalized };
        }
        solve(probe, false);
        let alternate = probe.iter().map(|v| v.abs()).sum::<f64>();
        if !alternate.is_finite() {
            return f64::INFINITY;
        }
        estimate = estimate.max(alternate);
    }
    estimate
}

impl GpLu {
    fn factor_fresh_loaded(&mut self) -> Result<()> {
        if !self.valid {
            return self.factor_loaded();
        }
        // Recompute every column, certifying the fresh pivot (including
        // ties). While the prefix agrees, U already holds the exact DFS
        // elimination order and L holds all remaining candidates.
        let _stage = crate::profiling::Stage::Factor.enter();
        self.valid = false;
        let mut ratio = 1_f64;
        for k in 0..self.symbolic.ordered.n {
            let Some(r) = self.fixed_column::<false>(k, true) else {
                self.factor_suffix::<false>(k, ratio)?;
                self.stats.refactor_repivot += 1;
                return Ok(());
            };
            ratio = ratio.min(r);
        }
        self.finish_factor(ratio);
        self.stats.refactor_repivot += 1;
        Ok(())
    }

    pub(crate) fn update_stage(&mut self, iter: usize, value: impl Fn(usize) -> f64) -> Result<()> {
        if !self.valid || iter == REPIVOT_ITER {
            for (slot, dst) in self.values.iter_mut().enumerate() {
                *dst = value(slot);
            }
            return self.factor_fresh_loaded();
        }
        self.update_fixed(iter, value)
    }

    // Only the permutation survives a static DC recovery. Recreate the
    // exact DFS order (including structural zeros) without choosing pivots.
    // Every column must then pass the fresh stage-entry pivot checks.
    fn resume_dc(&mut self, pivots: Vec<usize>, value: impl Fn(usize) -> f64) -> Result<()> {
        debug_assert!(!self.valid && self.l.entries.is_empty() && self.u.entries.is_empty());
        self.row_perm = pivots;
        for k in 0..self.row_perm.len() {
            self.dfs_reach(k);
            let pivot = self.row_perm[k];
            for &i in self.reach.iter().rev() {
                let p = self.inv_row_perm[i];
                if p != NONE {
                    self.u.entries.push((p, 0.));
                } else if i != pivot {
                    self.l.entries.push((i, 0.));
                }
            }
            self.inv_row_perm[pivot] = k;
            self.l.finish(k);
            self.u.finish(k);
        }
        self.check_pivot.fill(true);
        self.update_fixed(0, value)?;
        self.valid = true;
        self.stats.nnz_l = self.l.entries.len() + self.row_perm.len();
        self.stats.nnz_u = self.u.entries.len() + self.row_perm.len();
        Ok(())
    }

    fn update_fixed(&mut self, iter: usize, value: impl Fn(usize) -> f64) -> Result<()> {
        let mut ratio = 1_f64;
        let mut updated = 0;
        let mut any_lower_changed = false;
        for k in 0..self.symbolic.ordered.n {
            // Compare the fully assembled matrix, so integration coefficient
            // changes, wakeups, and speculative branches are all visible.
            let mut dirty = iter == 0 && self.check_pivot[k];
            for slot in self.symbolic.ordered.column(k) {
                let v = value(slot);
                dirty |= self.values[slot].to_bits() != v.to_bits();
                self.values[slot] = v;
            }
            // U's structural rows name every earlier L column read by k.
            // This is the dependency closure for the actual row permutation.
            // Adjacent DC biases often change only the RHS or a few late
            // columns. Skip the walk through fill until an L multiplier
            // actually changes. Stage-entry pivot checks still apply.
            if !dirty && any_lower_changed {
                dirty = self.u.column(k).iter().any(|&(p, _)| self.lower_changed[p]);
            }
            self.lower_changed[k] = false;
            if dirty {
                if self.fixed_column::<true>(k, iter == 0).is_none() {
                    // Earlier columns are already loaded; finish the input
                    // before discarding the partially updated factors.
                    for slot in self.symbolic.ordered.col_ptr[k + 1]..self.values.len() {
                        self.values[slot] = value(slot);
                    }
                    let _stage = crate::profiling::Stage::Factor.enter();
                    // Stage entry already certified the prefix. Within Newton
                    // only locked off-diagonals can disagree with a fresh
                    // search. Replay those columns in order until the first
                    // disagreement, keeping all certified L/U and DFS work.
                    let mut start = k;
                    if iter != 0 {
                        self.x.fill(0.); // discard the failed column's scatter
                        for p in 0..k {
                            if self.check_pivot[p] && self.fixed_column::<false>(p, true).is_none()
                            {
                                start = p;
                                ratio = self.pivot_ratio[..p].iter().copied().fold(1., f64::min);
                                break;
                            }
                        }
                    }
                    self.factor_suffix::<false>(start, ratio)?;
                    self.stats.repivots += 1;
                    self.stats.refactor_repivot += 1;
                    return Ok(());
                }
                any_lower_changed |= self.lower_changed[k];
                updated += 1;
            }
            ratio = ratio.min(self.pivot_ratio[k]);
        }
        self.stats.record_refactor(updated, self.symbolic.ordered.n);
        self.stats.updated_columns += updated;
        self.stats.min_pivot_ratio = ratio;
        Ok(())
    }
}

impl<T: Scalar> GilbertPeierls<T> {
    fn factor_loaded(&mut self) -> Result<()> {
        self.factor_with_pivots::<false>()
    }

    fn factor_with_pivots<const REQUIRE_MAX: bool>(&mut self) -> Result<()> {
        let _stage = crate::profiling::Stage::Factor.enter();
        self.factor_suffix::<REQUIRE_MAX>(0, 1.)
    }

    fn factor_suffix<const REQUIRE_MAX: bool>(
        &mut self,
        start: usize,
        mut ratio: f64,
    ) -> Result<()> {
        self.valid = false;
        self.check_pivot[start..].fill(false);
        // Re-arm the diagnostic after a caller recovered from a failed factor.
        self.diagnostic.reserve(80);
        self.l.entries.truncate(self.l.ptr[start]);
        self.u.entries.truncate(self.u.ptr[start]);
        if start == 0 {
            self.inv_row_perm.fill(NONE);
        } else {
            for &i in &self.row_perm[start..] {
                self.inv_row_perm[i] = NONE;
            }
        }
        // A failed fixed column can leave scattered values behind.
        self.mark.fill(NONE);
        self.x.fill(T::default());
        for k in start..self.symbolic.ordered.n {
            match self.factor_column::<REQUIRE_MAX>(k) {
                Ok(r) => {
                    self.pivot_ratio[k] = r;
                    ratio = ratio.min(r);
                }
                Err(reason) => {
                    let mut message = std::mem::take(&mut self.diagnostic);
                    write!(message, "{reason} at ordered column {k}").unwrap();
                    return Err(error(message));
                }
            }
            if self.l.entries.len() + self.u.entries.len() + self.symbolic.ordered.n
                > self.fill_limit
            {
                return Err(error("pivoted LU fill exceeds storage budget"));
            }
        }
        self.finish_factor(ratio);
        Ok(())
    }

    fn finish_factor(&mut self, ratio: f64) {
        self.valid = true;
        self.stats.factor_calls += 1;
        self.stats.min_pivot_ratio = ratio;
        self.stats.nnz_l = self.l.entries.len() + self.symbolic.ordered.n;
        self.stats.nnz_u = self.u.entries.len() + self.symbolic.ordered.n;
    }
}

impl<T: Scalar> GilbertPeierls<T> {
    /// Solve Aᵀ y = b using the current numeric factors and caller-owned scratch.
    pub fn solve_transpose(&self, rhs: &mut [T], work: &mut [T]) {
        assert!(self.valid, "solve requires a successful factorization");
        let n = self.symbolic.ordered.n;
        assert_eq!(rhs.len(), n);
        assert_eq!(work.len(), n);

        // Each stored column is a row of the transpose. Gather Qᵀ b as we
        // solve Uᵀ z = Qᵀ b; U stores its diagonal separately.
        for k in 0..n {
            let mut v = rhs[self.symbolic.col_perm[k]];
            for &(j, u) in self.u.column(k) {
                v -= u * work[j];
            }
            work[k] = v / self.u_diag[k];
        }
        // L has unit diagonal and stores row indices before numeric pivoting.
        // Scatter Pᵀ w through both the pivot permutation and the row matching.
        for k in (0..n).rev() {
            let mut v = work[k];
            for &(i, l) in self.l.column(k) {
                v -= l * work[self.inv_row_perm[i]];
            }
            work[k] = v;
            rhs[self.symbolic.original_row[self.row_perm[k]]] = v;
        }
    }
}

impl<T: Scalar> GilbertPeierls<T> {
    // DFS on pivot row -> rows of its L column; reverse postorder is the
    // triangular solve schedule. Unpivoted rows are leaves, including zeros.
    fn dfs_reach(&mut self, k: usize) {
        self.reach.clear();
        for slot in self.symbolic.ordered.column(k).rev() {
            let start = self.symbolic.ordered.row_idx[slot];
            if self.mark[start] == k {
                continue;
            }
            self.visit(start, k);
            while let Some((row, edges)) = self.stack.last_mut() {
                if let Some(edge) = edges.next() {
                    let next = self.l.entries[edge].0;
                    if self.mark[next] != k {
                        self.visit(next, k);
                    }
                } else {
                    self.reach.push(*row);
                    self.stack.pop();
                }
            }
        }
    }

    fn visit(&mut self, row: usize, k: usize) {
        self.mark[row] = k;
        let p = self.inv_row_perm[row];
        let edges = if p == NONE {
            0..0
        } else {
            self.l.ptr[p]..self.l.ptr[p + 1]
        };
        self.stack.push((row, edges));
    }

    fn load(&mut self, values: &[T]) -> Result<()> {
        if values.len() != self.symbolic.scatter.len() {
            return Err(error("wrong CSC value count"));
        }
        scatter_csr_values(values, &self.symbolic.scatter, &mut self.values);
        Ok(())
    }

    fn scatter_column(&mut self, k: usize) {
        let range = self.symbolic.ordered.column(k);
        for (&row, &v) in self.symbolic.ordered.row_idx[range.clone()]
            .iter()
            .zip(&self.values[range])
        {
            self.x[row] = v;
        }
    }

    fn factor_column<const REQUIRE_MAX: bool>(
        &mut self,
        k: usize,
    ) -> std::result::Result<f64, &'static str> {
        self.dfs_reach(k);
        self.scatter_column(k);
        let mut best = NONE;
        let mut max = 0.;
        for &i in self.reach.iter().rev() {
            let v = self.x[i];
            if !v.is_finite() {
                return Err("non-finite sparse factor entry");
            }
            let p = self.inv_row_perm[i];
            if p != NONE {
                self.u.entries.push((p, v));
                update(&mut self.x, self.l.column(p), v);
                self.x[i] = T::default();
            } else if best == NONE
                || v.abs() > max
                || (v.abs() == max
                    && self.symbolic.original_row[i] < self.symbolic.original_row[best])
            {
                best = i;
                max = v.abs();
            }
        }
        if max == 0. {
            return Err("singular sparse pivot");
        }
        let pivot = if self.inv_row_perm[k] == NONE
            && healthy(self.x[k], max)
            && (!REQUIRE_MAX || self.x[k].abs() == max)
        {
            k
        } else {
            best
        };
        let diag = self.x[pivot];
        self.u_diag[k] = diag;
        self.inv_row_perm[pivot] = k;
        self.row_perm[k] = pivot;
        self.x[pivot] = T::default();
        for &i in self.reach.iter().rev() {
            if self.inv_row_perm[i] == NONE {
                self.l
                    .entries
                    .push((i, std::mem::take(&mut self.x[i]) / diag));
            }
        }
        self.l.finish(k);
        self.u.finish(k);
        Ok(diag.abs() / max)
    }

    fn fixed_column<const PARTIAL: bool>(&mut self, k: usize, stage_entry: bool) -> Option<f64> {
        self.scatter_column(k);
        // The U slots themselves encode the original topological schedule.
        for (p, u) in self.u.column_mut(k) {
            *u = std::mem::take(&mut self.x[self.row_perm[*p]]);
            if !u.is_finite() {
                return None;
            }
            update(&mut self.x, self.l.column(*p), *u);
        }
        let pivot = self.row_perm[k];
        let diag = std::mem::take(&mut self.x[pivot]);
        let (max, ratio) = diag.fixed_pivot(self.l.column(k).iter().map(|&(i, _)| self.x[i]))?;
        if stage_entry && pivot != k {
            // Fresh factor prefers an available, healthy matched diagonal.
            // Otherwise it takes the largest candidate, ties by original row.
            if (self.inv_row_perm[k] > k && healthy(self.x[k], max))
                || diag.abs() != max
                || self.l.column(k).iter().any(|&(i, _)| {
                    self.x[i].abs() == max
                        && self.symbolic.original_row[i] < self.symbolic.original_row[pivot]
                })
            {
                return None;
            }
        }
        self.check_pivot[k] = !stage_entry && pivot != k;
        self.u_diag[k] = diag;
        let mut changed = false;
        for (i, l) in self.l.column_mut(k) {
            let value = std::mem::take(&mut self.x[*i]) / diag;
            if PARTIAL {
                changed |= !l.same_bits(value);
            }
            *l = value;
        }
        if PARTIAL {
            self.lower_changed[k] = changed;
        }
        self.pivot_ratio[k] = ratio;
        Some(ratio)
    }
}

// A large floating reactance and a small shunt share a diagonal entry.
// Retain the rounding error of the frequency stamp as well as the LU
// residual, even when the two stamped susceptances round to the same value.
pub(crate) struct NoiseFactor<'a> {
    pub lu: &'a ComplexGpLu,
    tail: Vec<Complex64>,
}

impl NoiseFactor<'_> {
    pub(crate) fn needs_refinement(&self) -> bool {
        !self.tail.is_empty()
    }

    pub(crate) fn refined_adjoint(
        &self,
        rhs: &[Complex64],
        work: &mut [Complex64],
    ) -> Result<Vec<ComplexSum>> {
        let mut scratch = NoiseAdjointScratch::new(rhs.len());
        self.lu.refined_adjoint_into(
            &self.tail,
            rhs,
            work,
            &mut scratch.correction,
            &mut scratch.h,
        )?;
        Ok(scratch.h)
    }
}

pub(crate) struct NoiseAdjointScratch {
    correction: Vec<Complex64>,
    h: Vec<ComplexSum>,
    tail: Vec<Complex64>,
}

impl NoiseAdjointScratch {
    pub(crate) fn new(n: usize) -> Self {
        Self {
            correction: vec![Complex64::default(); n],
            h: vec![ComplexSum::default(); n],
            tail: Vec::new(),
        }
    }

    pub(crate) fn solve(
        &mut self,
        lu: &ComplexGpLu,
        tails: impl ExactSizeIterator<Item = Complex64>,
        rhs: &[Complex64],
        work: &mut [Complex64],
    ) -> Result<&[ComplexSum]> {
        self.solve_with_refinement(lu, tails, rhs, work, false)
    }

    pub(crate) fn solve_with_refinement(
        &mut self,
        lu: &ComplexGpLu,
        tails: impl ExactSizeIterator<Item = Complex64>,
        rhs: &[Complex64],
        work: &mut [Complex64],
        force: bool,
    ) -> Result<&[ComplexSum]> {
        lu.fill_noise_tail(tails, &mut self.tail, force);
        lu.refined_adjoint_into(&self.tail, rhs, work, &mut self.correction, &mut self.h)?;
        Ok(&self.h)
    }
}

impl ComplexGpLu {
    // HB retains the unfactored stamp in permuted CSC order already. Check
    // both words after wave and probe assembly, including signed zero. On
    // any change repeat the full pivot search for fresh-factor rounding.
    pub(crate) fn factor_if_changed(&mut self, values: &[Complex64]) -> Result<()> {
        if self.valid
            && values.len() == self.symbolic.scatter.len()
            && values.iter().zip(&self.symbolic.scatter).all(|(z, &slot)| {
                let old = self.values[slot];
                z.re.to_bits() == old.re.to_bits() && z.im.to_bits() == old.im.to_bits()
            })
        {
            return Ok(());
        }
        self.factor(values)
    }

    // Refine against the stored, unfactored CSC columns. Noise readouts
    // need the correction even when adding it to a node would round it away.
    fn refined_adjoint_into(
        &self,
        tails: &[Complex64],
        rhs: &[Complex64],
        work: &mut [Complex64],
        correction: &mut [Complex64],
        h: &mut [ComplexSum],
    ) -> Result<()> {
        correction.copy_from_slice(rhs);
        self.solve_transpose(correction, work);
        // Reset both words, even when the previous point needed refinement.
        for (x, &z) in h.iter_mut().zip(correction.iter()) {
            *x = ComplexSum::from(z);
        }
        if tails.is_empty() {
            return Ok(());
        }
        for _ in 0..3 {
            for (k, &j) in self.symbolic.col_perm.iter().enumerate() {
                let mut residual = ComplexSum::from(rhs[j]);
                for slot in self.symbolic.ordered.column(k) {
                    let x = h[self.symbolic.original_row[self.symbolic.ordered.row_idx[slot]]];
                    let a = self.values[slot] * -1.;
                    residual.add_scaled(x, a);
                    let tail = tails[slot];
                    if tail != Complex64::default() {
                        residual.add_scaled(x, tail * -1.);
                    }
                }
                correction[j] = residual.value();
            }
            self.solve_transpose(correction, work);
            let mut converged = true;
            for (x, &d) in h.iter_mut().zip(correction.iter()) {
                converged &= d.abs() <= f64::EPSILON * x.value().abs();
                x.add(d);
                if !x.value().is_finite() {
                    return Err(error("non-finite noise adjoint"));
                }
            }
            if converged {
                break;
            }
        }
        Ok(())
    }

    // A new sweep chunk must start with the same pivot search as a fresh LU.
    // Retain the allocated columns and scratch, even after a growth repivot.
    pub(crate) fn start_frequency_chunk(&mut self) {
        self.valid = false;
    }

    // A floating reactance or a near resonance can leave a pivot far
    // smaller than the column it eliminates. Check in column units, since
    // voltage and KCL rows can have very different physical scales. Keep
    // the direct solve's rounding unless at least eight bits are at risk.
    fn needs_noise_refinement(&self) -> bool {
        const GROWTH: f64 = 256.;
        self.u_diag.iter().enumerate().any(|(k, pivot)| {
            let scale = self.values[self.symbolic.ordered.column(k)]
                .iter()
                .fold(0_f64, |m, a| m.max(a.abs()));
            let p = pivot.abs();
            p * GROWTH < scale
                || p > scale * GROWTH
                || self
                    .u
                    .column(k)
                    .iter()
                    .any(|&(_, u)| u.abs() > p.min(scale) * GROWTH)
        })
    }

    pub(crate) fn noise_factor(
        &self,
        tails: impl ExactSizeIterator<Item = Complex64>,
    ) -> NoiseFactor<'_> {
        let mut tail = Vec::new();
        self.fill_noise_tail(tails, &mut tail, false);
        NoiseFactor { lu: self, tail }
    }

    fn fill_noise_tail(
        &self,
        tails: impl ExactSizeIterator<Item = Complex64>,
        low: &mut Vec<Complex64>,
        force: bool,
    ) {
        assert_eq!(tails.len(), self.symbolic.scatter.len());
        if !force && !self.needs_noise_refinement() {
            low.clear();
            return;
        }
        low.resize(tails.len(), Complex64::default());
        for (&slot, tail) in self.symbolic.scatter.iter().zip(tails) {
            low[slot] = tail;
        }
    }

    // The matched diagonal may be a locally acceptable pivot through an
    // entire gain loop while the last U column grows exponentially. Check
    // growth against each original column (MNA columns have different units)
    // before using the factors for any forward or transpose sweep readout.
    pub(crate) fn factor_frequency(&mut self, values: &[crate::Complex64]) -> Result<()> {
        let result = if self.valid {
            self.refactor(values).map(|_| ())
        } else {
            self.factor(values)
        };
        if result.is_err() {
            // Growth may already have overflowed. Revalidate the input
            // before retrying in case the failure was in load itself.
            self.load(values)?;
        } else if self.stats.min_pivot_ratio == 1. || !self.excessive_growth() {
            return Ok(());
        }
        self.factor_with_pivots::<true>()?;
        self.stats.repivots += 1;
        self.stats.refactor_repivot += 1;
        Ok(())
    }

    fn excessive_growth(&self) -> bool {
        const GROWTH: f64 = crate::linear::BACKWARD_LIMIT / f64::EPSILON;
        (0..self.symbolic.ordered.n).any(|k| {
            let input = &self.values[self.symbolic.ordered.column(k)];
            let pivot = self.u_diag[k];
            let upper = self.u.column(k);
            // max(|re|, |im|) <= hypot(re, im) <= |re| + |im|.
            // Leave a factor of two for rounding. Zero, overflow, nonfinite
            // data and anything near the boundary take the original test.
            let mut lower = 0_f64;
            for &a in input {
                if !a.is_finite() {
                    lower = f64::NAN;
                    break;
                }
                lower = lower.max(a.re.abs()).max(a.im.abs());
            }
            let bound = lower * GROWTH;
            let small = |z: Complex64| z.re.abs() + z.im.abs() < bound * 0.5;
            if bound.is_finite() && small(pivot) && upper.iter().all(|&(_, u)| small(u)) {
                return false;
            }

            let scale = input.iter().fold(0_f64, |m, a| m.max(a.abs()));
            // Repivot before growth can amplify roundoff past the
            // backward-error budget. Leave well-scaled factors unchanged.
            let limit = scale * GROWTH;
            pivot.abs() > limit || upper.iter().any(|&(_, u)| u.abs() > limit)
        })
    }
}

// For a weakly grounded resistor pair with branch g and shunt t, the
// final pivot is about t while rcond is about t/(4g). Let the block
// check decide rank throughout that gap, regardless of the pivot order.
fn pivot_warning_threshold(n: usize) -> f64 {
    4. * crate::linear::rank_threshold(n)
}

impl GpLu {
    // The pivoted fallback stores the original unscaled matrix. Follow
    // both row permutations just as in substitute, using absolute values
    // to bound all RHS satisfying |b| <= scales in a single pass.
    fn schur_pivot_margin(&self, scales: &[f64], limit: f64, work: &mut [f64]) -> bool {
        for (v, &i) in work.iter_mut().zip(&self.row_perm) {
            *v = scales[self.symbolic.original_row[i]].abs();
        }
        for k in 0..work.len() {
            let v = work[k];
            for &(i, l) in self.l.column(k) {
                work[self.inv_row_perm[i]] += l.abs() * v;
            }
        }
        for k in (0..work.len()).rev() {
            let pivot = self.u_diag[k].abs();
            let bound = work[k] / pivot;
            if !pivot.is_normal() || !bound.is_finite() || bound >= limit {
                return false;
            }
            for &(i, u) in self.u.column(k) {
                work[i] += u.abs() * bound;
            }
        }
        true
    }

    // A pivot may be healthy relative to the *remaining* column even
    // when elimination cancelled every significant bit of that column.
    fn rank_warning(&self, n: usize) -> bool {
        self.u_diag.iter().enumerate().any(|(k, p)| {
            self.u
                .column(k)
                .iter()
                .any(|&(_, u)| p.abs() <= pivot_warning_threshold(n) * u.abs())
        })
    }

    /// Solve in original coordinates and return componentwise backward error
    /// max_i |b-Ax|_i / (|b|+|A||x|)_i. Return infinity for an inconsistent
    /// numerically singular block after refinement. All RHS and
    /// work vectors have length n.
    pub fn solve_with_refinement(
        &self,
        orig_pattern: &CscPattern,
        orig_values: &[f64],
        rhs: &[f64],
        x: &mut [f64],
        work: &mut [f64],
        residual: &mut [f64],
    ) -> f64 {
        self.solve_refined(
            orig_pattern,
            orig_values,
            rhs,
            x,
            work,
            residual,
            RankPolicy::Strict,
        )
    }

    // The same numeric factor can serve Newton and strict solves.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn solve_refined(
        &self,
        orig_pattern: &CscPattern,
        orig_values: &[f64],
        rhs: &[f64],
        x: &mut [f64],
        work: &mut [f64],
        residual: &mut [f64],
        policy: RankPolicy,
    ) -> f64 {
        assert_eq!(orig_pattern.n, self.symbolic.ordered.n);
        assert_eq!(orig_values.len(), orig_pattern.row_idx.len());
        assert_eq!(residual.len(), self.symbolic.ordered.n);
        let warning = self.rank_warning(orig_pattern.n)
            || orig_pattern.weak_reference_warning(orig_values, work, residual);
        x.copy_from_slice(rhs);
        self.solve(x, work);
        for step in 0..=2 {
            // Reuse the scratch vector for compensation, row maxima and
            // backward-error scales in turn. Keep repeated solves allocation-free.
            residual.copy_from_slice(rhs);
            work.fill(0.);
            for (j, &value) in x.iter().enumerate() {
                for slot in orig_pattern.column(j) {
                    let i = orig_pattern.row_idx[slot];
                    let a = -orig_values[slot];
                    let term = a * value;
                    let (sum, tail) = crate::linear::two_sum(residual[i], term);
                    work[i] += tail + a.mul_add(value, -term);
                    residual[i] = sum;
                }
            }
            for (r, &tail) in residual.iter_mut().zip(work.iter()) {
                *r += tail;
            }
            work.fill(0.);
            for (&i, &a) in orig_pattern.row_idx.iter().zip(orig_values) {
                work[i] = work[i].max(a.abs());
            }
            let mut scaled_rhs = 0_f64;
            let mut scaled_residual = 0_f64;
            for ((max, &r), &b) in work.iter_mut().zip(residual.iter()).zip(rhs) {
                let d = crate::linear::row_divisor(*max);
                scaled_rhs = scaled_rhs.max(crate::linear::scaled_magnitude(b, b.abs() / d));
                scaled_residual =
                    scaled_residual.max(crate::linear::scaled_magnitude(r, r.abs() / d));
                *max = b.abs();
            }
            let excessive =
                scaled_rhs > 0. && scaled_residual > crate::linear::RELATIVE_LIMIT * scaled_rhs;
            for (j, &value) in x.iter().enumerate() {
                for slot in orig_pattern.column(j) {
                    work[orig_pattern.row_idx[slot]] += (orig_values[slot] * value).abs();
                }
            }
            let mut eta = 0_f64;
            for (&r, &scale) in residual.iter().zip(work.iter()) {
                if !r.is_finite() || !scale.is_finite() {
                    return f64::INFINITY;
                }
                if scale > crate::linear::ETA_FLOOR {
                    eta = eta.max(r.abs() / scale);
                }
            }
            let retry = warning && step == 0 && eta > 0.;
            if step == 2 || (!retry && eta <= 1e-13 && !excessive) {
                if excessive || warning {
                    let mut live = Matrix::new(orig_pattern.n);
                    for j in 0..orig_pattern.n {
                        for s in orig_pattern.column(j) {
                            live.add(orig_pattern.row_idx[s], j, orig_values[s]);
                        }
                    }
                    // A weak reference may require a common voltage
                    // correction. Return the error of the corrected solution.
                    return crate::linear::verify_refined(
                        &live,
                        rhs,
                        x,
                        residual,
                        None,
                        policy,
                        1,
                        |r| {
                            let mut d = r.to_vec();
                            self.solve(&mut d, work);
                            Ok(d)
                        },
                    )
                    .unwrap_or(f64::INFINITY);
                }
                return eta;
            }
            self.solve(residual, work);
            for (v, &d) in x.iter_mut().zip(residual.iter()) {
                *v += d;
            }
        }
        unreachable!()
    }
}

fn healthy<T: Scalar>(diag: T, max: f64) -> bool {
    let magnitude = diag.abs();
    diag.is_finite() && magnitude != 0. && passes_threshold(magnitude, max)
}

fn passes_threshold(magnitude: f64, max: f64) -> bool {
    // Comparing the rounded ratio against PIVOT_TOL can change a boundary decision.
    magnitude >= PIVOT_TOL * max
}

// Magnitudes sort by unsigned IEEE bits. Infinities and all NaNs sort
// above every finite magnitude, so one final check covers the entire scan.
#[inline]
pub(crate) fn max_abs(initial: f64, values: impl Iterator<Item = f64>) -> f64 {
    f64::from_bits(values.fold(initial.abs().to_bits(), |m, v| m.max(v.abs().to_bits())))
}

// HELIX stores off-block couplings separately, so a one-entry factor
// column is a BTF singleton. Its matched pivot is the entire column
// maximum, even for a subnormal. Zero ratio requests a fresh pivot search.
#[inline]
fn factor_singleton(dst: &mut f64, diag: f64) -> f64 {
    *dst = diag;
    if diag.is_finite() && diag != 0. {
        1.
    } else {
        0.
    }
}

// Only normalized L entries feed later columns. Keep the common one-
// and two-rail cases in registers, including the sign of a zero. Longer
// columns conservatively propagate without copying the previous factor.
#[inline]
fn short_lower(lower: &[f64]) -> Option<[u64; 2]> {
    match lower {
        [] => Some([0; 2]),
        [a] => Some([a.to_bits(), 0]),
        [a, b] => Some([a.to_bits(), b.to_bits()]),
        _ => None,
    }
}

// Both HELIX schedules use a zero ratio to request a fresh pivot search.
#[inline]
fn normalize_lower(diag: f64, lower: &mut [f64]) -> f64 {
    let Some((_, ratio)) = diag.fixed_pivot(lower.iter().copied()) else {
        return 0.;
    };
    for v in lower {
        *v /= diag;
    }
    ratio
}

fn update<T: Scalar>(x: &mut [T], lower: &[Entry<T>], u: T) {
    for &(i, l) in lower {
        x[i] -= l * u;
    }
}

impl<T: Scalar> GilbertPeierls<T> {
    pub(crate) fn new_workspace(&self) -> Result<Self> {
        Self::from_symbolic(Arc::clone(&self.symbolic))
    }

    fn from_symbolic(symbolic: Arc<GpSymbolic>) -> Result<Self> {
        let n = symbolic.ordered.n;
        Ok(Self {
            fill_limit: usize::MAX,
            values: vec![T::default(); symbolic.scatter.len()],
            l: Columns::new(n, symbolic.l_capacity)?,
            u: Columns::new(n, symbolic.u_capacity)?,
            symbolic,
            row_perm: vec![NONE; n],
            inv_row_perm: vec![NONE; n],
            u_diag: vec![T::default(); n],
            pivot_ratio: vec![0.; n],
            check_pivot: vec![false; n],
            lower_changed: vec![false; n],
            x: vec![T::default(); n],
            mark: vec![NONE; n],
            stack: Vec::with_capacity(n),
            reach: Vec::with_capacity(n),
            diagnostic: String::with_capacity(80),
            valid: false,
            stats: LuStats::default(),
        })
    }
}

impl<T: Scalar> SparseLuBackend<T> for GilbertPeierls<T> {
    fn analyze(pattern: &CscPattern) -> Result<Self> {
        let n = pattern.n;
        check_offsets(n, &pattern.col_ptr, pattern.row_idx.len())?;
        let mut sorted = pattern.clone();
        for j in 0..n {
            let rows = &mut sorted.row_idx[pattern.column(j)];
            rows.sort_unstable();
            if rows.last().is_some_and(|&i| i >= n) || rows.windows(2).any(|r| r[0] == r[1]) {
                return Err(error("out-of-range or duplicate CSC row"));
            }
        }
        let matched = matching(&sorted)?;
        // Keep the fallback symbolic. A later transient stamp can have
        // very different magnitudes from the DC matrix on this pattern.
        let col_perm = if T::BLOCK_AMD {
            ordering::btf_amd(&sorted, &matched).0
        } else {
            ordering::amd(&sorted, &matched)
        };
        let original_row: Vec<_> = col_perm.iter().map(|&j| matched[j]).collect();
        let row_order = inverse(&original_row);
        let slots = pattern.row_idx.len();
        let mut scatter = vec![0; slots];
        let mut ordered = CscPattern {
            n,
            col_ptr: vec![0],
            row_idx: Vec::with_capacity(slots),
        };
        let mut column = Vec::new();
        for &j in &col_perm {
            column.clear();
            column.extend(
                pattern
                    .column(j)
                    .map(|s| (row_order[pattern.row_idx[s]], s)),
            );
            column.sort_unstable();
            for &(i, src) in &column {
                scatter[src] = ordered.row_idx.len();
                ordered.row_idx.push(i);
            }
            ordered.col_ptr.push(ordered.row_idx.len());
        }
        // Preserve a no-allocation repivot for small matrices. On large
        // connected patterns the arbitrary-pivot bound can be quadratic.
        let (l, u) = if n <= 256 {
            fill_bounds(&ordered)?
        } else {
            (slots, slots)
        };
        Self::from_symbolic(Arc::new(GpSymbolic {
            ordered,
            scatter,
            col_perm,
            original_row,
            l_capacity: l,
            u_capacity: u,
        }))
    }

    fn factor(&mut self, values: &[T]) -> Result<()> {
        self.load(values)?;
        self.factor_loaded()
    }

    fn refactor(&mut self, values: &[T]) -> Result<RefactorStatus> {
        if !self.valid {
            return Err(error("refactor requires a successful factorization"));
        }
        self.load(values)?;
        let mut ratio = 1_f64;
        for k in 0..self.symbolic.ordered.n {
            let Some(r) = self.fixed_column::<false>(k, false) else {
                // The failed update changed only the factors and workspace.
                self.factor_loaded()?;
                self.stats.repivots += 1;
                self.stats.refactor_repivot += 1;
                return Ok(RefactorStatus::Repivoted);
            };
            ratio = ratio.min(r);
        }
        self.stats.min_pivot_ratio = ratio;
        self.stats
            .record_refactor(self.symbolic.ordered.n as u64, self.symbolic.ordered.n);
        Ok(RefactorStatus::Reused)
    }

    fn solve(&self, rhs: &mut [T], work: &mut [T]) {
        self.gather_rhs(rhs, work);
        self.substitute(work, rhs);
    }

    fn stats(&self) -> LuStats {
        self.stats
    }
}

impl<T: Scalar> GilbertPeierls<T> {
    // HELIX can gather a separate Newton RHS directly on a pivoted retry.
    fn gather_rhs(&self, rhs: &[T], work: &mut [T]) {
        assert!(self.valid, "solve requires a successful factorization");
        let n = self.symbolic.ordered.n;
        assert_eq!(rhs.len(), n);
        assert_eq!(work.len(), n);
        for (k, &i) in self.row_perm.iter().enumerate() {
            work[k] = rhs[self.symbolic.original_row[i]];
        }
    }

    fn substitute(&self, work: &mut [T], out: &mut [T]) {
        let n = work.len();
        for k in 0..n {
            let v = work[k];
            for &(i, l) in self.l.column(k) {
                work[self.inv_row_perm[i]] -= l * v;
            }
        }
        for k in (0..n).rev() {
            let v = work[k] / self.u_diag[k];
            out[self.symbolic.col_perm[k]] = v;
            for &(j, u) in self.u.column(k) {
                work[j] -= u * v;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn large_verification_reuses_symbolics_but_rechecks_graph_and_pivots() -> Result<()> {
        const N: usize = 7101;
        let stamp = |other, v: f64| {
            let mut a = Matrix::new(N);
            for i in 0..N {
                a.add(i, i, 1.);
            }
            for (i, j) in [(0, other), (42, 43)] {
                a.add(i, j, -v);
                a.add(j, i, -1.);
            }
            a.freeze();
            a
        };
        let zero = vec![0.; N];
        let refs = vec![crate::linear::Reference::Ordinary; N];
        let verify =
            |a: &Matrix| verify_blocks(a, &zero, &zero, &zero, &refs, true, RankPolicy::Strict);
        let plans = || {
            let scratch = VERIFICATION.take().unwrap();
            let result = scratch
                .blocks
                .as_ref()
                .unwrap()
                .iter()
                .map(|block| block.factor.as_ref().unwrap().symbolic.clone())
                .collect::<Vec<_>>();
            VERIFICATION.set(Some(scratch));
            result
        };
        let a = stamp(1, 0.5);
        verify(&a)?;
        let first = plans();
        assert_eq!(first.len(), 2);
        assert!(!reciprocal_rows(&a)[0]);
        let singular = stamp(1, 1.);
        assert!(reciprocal_rows(&singular)[0]);
        assert!(verify(&singular).is_err());
        verify(&stamp(1, 0.75))?;
        assert!(first.iter().zip(plans()).all(|(a, b)| Arc::ptr_eq(a, &b)));
        // Same dimension and nnz, but the first edge now ends at row 2.
        verify(&stamp(2, 0.5))?;
        assert!(first.iter().zip(plans()).all(|(a, b)| !Arc::ptr_eq(a, &b)));
        let mut changed = stamp(2, 0.5);
        changed.add(0, 2, 0.5);
        assert_eq!(changed.get(0, 2), 0.);
        assert!(!reciprocal_rows(&changed)[2]);
        Ok(())
    }

    #[test]
    fn block_certificates_check_every_coefficient_and_revisit_weak_ties() -> Result<()> {
        use crate::linear::Reference;
        let mut a = Matrix::new(2);
        for i in 0..2 {
            a.add(i, i, 2.);
            a.add(i, 1 - i, -1.);
        }
        a.freeze();
        let verify = |a: &Matrix, refs: &[Reference], r: &[f64]| {
            verify_blocks(a, &[1.; 2], &[0.; 2], r, refs, true, RankPolicy::Strict)
        };
        let hits =
            |a: &Matrix| with_verification(a, |s| s.blocks.as_ref().unwrap()[0].certificate.hits);
        let ordinary = [Reference::Ordinary; 2];
        verify(&a, &ordinary, &[0.; 2])?;
        let before = hits(&a);
        verify(&a, &ordinary, &[0.; 2])?;
        assert_eq!(hits(&a), before + 1);
        for (i, j) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
            let value = a.checked_entry_mut(i, j).unwrap();
            *value = value.next_up();
            verify(&a, &ordinary, &[0.; 2])?;
            assert_eq!(hits(&a), before + 1);
        }
        assert!(verify(&a, &[Reference::WeakTie(0); 2], &[0.25, 0.]).is_err());
        assert_eq!(hits(&a), before + 2);
        Ok(())
    }

    #[test]
    fn parallel_verification_keeps_first_btf_failure() -> Result<()> {
        use crate::linear::Reference;
        const N: usize = 2560;
        let mut a = Matrix::new(N);
        for i in 0..N {
            a.add(i, i, 2.);
            a.add(i, i ^ 1, -1.);
        }
        a.freeze();
        let b = vec![1.; N];
        let zero = vec![0.; N];
        let refs = vec![Reference::WeakTie(0); N];
        let verify = |workers, r: &[f64]| {
            verify_blocks_with_workers(&a, &b, &zero, r, &refs, true, RankPolicy::Strict, workers)
        };
        let blocks = dc_blocks(&a)?;
        let mut r = zero.clone();
        r[blocks[0][0].0] = 0.125;
        let first = verify(1, &r).unwrap_err();
        r[blocks.last().unwrap()[0].0] = 0.75;
        for workers in [1, 12, 20] {
            VERIFICATION.take();
            verify(workers, &zero)?;
            assert_eq!(with_verification(&a, |s| s.lanes.len()), workers);
            assert_eq!(verify(workers, &r).unwrap_err(), first);
            verify(workers, &zero)?;
        }
        Ok(())
    }

    #[test]
    fn stamp_comparison_checks_every_lane_and_tail_bit() {
        let mut a = [0.; 35];
        a[19] = f64::from_bits(f64::NAN.to_bits() + 1);
        assert!(same_stamp(&a, &a));
        assert!(!same_stamp(&a, &a[..34]));
        for i in 0..a.len() {
            let mut b = a;
            b[i] = if i == 19 { f64::NAN } else { -0. };
            assert!(!same_stamp(&a, &b), "slot {i}");
        }
    }

    #[test]
    fn gp_orders_diagonal_blocks_before_eliminating_their_couplings() -> Result<()> {
        // Column 0 connects two dense blocks. Global AMD eliminates it
        // first, introducing a fill entry at (6, 3). BTF avoids that fill.
        let mut a = CscPattern {
            n: 7,
            col_ptr: vec![0, 2, 5, 8, 12, 15, 18, 21],
            row_idx: vec![
                0, 6, 1, 2, 3, 1, 2, 3, 0, 1, 2, 3, 4, 5, 6, 4, 5, 6, 4, 5, 6,
            ],
        };
        for reverse_rows in [false, true] {
            if reverse_rows {
                for j in 0..a.n {
                    let column = a.column(j);
                    a.row_idx[column].reverse();
                }
            }
            let mut lu = GpLu::analyze(&a)?;
            assert_eq!(lu.symbolic.col_perm, [4, 5, 6, 0, 1, 2, 3]);
            let mut values = Vec::new();
            let mut rhs = [0.; 7];
            for j in 0..a.n {
                for &i in &a.row_idx[a.column(j)] {
                    let v = if i == j { 4. } else { -1. };
                    values.push(v);
                    rhs[i] += v;
                }
            }
            lu.factor(&values)?;
            assert_eq!(lu.stats.nnz_l + lu.stats.nnz_u - a.n, values.len());
            // Complex frequency solves retain the global elimination order.
            let mut global = ComplexGpLu::analyze(&a)?;
            global.factor(
                &values
                    .iter()
                    .map(|&v| crate::Complex64::new(v, 0.))
                    .collect::<Vec<_>>(),
            )?;
            assert_eq!(
                global.stats.nnz_l + global.stats.nnz_u - a.n,
                values.len() + 1
            );
            lu.solve(&mut rhs, &mut [0.; 7]);
            assert!(rhs.iter().all(|&v| (v - 1.).abs() < 1e-14));

            // Changing just the inter-block coupling changes U but no
            // multiplier in L. Only its own column needs a numeric update.
            let coupling = a.column(0).find(|&s| a.row_idx[s] == 6).unwrap();
            values[coupling] = -8.;
            stage(&mut lu, 0, &values)?;
            assert_eq!(lu.stats.factor_calls, 1);
            assert_eq!(lu.stats.updated_columns, 1);
            assert_fresh(&lu, &a, &values);
        }
        Ok(())
    }

    #[test]
    fn complex_pivots_refactor_and_report_singular_systems() {
        use crate::Complex64 as Z;
        let p = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let mut lu = ComplexGpLu::analyze(&p).unwrap();
        // Purely imaginary diagonal pivots must be eligible. Then force a row swap.
        let mut a = [
            Z::new(0., 3.),
            Z::new(1., 0.),
            Z::new(2., -1.),
            Z::new(1., -2.),
        ];
        lu.factor(&a).unwrap();
        let expected = [Z::new(0.5, -1.), Z::new(2., 1.)];
        for repivot in [false, true] {
            if repivot {
                a[0] = Z::default();
                assert_eq!(lu.refactor(&a).unwrap(), RefactorStatus::Repivoted);
            }
            let mut rhs = [Z::default(); 2];
            for i in 0..2 {
                rhs[i] += a[i] * expected[0];
                rhs[i] += a[2 + i] * expected[1];
            }
            lu.solve(&mut rhs, &mut [Z::default(); 2]);
            for (mut z, target) in rhs.into_iter().zip(expected) {
                z -= target;
                assert!(z.abs() < 1e-13);
            }
        }
        assert!(lu.refactor(&[Z::default(); 4]).is_err());
        a[0].im = f64::NAN;
        assert!(lu.factor(&a).is_err());
    }

    #[test]
    fn frequency_workspaces_share_only_symbolic_data() -> Result<()> {
        use crate::Complex64 as Z;
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let one = Z::new(1., 0.);
        let zero = Z::default();
        let mut first = ComplexGpLu::analyze(&pattern)?;
        first.factor_frequency(&[zero, one, one, zero])?;
        let mut second = first.new_workspace()?;
        assert!(Arc::ptr_eq(&first.symbolic, &second.symbolic));
        assert!(!second.valid);
        second.factor_frequency(&[one, zero, zero, one])?;
        assert_ne!(first.row_perm, second.row_perm);
        let mut rhs = [one, zero];
        first.solve(&mut rhs, &mut [zero; 2]);
        assert_eq!(rhs, [zero, one]);
        second.solve_transpose(&mut rhs, &mut [zero; 2]);
        assert_eq!(rhs, [zero, one]);
        Ok(())
    }

    #[test]
    fn noise_adjoint_reuses_buffers_when_refinement_switches() -> Result<()> {
        let mut lu = ComplexGpLu::analyze(&CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        })?;
        let zero = Complex64::default();
        let rhs = [Complex64::new(1., 0.), zero];
        let mut work = [zero; 2];
        let mut scratch = NoiseAdjointScratch::new(2);
        let mut buffers = None;
        for w in [1e6, 1., 1e5] {
            let diagonal = Complex64::new(1., w);
            let coupling = Complex64::new(0., -w);
            lu.factor_frequency(&[diagonal, coupling, coupling, diagonal])?;
            scratch.solve(&lu, [zero; 4].into_iter(), &rhs, &mut work)?;
            assert_eq!(scratch.tail.is_empty(), w == 1.);
            let current = (
                scratch.correction.as_ptr(),
                scratch.h.as_ptr(),
                scratch.tail.as_ptr(),
            );
            assert_eq!(*buffers.get_or_insert(current), current);
        }
        Ok(())
    }

    #[test]
    fn growth_prescreen_matches_hypot_at_extremes() -> Result<()> {
        use crate::Complex64 as Z;
        let mut lu = ComplexGpLu::analyze(&CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        })?;
        let zero = Z::default();
        let one = Z::new(1., 0.);
        lu.factor(&[one, zero, one, one])?;
        for input in [
            Z::new(-0., 0.),
            Z::new(3., -4.),
            Z::new(f64::from_bits(1), 0.),
            Z::new(f64::MAX, f64::MAX),
            Z::new(f64::NAN, 1.),
            Z::new(f64::INFINITY, 1.),
        ] {
            lu.values[lu.symbolic.ordered.column(1)].copy_from_slice(&[zero, input]);
            let limit = 0_f64.max(input.abs()) * (crate::linear::BACKWARD_LIMIT / f64::EPSILON);
            for z in [
                zero,
                Z::new(-limit.next_down(), 0.),
                Z::new(0., limit),
                Z::new(limit.next_up(), 0.),
                Z::new(0.8 * limit, 0.8 * limit),
                Z::new(f64::INFINITY, 0.),
                Z::new(f64::NAN, 1.),
            ] {
                for (diag, upper) in [(z, zero), (zero, z)] {
                    lu.u_diag[1] = diag;
                    lu.u.column_mut(1)[0].1 = upper;
                    assert_eq!(lu.excessive_growth(), z.abs() > limit, "{input:?} {z:?}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn frequency_growth_four_way_bit_parity() -> Result<()> {
        use crate::Complex64 as Z;
        let n = 51;
        let pattern = CscPattern {
            n,
            col_ptr: (0..=n).map(|i| 2 * i).collect(),
            row_idx: (0..n).flat_map(|i| [i, (i + 1) % n]).collect(),
        };
        // Frequency workspaces are independent. Replay each sweep with the
        // original hypot scan, including a growth-triggered repivot.
        let run = |workers, candidate: bool| -> Result<Vec<Vec<u64>>> {
            let mut sweeps = vec![Vec::new(); 20];
            crate::linear::parallel(&mut sweeps, workers, 1, |j, bits| {
                let mut lu = ComplexGpLu::analyze(&pattern)?;
                for gain in [1.1, 3.] {
                    let a = [Z::new(1., 0.), Z::new(0., gain)].repeat(n);
                    if candidate {
                        lu.factor_frequency(&a)?;
                    } else {
                        if lu.valid {
                            lu.refactor(&a)?;
                        } else {
                            lu.factor(&a)?;
                        }
                        let growth = (0..n).any(|k| {
                            let scale = lu.values[lu.symbolic.ordered.column(k)]
                                .iter()
                                .fold(0_f64, |m, a| m.max(a.abs()));
                            let limit = scale * (crate::linear::BACKWARD_LIMIT / f64::EPSILON);
                            lu.u_diag[k].abs() > limit
                                || lu.u.column(k).iter().any(|&(_, u)| u.abs() > limit)
                        });
                        if lu.stats.min_pivot_ratio != 1. && growth {
                            lu.factor_with_pivots::<true>()?;
                            lu.stats.repivots += 1;
                        }
                    }
                    assert_eq!(lu.stats.repivots, u64::from(gain == 3.));
                    bits.push(lu.stats.min_pivot_ratio.to_bits());
                    for transpose in [false, true] {
                        let mut rhs = vec![Z::new(1., -0.); n];
                        rhs[j] = Z::new(-0.3, 1.7);
                        let mut work = vec![Z::default(); n];
                        if transpose {
                            lu.solve_transpose(&mut rhs, &mut work);
                        } else {
                            lu.solve(&mut rhs, &mut work);
                        }
                        bits.extend(rhs.iter().flat_map(|z| [z.re.to_bits(), z.im.to_bits()]));
                    }
                }
                Ok(())
            })?;
            Ok(sweeps)
        };
        let baseline = run(1, false)?;
        assert_eq!(baseline, run(20, false)?);
        assert_eq!(baseline, run(1, true)?);
        assert_eq!(baseline, run(20, true)?);
        Ok(())
    }

    #[test]
    fn frequency_refactor_repivots_only_on_excessive_growth() -> Result<()> {
        use crate::Complex64 as Z;
        // A cyclic chain whose gain increases with frequency. Every
        // diagonal remains above the local pivot threshold at both points.
        let n = 51;
        let pattern = CscPattern {
            n,
            col_ptr: (0..=n).map(|i| 2 * i).collect(),
            row_idx: (0..n).flat_map(|i| [i, (i + 1) % n]).collect(),
        };
        let mut lu = ComplexGpLu::analyze(&pattern)?;
        for (gain, repivots) in [(1.1, 0), (3., 1)] {
            let a = [Z::new(1., 0.), Z::new(0., gain)].repeat(n);
            lu.factor_frequency(&a)?;
            assert_eq!(lu.stats().repivots, repivots);
            let mut x = vec![Z::new(1., gain); n];
            lu.solve(&mut x, &mut vec![Z::default(); n]);
            assert!(x.iter().all(|&z| (z - Z::new(1., 0.)).abs() < 1e-12));
        }
        Ok(())
    }

    fn bits(factor: &Columns) -> Vec<(usize, u64)> {
        factor
            .entries
            .iter()
            .map(|&(i, v)| (i, v.to_bits()))
            .collect()
    }

    fn stage(lu: &mut GpLu, iter: usize, csc: &[f64]) -> Result<()> {
        let source = inverse(&lu.symbolic.scatter);
        lu.update_stage(iter, |slot| csc[source[slot]])
    }

    fn assert_fresh(lu: &GpLu, pattern: &CscPattern, values: &[f64]) {
        let mut fresh = GpLu::analyze(pattern).unwrap();
        fresh.factor(values).unwrap();
        assert_eq!(lu.row_perm, fresh.row_perm);
        assert_eq!(lu.inv_row_perm, fresh.inv_row_perm);
        assert_eq!(lu.l.ptr, fresh.l.ptr);
        assert_eq!(lu.u.ptr, fresh.u.ptr);
        assert_eq!(bits(&lu.l), bits(&fresh.l));
        assert_eq!(bits(&lu.u), bits(&fresh.u));
        assert!(lu
            .u_diag
            .iter()
            .zip(fresh.u_diag)
            .all(|(a, b)| a.to_bits() == b.to_bits()));
        assert_eq!(lu.stats.min_pivot_ratio, fresh.stats.min_pivot_ratio);
    }

    #[test]
    fn newton_search_reuses_elimination_order_until_first_changed_pivot() -> Result<()> {
        let pattern = CscPattern {
            n: 5,
            col_ptr: vec![0, 2, 4, 7, 10, 13],
            row_idx: vec![0, 1, 0, 1, 2, 3, 4, 2, 3, 4, 2, 3, 4],
        };
        let mut v = [4., -1., 2., 3., 1., 2., -2., 1., 3., 0., 1., 0., 4.];
        let mut lu = GpLu::analyze(&pattern)?;
        stage(&mut lu, 0, &v)?;
        let buffers = |f: &GpLu| {
            (
                f.x.as_ptr(),
                f.stack.as_ptr(),
                f.reach.as_ptr(),
                f.l.entries.as_ptr(),
                f.u.entries.as_ptr(),
            )
        };
        let original = buffers(&lu);
        for (iter, diag, pivot) in [(4, 0.2, 2), (4, -0., 3), (0, 1., 2)] {
            lu.mark.fill(NONE);
            v[0] += 0.75;
            v[4] = diag;
            stage(&mut lu, iter, &v)?;
            assert_fresh(&lu, &pattern, &v);
            assert_eq!(lu.row_perm[2], pivot);
            // No DFS for the independent prefix, or for a certified suffix.
            assert_eq!(lu.mark[..2], [NONE; 2]);
            assert_eq!(lu.mark[2] == NONE, diag == 0.2);
            assert_eq!(buffers(&lu), original);
        }
        assert_eq!(lu.stats.factor_calls, 4);
        assert_eq!(lu.stats.repivots, 1);
        let mut bad = v;
        bad[10..].fill(0.);
        assert!(stage(&mut lu, 4, &bad).is_err());
        assert!(!lu.valid);
        stage(&mut lu, 0, &v)?;
        assert_fresh(&lu, &pattern, &v);
        assert_eq!(buffers(&lu), original);
        Ok(())
    }

    #[test]
    fn partial_update_follows_changed_lower_columns() {
        // Two disconnected tridiagonal blocks. Updating a multiplier in
        // column 0 reaches columns 1 and 2, leaving the other block intact.
        let pattern = CscPattern {
            n: 6,
            col_ptr: vec![0, 2, 5, 7, 9, 12, 14],
            row_idx: vec![0, 1, 0, 1, 2, 1, 2, 3, 4, 3, 4, 5, 4, 5],
        };
        let mut v = [4., 1., 1., 4., 1., 1., 4., 4., 1., 1., 4., 1., 1., 4.];
        let mut lu = GpLu::analyze(&pattern).unwrap();
        stage(&mut lu, 0, &v).unwrap();
        v[1] = -0.;
        stage(&mut lu, 0, &v).unwrap();
        assert_eq!(lu.stats.updated_columns, 3);
        assert_fresh(&lu, &pattern, &v);
        stage(&mut lu, 0, &v).unwrap();
        assert_eq!(lu.stats.updated_columns, 3);
        v[1] = 0.;
        stage(&mut lu, 1, &v).unwrap();
        assert!(lu.stats.updated_columns > 3);
        assert_fresh(&lu, &pattern, &v);
        assert_eq!(lu.stats.factor_calls, 1);
        stage(&mut lu, 4, &v).unwrap();
        assert_eq!(lu.stats.factor_calls, 2);
    }

    #[test]
    fn proportional_column_change_stops_at_unchanged_multipliers() {
        let pattern = CscPattern {
            n: 3,
            col_ptr: vec![0, 2, 5, 7],
            row_idx: vec![0, 1, 0, 1, 2, 1, 2],
        };
        let mut values = [4., 2., 1., 4.5, 1., 1., 4.];
        let mut lu = GpLu::analyze(&pattern).unwrap();
        stage(&mut lu, 0, &values).unwrap();
        // Doubling the first column changes its pivot, but its L multiplier
        // is still 1/2. Downstream triangular updates have identical inputs.
        values[..2].copy_from_slice(&[8., 4.]);
        stage(&mut lu, 0, &values).unwrap();
        assert_eq!(lu.stats.updated_columns, 1);
        assert_eq!(lu.stats.factor_calls, 1);
        assert_fresh(&lu, &pattern, &values);
        let mut rhs = [10., 16., 14.];
        lu.solve(&mut rhs, &mut [0.; 3]);
        assert_eq!(rhs, [1., 2., 3.]);
    }

    #[test]
    fn replay_repivots_on_indirect_change_and_reloads_remaining_columns() {
        let pattern = CscPattern {
            n: 3,
            col_ptr: vec![0, 3, 6, 9],
            row_idx: [0, 1, 2].repeat(3),
        };
        let accepted = [1., 0., 0., 1., 1., 2., 0., 1., 3.];
        let mut lu = GpLu::analyze(&pattern).unwrap();
        stage(&mut lu, 0, &accepted).unwrap();
        // Only the preceding L multiplier changes the candidates in column
        // one. Its diagonal cancels, so the speculative path swaps rows.
        let mut trial = accepted;
        trial[1] = 1.;
        trial[8] = 9.;
        stage(&mut lu, 1, &trial).unwrap();
        assert_eq!(lu.row_perm, [0, 2, 1]);
        assert_fresh(&lu, &pattern, &trial);

        // On replay the cached row-two pivot remains healthy, but the fresh
        // search prefers the restored diagonal. The fallback must load the
        // accepted last column even though the partial pass stopped earlier.
        stage(&mut lu, 0, &accepted).unwrap();
        assert_eq!(lu.stats.repivots, 2);
        assert_eq!(lu.row_perm, [0, 1, 2]);
        assert_fresh(&lu, &pattern, &accepted);
    }

    #[test]
    fn fixed_pivot_matches_scalar_checks_at_extreme_magnitudes() {
        let tiny = f64::from_bits(1);
        for peak in [tiny, 4. * tiny, f64::MIN_POSITIVE, 1., 43., f64::MAX] {
            let limit = 0.1 * peak;
            for diag in [-0., -limit.next_down(), limit, limit.next_up(), -peak] {
                let lower = [-0., tiny, -peak, 0.];
                let max = lower.iter().fold(diag.abs(), |m, x| m.max(x.abs()));
                let expected = (diag != 0. && diag.abs() >= 0.1 * max)
                    .then(|| (max.to_bits(), (diag.abs() / max).to_bits()));
                let actual = diag.fixed_pivot(lower.into_iter());
                assert_eq!(actual.map(|(m, r)| (m.to_bits(), r.to_bits())), expected);
            }
        }
        for bad in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN, -f64::NAN] {
            assert!(bad.fixed_pivot([1.].into_iter()).is_none());
            assert!(1_f64.fixed_pivot([bad, 2.].into_iter()).is_none());
        }
    }

    #[test]
    fn subnormal_pivot_threshold_distinguishes_one_bit_from_zero() -> Result<()> {
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let t = f64::from_bits(1);
        // In units of t, 0.1 * 14 rounds to 1 while 0.1 * 16 rounds to 2.
        // For a peak of 4 the threshold rounds to zero, but a zero pivot
        // must still lose to the off-diagonal candidate.
        for (peak, rejected, new_peak) in [(14. * t, t, 16. * t), (4. * t, -0., 4. * t)] {
            let mut lu = GpLu::analyze(&pattern)?;
            lu.factor(&[2. * t, peak, t, -0.])?;
            for (diag, lower, status, row) in [
                (t, peak, RefactorStatus::Reused, 0),
                (rejected, new_peak, RefactorStatus::Repivoted, 1),
            ] {
                let a = [diag, lower, t, -0.];
                assert_eq!(lu.refactor(&a)?, status);
                assert_eq!(lu.row_perm[0], row);
                assert_eq!(lu.u_diag[0].to_bits(), a[row].to_bits());
                assert_eq!(lu.stats.min_pivot_ratio, a[row] / lower);
                assert_fresh(&lu, &pattern, &a);

                // A [1, 2] and Aᵀ [2, 1] are exact even at this scale.
                let mut x = [diag + 2. * t, lower];
                let mut y = [2. * diag + lower, t * 2.];
                lu.solve(&mut x, &mut [0.; 2]);
                lu.solve_transpose(&mut y, &mut [0.; 2]);
                assert_eq!(x, [1., 2.]);
                assert_eq!(y, [2., 1.]);
            }
            assert_eq!(lu.stats.repivots, 1);
        }
        Ok(())
    }

    #[test]
    fn partial_refactor_repivots_below_threshold_within_stage() {
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let mut lu = GpLu::analyze(&pattern).unwrap();
        let mut v = [1., 1., 2., 4.];
        stage(&mut lu, 0, &v).unwrap();
        v[0] = 0.1;
        stage(&mut lu, 1, &v).unwrap();
        assert_eq!(lu.stats.min_pivot_ratio, 0.1);
        assert_eq!(lu.stats.repivots, 0);
        v[0] = 0.09;
        stage(&mut lu, 2, &v).unwrap();
        assert_eq!(lu.stats.repivots, 1);
        assert_fresh(&lu, &pattern, &v);
    }

    #[test]
    fn newton_rejection_certifies_the_prefix_before_reusing_it() -> Result<()> {
        let pattern = CscPattern {
            n: 4,
            col_ptr: vec![0, 2, 4, 6, 8],
            row_idx: vec![0, 1, 0, 1, 2, 3, 2, 3],
        };
        for diag in [0.05, 0.1] {
            let mut lu = GpLu::analyze(&pattern)?;
            let mut v = [0., 1., 2., 4., 1., 1., 2., 4.];
            stage(&mut lu, 0, &v)?;
            // The first locked pivot stays healthy. A fresh search switches
            // back to the diagonal exactly at the threshold.
            v[0] = diag;
            stage(&mut lu, 1, &v)?;
            assert_eq!(lu.row_perm[0], 1);
            lu.mark.fill(NONE);
            v[4] = 0.;
            stage(&mut lu, 2, &v)?;
            assert_fresh(&lu, &pattern, &v);
            assert_eq!(lu.mark[0] == NONE, diag < PIVOT_TOL);
        }
        Ok(())
    }

    #[test]
    fn stage_entry_rechecks_healthy_locked_pivot_after_rollback() {
        let pattern = CscPattern {
            n: 3,
            col_ptr: vec![0, 3, 6, 9],
            row_idx: [0, 1, 2].repeat(3),
        };
        let mut lu = GpLu::analyze(&pattern).unwrap();
        let mut v = [0., 1., 2., 1., 3., 0., 1., 0., 4.];
        stage(&mut lu, 0, &v).unwrap();
        assert_eq!(lu.row_perm[0], 2);
        // A locked pivot can stay healthy while a fresh pivot chooses the
        // matched diagonal, or the smaller original row on a tie.
        for (diag, row, expected) in [(0.3, 1., 0), (0., 2., 1)] {
            v[0] = 0.;
            v[1] = 1.;
            lu.factor(&v).unwrap();
            v[0] = diag;
            v[1] = row;
            stage(&mut lu, 1, &v).unwrap();
            assert_eq!(lu.row_perm[0], 2);
            stage(&mut lu, 0, &v).unwrap();
            assert_eq!(lu.row_perm[0], expected);
            assert_fresh(&lu, &pattern, &v);
        }
        // Fail partway through a partial update, then retry the original
        // stage from the invalid cache as a rejected Newton trial would.
        let mut bad = v;
        bad[6..].fill(0.);
        assert!(stage(&mut lu, 0, &bad).is_err());
        stage(&mut lu, 0, &v).unwrap();
        assert_fresh(&lu, &pattern, &v);
    }

    #[test]
    fn refactor_preserves_every_factor_slot_and_diagonal_bit() {
        // Unsorted input rows and a numeric zero on the matched diagonal.
        // The largest candidates tie in column zero; original row one wins.
        let a = CscPattern {
            n: 4,
            col_ptr: vec![0, 4, 8, 12, 16],
            row_idx: [3, 2, 1, 0].repeat(4),
        };
        let values = [
            0.1, -2., 2., -0., 1., 0.2, 5., -1.3, 1., -0., 2.4, 4.3, 2.5, -4.1, 0., 1.,
        ];
        let mut f = GpLu::analyze(&a).unwrap();
        f.factor(&values).unwrap();
        assert_eq!(f.symbolic.col_perm, [0, 1, 2, 3]);
        assert_eq!(f.symbolic.original_row[f.row_perm[0]], 1);
        let previous = (
            bits(&f.l),
            bits(&f.u),
            f.u_diag.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
        );
        assert_eq!(f.refactor(&values).unwrap(), RefactorStatus::Reused);
        assert_eq!(bits(&f.l), previous.0);
        assert_eq!(bits(&f.u), previous.1);
        assert!(f
            .u_diag
            .iter()
            .zip(previous.2)
            .all(|(v, bits)| v.to_bits() == bits));
    }
}
