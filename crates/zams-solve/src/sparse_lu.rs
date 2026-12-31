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
pub mod mixed_precision;
pub(crate) mod ordering;
mod panel;
mod solve_plan;
pub mod stale_lu_gmres;
pub mod supernodal;
mod triplets;
pub mod woodbury;
pub mod woodbury_telemetry;
pub use helix::HelixLu;
pub(crate) use helix::{storage_slots, FactorShape, JacobianChanges, PackedPlan, Symbolic};
pub use ordering::{NdBlock, NdEliminationSummary};
pub(crate) use solve_plan::Reach;
use std::fmt::Write;
use std::ops::Range;
use std::sync::Arc;

impl HelixLu {
    pub(crate) fn newton_plan_with_ordering(
        a: &CscPattern,
        policy: ordering::OrderingPolicy,
    ) -> Result<Arc<Symbolic>> {
        if policy == ordering::OrderingPolicy::AmdDefault {
            return Self::newton_plan(a);
        }
        // A zero stamp declines weighted matching. Keep only the immutable
        // schedule, independent of the worker and its first Newton bias.
        let (lu, _) = Self::analyze_with_ordering(a, &vec![0.; a.row_idx.len()], 1, policy)?;
        Ok(lu.symbolic)
    }
}

const NONE: usize = usize::MAX;
use crate::policy::LU_PIVOT_TOL as PIVOT_TOL;
pub(crate) use crate::policy::LU_REPIVOT_ITER as REPIVOT_ITER;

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
    /// Use a frozen sparse LU as a right preconditioner for transient Newton.
    /// Rebuild it on a pattern change or an uncertified live-matrix solve.
    StaleLuGmres,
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
    /// Certified live solves that skipped numeric LU.
    pub gmres_hits: u64,
    /// Arnoldi steps, including those discarded on fallback.
    pub gmres_iters: u64,
    /// Failed trials, including those whose fresh factorization failed.
    pub gmres_fallbacks: u64,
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

/// Structural sizes in the same units as [LuStats]. Both triangles include
/// their diagonal. Off-block couplings are separate and only enter the solve.
/// The cost counts scalar operations, also for a complex pattern.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LuPlanMetadata {
    pub dimension: usize,
    pub lower_nnz: usize,
    pub upper_nnz: usize,
    pub off_block_nnz: usize,
    pub cost: crate::SymbolicCostModel,
}

pub trait SparseLuBackend<T = f64>: Sized + Send {
    fn analyze(pattern: &CscPattern) -> Result<Self>;
    fn factor(&mut self, values: &[T]) -> Result<()>;
    fn refactor(&mut self, values: &[T]) -> Result<RefactorStatus>;
    /// Requires a successful factorization and two vectors of dimension n.
    fn solve(&self, rhs: &mut [T], work: &mut [T]);
    fn stats(&self) -> LuStats;

    /// Inspect an installed plan without factoring. Backends without an
    /// exact pattern (including GP before pivot selection) return `None`.
    fn plan_metadata(&self) -> Option<LuPlanMetadata> {
        None
    }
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
// Augment along shortest paths so a missing diagonal doesn't displace
// an entire chain of good matches. Sorted CSC rows break ties.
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
    let mut parent = vec![NONE; a.n];
    let mut queue = std::collections::VecDeque::new();
    'roots: for root in 0..a.n {
        if matched[root] != NONE {
            continue;
        }
        queue.clear();
        queue.push_back(root);
        while let Some(j) = queue.pop_front() {
            for &i in &a.row_idx[a.column(j)] {
                if seen[i] == root {
                    continue;
                }
                seen[i] = root;
                parent[i] = j;
                if owner[i] != NONE {
                    queue.push_back(owner[i]);
                    continue;
                }
                let mut row = i;
                while row != NONE {
                    let col = parent[row];
                    owner[row] = col;
                    row = std::mem::replace(&mut matched[col], row);
                }
                continue 'roots;
            }
        }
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
    }
    Ok(matched)
}

/// Find a perfect matching using as many of the optional diagonals as possible.
/// Unit weights ignore numerical stamp values. Each preferred diagonal at
/// least doubles the product. Favor earlier nodes on ties, as in linear IC
/// elimination. Across k candidates the extra factor is at most
/// (1 + 1/(2k))^k < 2, so the preference cannot cost a clamp.
pub(crate) fn match_with_diagonals(
    matrix: &mut Matrix,
    optional: &[usize],
) -> Result<Option<Vec<usize>>> {
    if optional.is_empty() {
        return Ok(None);
    }
    for &i in optional {
        matrix.add(i, i, 1.);
    }
    let a = CscPattern::from_matrix(matrix)?.pattern;
    let mut weights = vec![1.; a.row_idx.len()];
    for &i in optional {
        let column = a.column(i);
        let offset = a.row_idx[column.clone()].binary_search(&i).unwrap();
        let preference = (a.n - i) as f64 / a.n as f64 / optional.len() as f64;
        weights[column.start + offset] = 2. + preference;
    }
    Ok(ordering::weighted(&a, &weights).map(|m| m.rows))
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

// Retain the live graph and a few displaced ones per thread. Also cap the
// stored entries and factor fill, since even sparse inputs can produce
// dense factors.
pub(crate) const VERIFY_ROWS: usize = 65_536;
pub(crate) const VERIFY_ENTRIES: usize = 2_097_152;
// A coefficient crossing exact zero changes the live graph, often only
// until the next iteration. Dropping it from the graph is essential, since
// a zero coupling must not merge two blocks. Keep the other graphs instead.
const DISPLACED_GRAPHS: usize = 3;

#[derive(Default)]
struct VerificationScratch {
    offsets: Vec<usize>,
    indices: Vec<usize>,
    reciprocal: Vec<usize>,
    blocks: Option<Vec<VerificationBlock>>,
    ends: Vec<usize>,
    lanes: Vec<BlockWork>,
    // Factor entries retained by all blocks after the last verification.
    fill: usize,
    reference: ReferenceWork,
}

// Reference restoration runs before the block checks on every candidate,
// with one entry per row. Contents never survive a call.
#[derive(Default)]
pub(crate) struct ReferenceWork {
    pub(crate) eligible: Vec<bool>,
    pub(crate) component: Vec<usize>,
    pub(crate) diagonal: Vec<f64>,
    pub(crate) queue: Vec<f64>,
    pub(crate) island: Vec<(usize, f64)>,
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
// They belong to one live graph and any other CSR row or column misses.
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
    // Most recent first. No two graphs on a thread are identical.
    static DISPLACED: std::cell::Cell<Vec<VerificationScratch>> = const { std::cell::Cell::new(Vec::new()) };
}

impl VerificationScratch {
    fn matches(&self, a: &Matrix) -> bool {
        // Row lengths alone or a digest could alias a different graph.
        self.offsets.len() == a.dim() + 1
            && self.offsets.windows(2).enumerate().all(|(i, p)| {
                let row = a.row(i);
                row.len() == p[1] - p[0]
                    && row
                        .iter()
                        .zip(&self.indices[p[0]..p[1]])
                        .all(|(&(j, _), &old)| j == old)
            })
    }

    fn bind(&mut self, a: &Matrix) {
        self.blocks = None;
        self.fill = 0;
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

    // Bound the retained factors without discarding the matching, the BTF
    // blocks or their slots. A block without a factor repeats its ordering
    // and numeric certificate, exactly like a block seen for the first time.
    fn trim_factors(&mut self, limit: usize) {
        self.fill = 0;
        for block in self.blocks.iter_mut().flatten() {
            let Some(lu) = &block.factor else {
                continue;
            };
            let fill = lu.l.entries.capacity() + lu.u.entries.capacity();
            if fill > limit - self.fill {
                block.factor = None;
                block.certificate.valid = false;
            } else {
                self.fill += fill;
            }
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
    let current = if retain { VERIFICATION.take() } else { None };
    let mut scratch = match current {
        Some(scratch) if scratch.matches(a) => scratch,
        Some(scratch) => displace(scratch, a),
        None => {
            let mut scratch = Box::<VerificationScratch>::default();
            scratch.bind(a);
            scratch
        }
    };
    let result = run(&mut scratch);
    if retain {
        VERIFICATION.set(Some(scratch));
    }
    result
}

// Exchange the live graph for a saved one with the same coordinates, or
// for storage bound to the new graph. All displaced graphs together stay
// within the entry budget of a single one.
#[cold]
fn displace(mut old: Box<VerificationScratch>, a: &Matrix) -> Box<VerificationScratch> {
    let mut saved = DISPLACED.take();
    let hit = saved
        .iter()
        .position(|graph| graph.matches(a))
        .map(|at| saved.remove(at));
    // Per-call workspaces belong to the live solver, regardless of graph.
    let lanes = std::mem::take(&mut old.lanes);
    let reference = std::mem::take(&mut old.reference);
    saved.insert(0, *old);
    let mut entries = 0;
    let keep = saved
        .iter()
        .take(DISPLACED_GRAPHS)
        .take_while(|graph| {
            // Rebinding clears vectors but can retain a much larger allocation.
            entries += graph.indices.capacity()
                + graph.offsets.capacity()
                + graph.reciprocal.capacity()
                + graph.ends.capacity()
                + graph.fill;
            entries <= VERIFY_ENTRIES
        })
        .count();
    let evicted = saved.drain(keep..).next_back();
    DISPLACED.set(saved);
    let mut live = hit.unwrap_or_else(|| {
        let mut scratch = evicted.unwrap_or_default();
        scratch.bind(a);
        scratch
    });
    live.lanes = lanes;
    live.reference = reference;
    Box::new(live)
}

// Bind the reciprocal row offsets once. Eligibility still depends on the
// exact current values, including one-sided and positive couplings.
pub(crate) fn with_reciprocal_rows<T>(a: &Matrix, run: impl FnOnce(&mut ReferenceWork) -> T) -> T {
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
        let eligible = &mut scratch.reference.eligible;
        eligible.clear();
        eligible.resize(a.dim(), true);
        for i in 0..a.dim() {
            let reverse = &scratch.reciprocal[scratch.offsets[i]..scratch.offsets[i + 1]];
            for (&(j, v), &slot) in a.row(i).iter().zip(reverse) {
                if i != j && (v > 0. || a.row(j).get(slot).map_or(0., |p| p.1) != v) {
                    eligible[i] = false;
                    eligible[j] = false;
                }
            }
        }
        run(&mut scratch.reference)
    })
}

#[cfg(test)]
fn reciprocal_rows(a: &Matrix) -> Vec<bool> {
    with_reciprocal_rows(a, |work| work.eligible.clone())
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
        scratch.trim_factors(VERIFY_ENTRIES);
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
        if policy.is_strict()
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
            RankPolicy::Strict | RankPolicy::Adjoint => rank_loss,
            RankPolicy::NonlinearNewton | RankPolicy::InteriorNewton => {
                let accurate = !weak_tie && relative <= crate::linear::RELATIVE_LIMIT;
                !rcond.is_finite() || rcond <= 0. || (rank_loss && !accurate)
            }
        };
        // A weak tie to a clamped supply prevents restoring the common
        // voltage on the full stamp. For adjoint setup we only need to
        // prove uniqueness of the homogeneous system, block by block.
        let suspect = unresolved_cut || reject_rank;
        let shunted = suspect
            && policy == RankPolicy::Adjoint
            && rcond.is_finite()
            && rcond > 0.
            && shunted_conductance_block(a, pairs, pattern, &certificate.original);
        if (suspect && !shunted)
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

// In a principal, irreducible conductance block the internal branches
// cancel in the column sums. Off-block ties to prescribed voltages
// contribute only to the diagonal. Require local dominance to assembly
// precision and a shunt resolved against the error of the entire block.
fn shunted_conductance_block(
    a: &Matrix,
    pairs: &[(usize, usize)],
    pattern: &CscPattern,
    original: &[f64],
) -> bool {
    let mut shunt = 0.;
    let mut weakest = f64::INFINITY;
    let mut uncertainty = 0.;
    for (k, &(i, j)) in pairs.iter().enumerate() {
        let d = a.get(j, j);
        if i != j || d <= 0. {
            return false;
        }
        let margin = crate::linear::rank_threshold(1) * d;
        // Allow half an ulp of the final diagonal per contribution.
        // Compensate the subtraction so reordering the branches does
        // not itself create a shunt or consume the assembly allowance.
        let bound = 0.5 * pattern.column(k).len() as f64 * (d.next_up() - d);
        let mut excess = d;
        let mut tail = 0.;
        for s in pattern.column(k) {
            let row = pairs[pattern.row_idx[s]].0;
            if row == j {
                continue;
            }
            let v = original[s];
            if -v <= margin || v != a.get(j, row) {
                return false;
            }
            weakest = weakest.min(-v);
            let (sum, low) = crate::linear::two_sum(excess, v);
            excess = sum;
            tail += low;
        }
        excess += tail;
        if !excess.is_finite() || excess < -bound {
            return false;
        }
        shunt += excess.max(0.);
        uncertainty += bound;
    }
    // Every proper subset has a branch leaving it. Resolve even the
    // weakest branch so a strong shunt cannot mask a weakly tied wire.
    shunt.is_finite() && shunt.min(weakest) > 64. * uncertainty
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
        // A rounded single-precision trial must defer to the FP64 stamp.
        fn shunt_pivot(_lu: &mut super::GilbertPeierls<Self>, _k: usize) -> Option<Self> {
            None
        }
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
        fn shunt_pivot(lu: &mut super::GpLu, k: usize) -> Option<Self> {
            lu.shunt_pivot(k)
        }
        #[inline]
        fn fixed_pivot(self, lower: impl Iterator<Item = Self>) -> Option<(f64, f64)> {
            let diag = self.abs();
            let max = super::max_abs(diag, lower);
            if max.to_bits() >= f64::INFINITY.to_bits() || diag.to_bits() == 0 {
                return None;
            }
            // A column maximum passes and its ratio is exactly one.
            if diag.to_bits() == max.to_bits() {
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

#[derive(Clone)]
struct Columns<T = f64> {
    // Fixed-pivot updates change only the numeric entries. A new search can
    // change the fill, in which case only the searching worker detaches.
    ptr: Arc<[usize]>,
    entries: Vec<Entry<T>>,
}

impl<T> Columns<T> {
    fn new(n: usize, capacity: usize) -> Result<Self> {
        let mut entries = Vec::new();
        entries
            .try_reserve_exact(capacity)
            .map_err(|_| error("insufficient sparse factor capacity"))?;
        Ok(Self {
            ptr: std::iter::repeat_n(0, n + 1).collect(),
            entries,
        })
    }

    #[inline]
    fn column(&self, k: usize) -> &[Entry<T>] {
        &self.entries[self.ptr[k]..self.ptr[k + 1]]
    }

    fn column_mut(&mut self, k: usize) -> &mut [Entry<T>] {
        &mut self.entries[self.ptr[k]..self.ptr[k + 1]]
    }

    fn finish(&mut self, k: usize) {
        if self.ptr[k + 1] != self.entries.len() {
            Arc::make_mut(&mut self.ptr)[k + 1] = self.entries.len();
        }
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
    pub(crate) fn plan_metadata(&self) -> Option<LuPlanMetadata> {
        self.0.plan_metadata()
    }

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
    identity_scatter: bool,
    col_perm: Vec<usize>,
    // Independent dense BTF blocks. The strict triangles retain these
    // lengths for every row pivot sequence, including structural zeros.
    small_blocks: Vec<usize>,
    // original_row[matched row coordinate] -> original RHS coordinate
    original_row: Vec<usize>,
    l_capacity: usize,
    u_capacity: usize,
}

/// A clone can solve immediately. The ordered CSC and factor offsets are
/// shared, while numeric entries, pivot choices and scratch are private.
#[derive(Clone)]
pub struct GilbertPeierls<T> {
    fill_limit: usize,
    symbolic: Arc<GpSymbolic>,
    values: Vec<T>,
    // row_perm[pivot column] -> matched row coordinate
    row_perm: Vec<usize>,
    inv_row_perm: Vec<usize>,
    // Recomputed only when a pivot order is installed. With a matched
    // diagonal throughout, L's row indices are already solve coordinates.
    identity_pivots: bool,
    l: Columns<T>, // unit diagonal implicit; entries in matched row coordinates
    u: Columns<T>, // entries in pivot coordinates, in DFS triangular-solve order
    u_diag: Vec<T>,
    pivot_ratio: Vec<f64>,
    // Revisit locked off-diagonals at stage entry and recovered shunt
    // pivots on every update, including within a Newton stage.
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
    // Measure growth within each original column. A voltage column and
    // an MNA current column need not have comparable input magnitudes.
    pub(crate) fn ptc_growth(&self) -> bool {
        const LIMIT: f64 = crate::linear::BACKWARD_LIMIT / f64::EPSILON;
        self.u_diag.iter().enumerate().any(|(k, pivot)| {
            let input = self.values[self.symbolic.ordered.column(k)]
                .iter()
                .fold(0_f64, |m, v| m.max(v.abs()));
            let bound = LIMIT * input;
            pivot.abs() > bound || self.u.column(k).iter().any(|&(_, v)| v.abs() > bound)
        })
    }

    pub(crate) fn ptc_repivot(&mut self) -> Result<()> {
        self.factor_with_pivots::<true>()
    }

    // Eliminating a series contact can add a resolved shunt to a much
    // larger C/h and round it away. On the last pivot of a reciprocal
    // component, U * 1 has just the diagonal left in this row. Evaluate
    // it as (L^-T e_k)^T (A * 1), keeping shunts separate from branches.
    #[cold]
    fn shunt_pivot(&mut self, k: usize) -> Option<f64> {
        let pivot = self.weighted_shunt(k);
        // Restore the scatter even when a check rejected the candidate.
        self.x.fill(0.);
        pivot
    }

    fn weighted_shunt(&mut self, k: usize) -> Option<f64> {
        // The failed column left the scatter empty. Follow only paths to
        // k, so a ground in an unrelated block cannot supply this pivot.
        let w = &mut self.x;
        w[k] = 1.;
        for j in (0..k).rev() {
            // An earlier off-diagonal pivot may have consumed row k.
            if self.row_perm[j] == k {
                return None;
            }
            let mut weight = 0.;
            for &(i, l) in self.l.column(j) {
                weight -= l * w[i];
            }
            if weight != 0. && (self.row_perm[j] != j || weight < 0.) {
                return None;
            }
            w[j] = weight;
        }

        // Require a closed, symmetrically ordered, diagonally dominant
        // network with exact branch sums and shunt differences in the
        // assembled matrix.
        let a = &self.symbolic.ordered;
        let mut pivot = 0.;
        for (j, &weight) in w[..=k].iter().enumerate() {
            if weight == 0. {
                continue;
            }
            if self.symbolic.original_row[j] != self.symbolic.col_perm[j] {
                return None;
            }
            let mut diagonal = 0.;
            let mut branches = 0.;
            for s in a.column(j) {
                let i = a.row_idx[s];
                let v = self.values[s];
                if i == j {
                    diagonal = v;
                } else if v != 0. {
                    let reverse = a.row_idx[a.column(i)].binary_search(&j).ok()?;
                    if v > 0. || w[i] == 0. || self.values[a.col_ptr[i] + reverse] != v {
                        return None;
                    }
                    let (sum, low) = crate::linear::two_sum(branches, -v);
                    if low != 0. {
                        return None;
                    }
                    branches = sum;
                }
            }
            let (shunt, low) = crate::linear::two_sum(diagonal, -branches);
            if low != 0. || shunt < 0. {
                return None;
            }
            // Parallel stamps can round differently on the diagonal and
            // off-diagonals. Allow for about 1,000 stamps per node. The
            // weakest return in the sweep (1e-9 S on 1000 S) is still
            // about 4500 * EPS relative to the diagonal.
            if shunt > 0. && shunt <= 1024. * f64::EPSILON * diagonal {
                return None;
            }
            pivot += weight * shunt;
        }
        // A subnormal pivot can overflow a solve even for a unit RHS.
        (pivot > 0. && pivot.is_normal()).then_some(pivot)
    }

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
        self.identity_pivots = self.row_perm.iter().copied().eq(0..self.row_perm.len());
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
            // A recovered diagonal depends on the original shunts even
            // when an intervening L multiplier rounded to the same value.
            let mut dirty = self.check_pivot[k] && (iter == 0 || self.row_perm[k] == k);
            let range = self.symbolic.ordered.column(k);
            let start = range.start;
            for (offset, old) in self.values[range].iter_mut().enumerate() {
                let v = value(start + offset);
                dirty |= old.to_bits() != v.to_bits();
                *old = v;
            }
            // U's structural rows name every earlier L column read by k.
            // This is the dependency closure for the actual row permutation.
            // Adjacent DC biases often change only the RHS or a few late
            // columns. Skip the walk through fill until an L multiplier
            // actually changes. Stage-entry pivot checks still apply.
            if !dirty && any_lower_changed {
                dirty = self.u.column(k).iter().any(|&(p, _)| self.lower_changed[p]);
            }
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
            } else {
                self.lower_changed[k] = false;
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
        self.identity_pivots = self.row_perm.iter().copied().eq(0..self.row_perm.len());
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
        let perm = &self.symbolic.col_perm[..n];
        let diag = &self.u_diag[..n];
        if self.l.entries.is_empty() && self.u.entries.is_empty() {
            for k in 0..n {
                work[k] = rhs[perm[k]] / diag[k];
            }
            for (&i, &v) in self.symbolic.original_row.iter().zip(work.iter()) {
                rhs[i] = v;
            }
            return;
        }
        for k in 0..n {
            let mut v = rhs[perm[k]];
            for &(j, u) in self.u.column(k) {
                v -= u * work[j];
            }
            work[k] = v / diag[k];
        }
        // L has unit diagonal and stores row indices before numeric pivoting.
        // Scatter Pᵀ w through both the pivot permutation and the row matching.
        if self.identity_pivots {
            self.transpose_lower(rhs, work, |i| i, |k| k);
        } else {
            self.transpose_lower(rhs, work, |i| self.inv_row_perm[i], |k| self.row_perm[k]);
        }
    }

    #[inline]
    fn transpose_lower(
        &self,
        rhs: &mut [T],
        work: &mut [T],
        position: impl Fn(usize) -> usize,
        row: impl Fn(usize) -> usize,
    ) {
        for k in (0..work.len()).rev() {
            let mut v = work[k];
            for &(i, l) in self.l.column(k) {
                v -= l * work[position(i)];
            }
            work[k] = v;
            rhs[self.symbolic.original_row[row(k)]] = v;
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
        if self.symbolic.identity_scatter {
            self.values.copy_from_slice(values);
        } else {
            scatter_csr_values(values, &self.symbolic.scatter, &mut self.values);
        }
        Ok(())
    }

    #[inline(always)]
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
            } else {
                let magnitude = v.abs();
                if best == NONE
                    || magnitude > max
                    || (magnitude == max
                        && self.symbolic.original_row[i] < self.symbolic.original_row[best])
                {
                    best = i;
                    max = magnitude;
                }
            }
        }
        if max == 0. && best == k {
            if let Some(diag) = T::shunt_pivot(self, k) {
                self.x[k] = diag;
                self.check_pivot[k] = true;
                max = diag.abs();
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
            let p = *p;
            let v = std::mem::take(&mut self.x[self.row_perm[p]]);
            *u = v;
            if !v.is_finite() {
                return None;
            }
            update(&mut self.x, self.l.column(p), v);
        }
        let pivot = self.row_perm[k];
        let diag = std::mem::take(&mut self.x[pivot]);
        let lower = self.l.column_mut(k);
        let (max, ratio) = diag.fixed_pivot(lower.iter().map(|&(i, _)| self.x[i]))?;
        if stage_entry && pivot != k {
            // Fresh factor prefers an available, healthy matched diagonal.
            // Otherwise it takes the largest candidate, ties by original row.
            if (self.inv_row_perm[k] > k && healthy(self.x[k], max))
                || diag.abs() != max
                || lower.iter().any(|&(i, _)| {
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
        for (i, l) in lower {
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

/// Shared only by sweeps of the same immutable CSC pattern. Numeric
/// factors and pivot history always start fresh in each workspace.
#[derive(Default)]
pub(crate) struct ComplexSymbolicCache(std::sync::OnceLock<Arc<GpSymbolic>>);

impl ComplexSymbolicCache {
    pub(crate) fn workspace(&self, pattern: &CscPattern) -> Result<ComplexGpLu> {
        if let Some(symbolic) = self.0.get() {
            return ComplexGpLu::from_symbolic(Arc::clone(symbolic));
        }
        let lu = ComplexGpLu::analyze(pattern)?;
        self.0.get_or_init(|| Arc::clone(&lu.symbolic));
        Ok(lu)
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
pub(crate) fn max_abs(initial: f64, mut values: impl Iterator<Item = f64>) -> f64 {
    // Reduce pairs before extending the dependency chain. This also avoids
    // a costly emulated packed u64 maximum on baseline x86-64.
    let mut peak = initial.abs().to_bits();
    while let Some(a) = values.next() {
        let a = a.abs().to_bits();
        let Some(b) = values.next() else {
            return f64::from_bits(peak.max(a));
        };
        peak = peak.max(a.max(b.abs().to_bits()));
    }
    f64::from_bits(peak)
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
    #[inline(always)]
    fn normalize(diag: f64, lower: &mut [f64]) -> f64 {
        let Some((_, ratio)) = diag.fixed_pivot(lower.iter().copied()) else {
            return 0.;
        };
        for v in lower {
            *v /= diag;
        }
        ratio
    }
    // A diagonal block of width 1..=4 has at most three multipliers per
    // pivot. Expose the exact lengths to both the pivot check and division.
    match lower {
        [] => f64::from(diag.is_finite() && diag != 0.),
        a @ [_] => normalize(diag, a),
        a @ [_, _] => normalize(diag, a),
        a @ [_, _, _] => normalize(diag, a),
        _ => normalize(diag, lower),
    }
}

#[inline]
fn update<T: Scalar>(x: &mut [T], column: &[Entry<T>], u: T) {
    for &(i, l) in column {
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
            identity_pivots: false,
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
        let (col_perm, ends) = if T::BLOCK_AMD {
            ordering::btf_amd(&sorted, &matched)
        } else {
            (ordering::amd(&sorted, &matched), Vec::new())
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
        let mut first = 0;
        let small_blocks = if ends.iter().all(|&end| {
            let dense = end - first <= 4
                && (first..end).all(|k| {
                    ordered.row_idx[ordered.column(k)]
                        .iter()
                        .copied()
                        .eq(first..end)
                });
            first = end;
            dense
        }) {
            ends
        } else {
            Vec::new()
        };
        // Preserve a no-allocation repivot for small matrices. On large
        // connected patterns the arbitrary-pivot bound can be quadratic.
        let (l, u) = if n <= 256 {
            fill_bounds(&ordered)?
        } else {
            (slots, slots)
        };
        Self::from_symbolic(Arc::new(GpSymbolic {
            ordered,
            identity_scatter: scatter.iter().copied().eq(0..slots),
            scatter,
            col_perm,
            small_blocks,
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

    fn plan_metadata(&self) -> Option<LuPlanMetadata> {
        if !self.valid {
            return None;
        }
        // A strict U entry at row p visits every strict L slot in column p.
        // Count from the installed offsets, including structural zeros.
        let products = self
            .u
            .entries
            .iter()
            .map(|&(p, _)| (self.l.ptr[p + 1] - self.l.ptr[p]) as u64)
            .sum();
        let n = self.symbolic.ordered.n;
        let lower = self.l.entries.len();
        let upper = self.u.entries.len();
        Some(LuPlanMetadata {
            dimension: n,
            lower_nnz: n + lower,
            upper_nnz: n + upper,
            off_block_nnz: 0,
            cost: ordering::SymbolicCostModel::new(n, lower, upper, products),
        })
    }
}

impl<T: Scalar> GilbertPeierls<T> {
    // HELIX can gather a separate Newton RHS directly on a pivoted retry.
    fn gather_rhs(&self, rhs: &[T], work: &mut [T]) {
        assert!(self.valid, "solve requires a successful factorization");
        let n = self.symbolic.ordered.n;
        assert_eq!(rhs.len(), n);
        assert_eq!(work.len(), n);
        if self.identity_pivots {
            for (v, &i) in work.iter_mut().zip(&self.symbolic.original_row) {
                *v = rhs[i];
            }
        } else {
            for (v, &i) in work.iter_mut().zip(&self.row_perm) {
                *v = rhs[self.symbolic.original_row[i]];
            }
        }
    }

    fn substitute(&self, work: &mut [T], out: &mut [T]) {
        if T::BLOCK_AMD && !self.symbolic.small_blocks.is_empty() {
            let mut first = 0;
            for &end in &self.symbolic.small_blocks {
                match end - first {
                    1 => out[self.symbolic.col_perm[first]] = work[first] / self.u_diag[first],
                    2 => self.solve_block::<2>(first, work, out),
                    3 => self.solve_block::<3>(first, work, out),
                    4 => self.solve_block::<4>(first, work, out),
                    _ => unreachable!(),
                }
                first = end;
            }
            return;
        }
        let n = work.len();
        if self.identity_pivots {
            for k in 0..n {
                let v = work[k];
                for &(i, l) in self.l.column(k) {
                    work[i] -= l * v;
                }
            }
        } else {
            for k in 0..n {
                let v = work[k];
                for &(i, l) in self.l.column(k) {
                    work[self.inv_row_perm[i]] -= l * v;
                }
            }
        }
        let perm = &self.symbolic.col_perm[..n];
        let diag = &self.u_diag[..n];
        for k in (0..n).rev() {
            let v = work[k] / diag[k];
            out[perm[k]] = v;
            // Each destination occurs once in a U column. Visit the tail
            // first to issue updates near the next division early.
            for &(j, u) in self.u.column(k).iter().rev() {
                work[j] -= u * v;
            }
        }
    }

    // No couplings enter or leave these blocks. Each column has exactly
    // N-1-k lower and k upper entries, in the original DFS order. Keep the
    // divisions and every multiply/subtract (even for signed zeros).
    #[inline(always)]
    fn solve_block<const N: usize>(&self, first: usize, work: &mut [T], out: &mut [T]) {
        let x = work[first..].first_chunk_mut::<N>().unwrap();
        let diag = self.u_diag[first..].first_chunk::<N>().unwrap();
        let perm = self.symbolic.col_perm[first..].first_chunk::<N>().unwrap();
        let len = N * (N - 1) / 2;
        let lower = &self.l.entries[self.l.ptr[first]..][..len];
        let upper = &self.u.entries[self.u.ptr[first]..][..len];
        let mut slot = 0;
        for k in 0..N {
            let v = x[k];
            for _ in k + 1..N {
                let (i, l) = lower[slot];
                x[self.inv_row_perm[i] - first] -= l * v;
                slot += 1;
            }
        }
        for k in (0..N).rev() {
            let v = x[k] / diag[k];
            out[perm[k]] = v;
            slot -= k;
            for &(i, u) in &upper[slot..slot + k] {
                x[i - first] -= u * v;
            }
        }
    }
}

#[cfg(test)]
#[path = "sparse_lu_tests.rs"]
mod tests;

#[cfg(test)]
mod shunt_tests {
    use super::*;

    #[test]
    fn stamping_roundoff_cannot_ground_a_floating_island() -> Result<()> {
        // The parallel stamps straddle the 0.75 S stamp on the second
        // diagonal, but accumulate together on the off-diagonal.
        let mut entries = Vec::new();
        for (i, j, g) in [(0, 1, 0.3), (1, 2, 0.75), (0, 1, 0.9), (2, 3, 4.)] {
            entries.extend([(i, i, g), (j, j, g), (i, j, -g), (j, i, -g)]);
        }
        let (p, a) = CscPattern::try_from_triplets::<false>(4, &entries)?;
        assert_eq!(a[3] - 1.95, f64::EPSILON);
        let mut lu = GpLu::analyze(&p)?;
        let err = lu.factor(&a).unwrap_err();
        assert!(err.to_string().contains("singular sparse pivot"), "{err}");
        assert_eq!(lu.x, [0.; 4]);
        Ok(())
    }

    #[test]
    fn parallel_stamps_cannot_ground_a_floating_island() -> Result<()> {
        let mut entries = Vec::new();
        let mut stamp = |i, j, g: f64| {
            entries.extend([(i, i, g), (j, j, g), (i, j, -g), (j, i, -g)]);
        };
        stamp(1, 2, 1024.);
        for _ in 0..64 {
            stamp(0, 1, 1. + 5. * 2_f64.powi(-45));
        }
        stamp(2, 3, 65536.);
        let (p, a) = CscPattern::try_from_triplets::<false>(4, &entries)?;
        // Only the diagonal at node 1 accumulates the small stamps on top of 1024 S.
        assert_eq!(a[p.column(1)].iter().sum::<f64>(), 24. * 2_f64.powi(-42));
        let mut lu = GpLu::analyze(&p)?;
        let err = lu.factor(&a).unwrap_err();
        assert!(err.to_string().contains("singular sparse pivot"), "{err}");
        assert_eq!(lu.x, [0.; 4]);
        Ok(())
    }

    #[test]
    fn floating_gate_cannot_reuse_the_drain_pivot() -> Result<()> {
        let (gm, gd) = (0.01, 0.001);
        let (p, a) = CscPattern::try_from_triplets::<true>(
            2,
            &[(0, 0, 0.), (0, 1, 0.), (1, 0, gm), (1, 1, gd)],
        )?;
        let mut lu = GpLu::analyze(&p)?;
        let err = lu.factor(&a).unwrap_err();
        assert!(err.to_string().contains("singular sparse pivot"), "{err}");
        assert_eq!(lu.row_perm[0], 1);
        // The search already skips used rows. Check recovery independently.
        assert_eq!(lu.shunt_pivot(1), None);
        assert_eq!(lu.x, [0.; 2]);
        Ok(())
    }

    fn chain(g: f64, c: f64, shunt: f64) -> (CscPattern, [f64; 7]) {
        let pattern = CscPattern {
            n: 3,
            col_ptr: vec![0, 2, 5, 7],
            row_idx: vec![0, 1, 0, 1, 2, 1, 2],
        };
        (pattern, [g + shunt, -g, -g, g + c, -c, -c, c])
    }

    #[test]
    fn subnormal_recovered_pivot_is_rejected() -> Result<()> {
        let g = f64::MIN_POSITIVE;
        // Clear the stamping guard so recovery reaches the is_normal check.
        let (p, a) = chain(g, g * 2_f64.powi(25), 4096. * f64::EPSILON * g);
        let mut lu = GpLu::analyze(&p)?;
        let err = lu.factor(&a).unwrap_err();
        assert!(err.to_string().contains("singular sparse pivot"), "{err}");
        Ok(())
    }

    fn check_against_fresh(lu: &GpLu, p: &CscPattern, a: &[f64]) -> Result<()> {
        let mut fresh = GpLu::analyze(p)?;
        fresh.factor(a)?;
        assert!(same_stamp(&lu.u_diag, &fresh.u_diag));
        let solve = |lu: &GpLu| {
            let mut x = [1., -2., 3.];
            let mut y = x;
            lu.solve(&mut x, &mut [0.; 3]);
            lu.solve_transpose(&mut y, &mut [0.; 3]);
            (x.map(f64::to_bits), y.map(f64::to_bits))
        };
        assert_eq!(solve(lu), solve(&fresh));
        Ok(())
    }

    #[test]
    fn rejected_shunt_leaves_clean_scratch_for_refactor() -> Result<()> {
        // The inexact branch sum 0.1 + 0.7 rejects recovery mid-scan.
        let (p, mut a) = chain(0.1, 0.7, 0.);
        let mut lu = GpLu::analyze(&p)?;
        let err = lu.factor(&a).unwrap_err();
        assert!(err.to_string().contains("singular sparse pivot"), "{err}");
        assert_eq!(lu.x, [0.; 3]);

        // Reinstall a valid factor before using the locked-pivot update.
        a[0] += 1.;
        lu.factor(&a)?;
        check_against_fresh(&lu, &p, &a)?;
        a[0] += 1.;
        assert_eq!(lu.refactor(&a)?, RefactorStatus::Reused);
        check_against_fresh(&lu, &p, &a)
    }

    #[test]
    fn positive_shunt_update_matches_fresh_factor() -> Result<()> {
        let (p, mut a) = chain(10., 2_f64.powi(25), 1e-9);
        let mut lu = GpLu::analyze(&p)?;
        let source = inverse(&lu.symbolic.scatter);
        lu.factor(&a)?;
        let previous = lu.u_diag[2];
        a[0] = 10. + 2e-9;
        lu.update_stage(1, |s| a[source[s]])?;
        assert_ne!(lu.u_diag[2], previous);
        check_against_fresh(&lu, &p, &a)
    }

    #[test]
    fn grounded_chain_sweep_recovers_the_reference_voltage() -> Result<()> {
        // All 100 shunts survive stamping but disappear in the Schur update.
        for g in [1., 4., 10., 100., 1000.] {
            for shunt in [1e-9, 3e-9, 1e-8, 3e-8, 1e-7] {
                for power in 30..=33 {
                    let (p, a) = chain(g, 2_f64.powi(power), shunt);
                    let mut lu = GpLu::analyze(&p)?;
                    lu.factor(&a)?;
                    assert!(lu.check_pivot[2]);
                    // Inject the stamped shunt current for exactly 1 V.
                    let mut x = [a[0] - g, 0., 0.];
                    lu.solve(&mut x, &mut [0.; 3]);
                    assert_eq!(x, [1.; 3], "g={g} shunt={shunt} C/h=2^{power}");
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
#[test]
fn refactor_rechecks_a_series_return_even_with_unchanged_multipliers() -> Result<()> {
    // An unrelated grounded node precedes the contact and capacitor.
    let pattern = CscPattern {
        n: 4,
        col_ptr: vec![0, 1, 3, 6, 8],
        row_idx: vec![0, 1, 2, 1, 2, 3, 2, 3],
    };
    let c = 2_f64.powi(25);
    let mut values = [1., 10., -10., -10., c + 10., -c, -c, c];
    let mut lu = GpLu::analyze(&pattern)?;
    let source = inverse(&lu.symbolic.scatter);
    for iter in [0, 1] {
        values[1] = 10. + 1e-9;
        lu.factor(&values)?;
        // Inject exactly the current that holds all three nodes at 1 V.
        let mut x = [0., values[1] - 10., 0., 0.];
        lu.solve(&mut x, &mut [0.; 4]);
        assert_eq!(x, [0., 1., 1., 1.]);

        // Opening the return leaves the last multiplier at -1.
        values[1] = 10.;
        let err = lu.update_stage(iter, |s| values[source[s]]).unwrap_err();
        assert!(err.to_string().contains("singular sparse pivot"), "{err}");
        assert!(!lu.valid);
    }
    Ok(())
}

#[cfg(test)]
#[test]
fn small_btf_sweeps_match_general_dfs_after_pivoting() -> Result<()> {
    let mut pattern = CscPattern {
        n: 10,
        col_ptr: vec![0],
        row_idx: Vec::new(),
    };
    let mut values = Vec::new();
    for (start, end) in [(0, 1), (1, 3), (3, 6), (6, 10)] {
        for j in start..end {
            for i in (start..end).rev() {
                pattern.row_idx.push(i);
                // Reverse the dominant diagonal to force nontrivial pivots.
                values.push(if i + j == start + end - 1 {
                    -5.
                } else if i == j {
                    -0.
                } else {
                    (i + j) as f64 * 0.01
                });
            }
            pattern.col_ptr.push(values.len());
        }
    }
    let mut lu = GpLu::analyze(&pattern)?;
    assert_eq!(lu.symbolic.small_blocks, [1, 3, 6, 10]);
    lu.factor(&values)?;
    values[0] = 4.;
    assert_eq!(lu.refactor(&values)?, RefactorStatus::Reused);
    let rhs = [-0., 0.5, 0., -0., 0.1, 1e-20, 1e17, -1., 0.7, -1e17];
    let mut actual = rhs;
    lu.solve(&mut actual, &mut [0.; 10]);
    Arc::get_mut(&mut lu.symbolic).unwrap().small_blocks.clear();
    let mut expected = rhs;
    lu.solve(&mut expected, &mut [0.; 10]);
    assert_eq!(actual.map(f64::to_bits), expected.map(f64::to_bits));
    Ok(())
}

#[cfg(test)]
#[test]
fn stale_lu_newton_resizes_krylov_in_both_directions() -> Result<()> {
    let mut scratch = stale_lu_gmres::Krylov::for_newton(1);
    for n in [32, 2] {
        let mut a = Matrix::new(n);
        for i in 0..n {
            a.add(i, i, 1.);
        }
        let pattern = CscPattern::from_matrix(&a)?.pattern;
        let mut lu = crate::linear::SparseFactor::analyze(&a)?;
        lu.factor(&a)?;
        let mut b = vec![0.; n];
        b[n - 1] = 1.;
        assert_eq!(
            scratch.try_newton(&lu, 1., &pattern, &vec![1.; n], &b),
            Some(b.as_slice())
        );
    }
    Ok(())
}

#[cfg(test)]
#[test]
fn stale_lu_newton_checks_live_residual_and_support() -> Result<()> {
    let mut a = Matrix::new(2);
    a.add(0, 0, 3.);
    a.add(0, 1, 1e12);
    a.add(1, 1, 1.);
    let p = CscPattern::from_matrix(&a)?.pattern;
    let mut lu = crate::linear::SparseFactor::analyze(&a)?;
    lu.factor(&a)?;
    let mut w = stale_lu_gmres::Krylov::for_newton(2);
    // The rounded product 3 * (-1e12 / 3) cancels 1e12. Its exact
    // residual exceeds 1e-5 despite a tiny componentwise backward error.
    let trial =
        |w: &mut stale_lu_gmres::Krylov, values, b| w.try_newton(&lu, 1., &p, values, b).is_none();
    assert!(trial(&mut w, &[3., 1e12, 1.], &[0., 1.]));
    assert!(trial(&mut w, &[3., 0., 0.], &[1., 0.]));
    assert!(trial(&mut w, &[3., f64::NAN, 1.], &[1., 0.]));
    assert!(trial(&mut w, &[3., 0., 1.], &[f64::INFINITY, 0.]));
    let x = w.try_newton(&lu, 1., &p, &[6., 0., 1.], &[1., 0.]).unwrap();
    assert_eq!(x, [1. / 6., 0.]);
    let stats = w.lu_stats(lu.stats());
    assert_eq!((stats.gmres_hits, stats.gmres_fallbacks), (1, 4));
    Ok(())
}

#[cfg(test)]
#[test]
fn clones_share_analysis_and_solve_independently() -> Result<()> {
    let pattern = CscPattern {
        n: 4,
        col_ptr: vec![0, 2, 5, 8, 10],
        row_idx: vec![0, 1, 0, 1, 2, 1, 2, 3, 2, 3],
    };
    let values = [5., -0.5, 2., 4., 1., -1., 3., 1., 0.25, 2.];
    let analyzed = GpLu::analyze(&pattern)?;
    let mut parent = analyzed.clone();
    assert!(Arc::ptr_eq(&parent.symbolic, &analyzed.symbolic));
    parent.factor(&values)?;
    assert!(!analyzed.valid);
    let solve = |lu: &GpLu| {
        let mut x = [0.1, -0., 0.3, -1.];
        let mut y = x;
        let mut work = [0.; 4];
        lu.solve(&mut x, &mut work);
        lu.solve_transpose(&mut y, &mut work);
        (x.map(f64::to_bits), y.map(f64::to_bits))
    };
    let expected = solve(&parent);
    std::thread::scope(|scope| {
        for lane in 0..8 {
            let mut worker = parent.clone();
            let original = &parent;
            let pattern = &pattern;
            scope.spawn(move || {
                assert!(Arc::ptr_eq(&worker.symbolic, &original.symbolic));
                assert!(Arc::ptr_eq(&worker.l.ptr, &original.l.ptr));
                assert!(Arc::ptr_eq(&worker.u.ptr, &original.u.ptr));
                assert_ne!(worker.l.entries.as_ptr(), original.l.entries.as_ptr());
                assert_ne!(worker.x.as_ptr(), original.x.as_ptr());
                assert_eq!(solve(&worker), expected);
                let mut stamp = values;
                stamp[0] += (lane + 1) as f64;
                assert_eq!(worker.refactor(&stamp).unwrap(), RefactorStatus::Reused);
                assert!(Arc::ptr_eq(&worker.l.ptr, &original.l.ptr));
                assert_ne!(solve(&worker), expected);
                stamp[0] = 0.;
                assert_eq!(worker.refactor(&stamp).unwrap(), RefactorStatus::Repivoted);
                let mut fresh = GpLu::analyze(pattern).unwrap();
                fresh.factor(&stamp).unwrap();
                assert_eq!(solve(&worker), solve(&fresh));
            });
        }
    });
    assert_eq!(solve(&parent), expected);
    assert_eq!(parent.stats().repivots, 0);
    Ok(())
}
