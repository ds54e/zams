//! Sparse LU backends, solver profiling and circuit rank verification.
//!
//! Stage entry uses fresh-factor pivot semantics. Cached numeric columns may
//! implement that factorization when their inputs and pivot choices agree.
//! Later Newton iterations can refactor in the locked elimination order.

use crate::{
    error,
    linear::{Matrix, RankPolicy},
    RankFailure, RankProbe, Result,
};
use zams_lin::sparse_lu::{
    check_offsets, compact, matching, panel, passes_threshold, pivot_warning_threshold,
};
pub(crate) use zams_lin::sparse_lu::{
    inverse_norm_1, match_columns, max_abs, same_stamp, REPIVOT_ITER,
};
pub use zams_lin::sparse_lu::{
    scatter_csr_values, CscPattern, LuStats, PatternMap, RefactorStatus, SparseLuMode,
    StructuralSingularity,
};
mod helix;
pub(crate) mod ldl;
pub mod mixed_precision;
pub(crate) mod ordering;
pub(crate) mod passive_rank;
mod solve_plan;
pub mod stale_lu_gmres;
pub mod supernodal;
#[cfg(test)]
mod triplets;
pub mod woodbury;
pub mod woodbury_telemetry;
pub use helix::HelixLu;
pub(crate) use helix::{storage_slots, FactorShape, JacobianChanges, PackedPlan, Symbolic};
pub use ordering::{NdBlock, NdEliminationSummary};
pub(crate) use solve_plan::Reach;
use std::sync::Arc;
use zams_pattern::inverse;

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
#[cfg(test)]
use crate::policy::LU_PIVOT_TOL as PIVOT_TOL;
pub(crate) use zams_lin::sparse_lu::NoiseAdjointScratch;
use zams_lin::sparse_lu::{Columns, FactorProfile, GpSymbolic, RankVerifier};
pub use zams_lin::sparse_lu::{LuPlanMetadata, SparseLuBackend};

#[doc(hidden)]
#[derive(Clone, Copy)]
pub struct SolverProfile;

impl FactorProfile for SolverProfile {
    fn enter_factor() -> impl Sized {
        crate::profiling::Stage::Factor.enter()
    }
}

impl RankVerifier for SolverProfile {
    type Policy = RankPolicy;
    const STRICT: RankPolicy = RankPolicy::Strict;
    fn verify(
        orig_pattern: &CscPattern,
        orig_values: &[f64],
        rhs: &[f64],
        x: &mut [f64],
        residual: &mut [f64],
        policy: RankPolicy,
        solve: impl FnOnce(&[f64]) -> Result<Vec<f64>>,
    ) -> Result<f64> {
        let mut live = Matrix::new(orig_pattern.n);
        for j in 0..orig_pattern.n {
            for s in orig_pattern.column(j) {
                live.add(orig_pattern.row_idx[s], j, orig_values[s]);
            }
        }
        crate::linear::verify_refined(&live, rhs, x, residual, None, policy, 1, solve)
    }
}

pub type GilbertPeierls<T> = zams_lin::sparse_lu::GilbertPeierls<T, SolverProfile>;
pub type GpLu = GilbertPeierls<f64>;
pub type ComplexGpLu = GilbertPeierls<crate::Complex64>;
pub(crate) type StoredLu = zams_lin::sparse_lu::StoredLu<SolverProfile>;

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
    verify_observed(
        a,
        b,
        x,
        residual,
        referenced,
        require_rank,
        policy,
        workers,
        None,
        None,
    )
}

impl RankProbe {
    fn failed(size: usize, (row, column): (usize, usize), reason: RankFailure) -> Self {
        Self {
            size,
            row,
            column,
            rcond: 0.,
            tau: crate::linear::rank_threshold(size),
            weak_rank: true,
            weak_tie: false,
            grounded: false,
            wire: false,
            unresolved_cut: false,
            failure: Some(reason),
            reduced: None,
        }
    }
}

pub(crate) type Certify<'a> = dyn Fn(&[(usize, usize)]) -> Option<(usize, f64)> + Sync + 'a;
pub(crate) type RankLog = std::sync::Mutex<Vec<RankProbe>>;

#[allow(clippy::too_many_arguments)]
pub(crate) fn verify_observed(
    a: &Matrix,
    b: &[f64],
    x: &[f64],
    residual: &[f64],
    referenced: &[crate::linear::Reference],
    require_rank: bool,
    policy: RankPolicy,
    workers: usize,
    log: Option<&RankLog>,
    endpoint: Option<&Certify<'_>>,
) -> Result<()> {
    with_verification(a, |scratch| {
        scratch.prepare(a).inspect_err(|_| {
            if let Some(log) = log {
                log.lock().unwrap().push(RankProbe::failed(
                    a.dim(),
                    (0, 0),
                    RankFailure::Structural,
                ));
            }
        })?;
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
                log,
                endpoint,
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
    log: Option<&RankLog>,
    endpoint: Option<&Certify<'_>>,
) -> Result<()> {
    let BlockWork {
        matching,
        rhs,
        work,
        probe,
        values: v,
        ..
    } = scratch;
    let mut conditioning_failure = None;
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
            assigned.ok_or_else(|| {
                if let Some(log) = log {
                    log.lock()
                        .unwrap()
                        .push(RankProbe::failed(n, pairs[0], RankFailure::Pivot));
                }
                error("singular numeric block")
            })?;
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
        // A long passive wire can have a small rcond solely because its
        // resolved end conductances are spread over many nodes. Prove
        // rank from the actual stamp, then still check island drift and
        // the residual of this particular solution.
        let weak_rank = rcond <= 2. * crate::linear::rank_threshold(n);
        let resolved_shunt = |branch_threshold| {
            rcond.is_finite()
                && rcond > 0.
                && shunted_conductance_block(
                    a,
                    pairs,
                    pattern,
                    &certificate.original,
                    branch_threshold,
                )
        };
        // Require strong internal branches on a forward solve. A weak
        // tie between two islands can conceal an offset on just one of
        // them even when their combined shunt is well resolved.
        let wire = policy == RankPolicy::Strict
            && weak_rank
            && (resolved_shunt(f64::EPSILON.sqrt())
                || (weak_tie
                    && rcond.is_finite()
                    && rcond > 0.
                    && passive_rank::grounded_wires(a, pairs, referenced)));
        // A weakly tied island can follow an erroneous active voltage
        // exactly, leaving no residual on the island itself. Propagate the
        // signed residual of the whole block through the equilibrated LU.
        // Projecting the correction onto each island accounts for the actual
        // coupling without amplifying unrelated roundoff by the worst mode.
        let unresolved_cut = if !weak_tie {
            false
        } else if weak_rank && !wire {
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
        let rank_loss = !grounded && !wire && rcond <= crate::linear::rank_threshold(n);
        let reject_rank = match policy {
            RankPolicy::Strict => {
                let eligible = rank_loss
                    && lu.valid
                    && rcond > 256. * f64::EPSILON
                    && !weak_tie
                    && !unresolved_cut
                    && relative <= crate::linear::RELATIVE_LIMIT;
                rank_loss && !(eligible && contracts(lu, probe, rhs, work))
            }
            RankPolicy::Adjoint => rank_loss,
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
            && resolved_shunt(crate::linear::rank_threshold(1));
        let inaccurate = rcond <= f64::EPSILON.sqrt() && relative > crate::linear::RELATIVE_LIMIT;
        // The callback exists only on an unlimited, released DC stamp.
        // Neither Newton nor the fallback on transformed rows can use it.
        let retryable = reject_rank
            && policy == RankPolicy::Strict
            && lu.valid
            && rcond.is_finite()
            && rcond > 0.
            && !weak_tie
            && !unresolved_cut
            && !inaccurate;
        let reduced = if retryable {
            endpoint.and_then(|certify| certify(pairs))
        } else {
            None
        };
        if let Some(log) = log {
            let failure = if !lu.valid || rcond <= 0. || !rcond.is_finite() {
                Some(RankFailure::Pivot)
            } else if unresolved_cut && !shunted {
                Some(RankFailure::PhysicalDrift)
            } else if reject_rank && !shunted && reduced.is_none() {
                Some(RankFailure::Conditioning)
            } else {
                inaccurate.then_some(RankFailure::BackwardError)
            };
            log.lock().unwrap().push(RankProbe {
                size: n,
                rcond,
                tau: crate::linear::rank_threshold(n),
                weak_rank,
                weak_tie,
                grounded,
                wire,
                unresolved_cut,
                failure,
                reduced,
                row: pairs[0].0,
                column: pairs[0].1,
            });
        }
        if (suspect && !shunted && reduced.is_none()) || inaccurate {
            let failure = error(format!("singular matrix block (size={n}, MC64 rcond={rcond:e}, relative residual={relative:e})"));
            // A KCL retry changes the whole stamp. During an endpoint
            // audit keep looking for a hard veto in later BTF blocks.
            if log.is_some() && retryable {
                conditioning_failure.get_or_insert(failure);
                continue;
            }
            return Err(failure);
        }
        // A failed or short-circuited verification never publishes new
        // factors. Rank policy and weak-cut tests run even on exact hits.
        certificate.valid = lu.valid && rcond.is_finite() && rcond > 0.;
    }
    conditioning_failure.map_or(Ok(()), Err)
}

// Sample I - (LU)^-1 B on the equilibrated block B. This is a
// directional check, not an upper bound on the full operator norm.
fn contracts(lu: &GpLu, probe: &mut Vec<f64>, product: &mut [f64], work: &mut [f64]) -> bool {
    let n = product.len();
    probe.resize(n, 1.);
    let symbolic = &lu.symbolic;
    // Start near the weakest pivot, then test common and differential modes.
    let mut pivot = 0;
    for k in 1..n {
        if lu.u_diag[k].abs() < lu.u_diag[pivot].abs() {
            pivot = k;
        }
    }
    probe.fill(0.);
    probe[symbolic.original_row[lu.row_perm[pivot]]] = 1.;
    lu.solve(probe, work);
    let peak = max_abs(0., probe.iter().copied());
    if !peak.is_finite() || peak == 0. {
        return false;
    }
    for value in probe.iter_mut() {
        *value /= peak;
    }
    for direction in 0..3 {
        if direction == 1 {
            probe.fill(1.);
        } else if direction == 2 {
            for value in probe.iter_mut().step_by(2) {
                *value = -1.;
            }
        }
        // LU retains B in ordered CSC even on a certificate cache hit.
        // Accumulate in original RHS coordinates, using work for low parts.
        product.fill(0.);
        work.fill(0.);
        for (k, &j) in symbolic.col_perm.iter().enumerate() {
            for slot in symbolic.ordered.column(k) {
                let i = symbolic.original_row[symbolic.ordered.row_idx[slot]];
                let a = lu.values[slot];
                let term = a * probe[j];
                let (sum, low) = crate::linear::two_sum(product[i], term);
                product[i] = sum;
                work[i] += low + a.mul_add(probe[j], -term);
            }
        }
        for (value, &tail) in product.iter_mut().zip(work.iter()) {
            *value += tail;
            if !value.is_finite() {
                return false;
            }
        }
        lu.solve(product, work);
        // Every probe has unit infinity norm.
        if !product
            .iter()
            .zip(probe.iter())
            .all(|(x, v)| (x - v).abs() <= 0.125)
        {
            return false;
        }
    }
    true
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
    branch_threshold: f64,
) -> bool {
    let mut shunt = 0.;
    let mut weakest = f64::INFINITY;
    let mut uncertainty = 0.;
    for (k, &(i, j)) in pairs.iter().enumerate() {
        let d = a.get(j, j);
        if i != j || d <= 0. {
            return false;
        }
        let margin = branch_threshold * d;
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

#[cfg(test)]
#[path = "sparse_lu_tests.rs"]
mod tests;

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
mod contraction_tests {
    use super::*;
    use crate::linear::{Backend, Factorization, Reference};

    const N: usize = 16;

    // Extracted wire with a weak asymmetric device stamp. Powers of two
    // keep the unit-voltage solution and its residual exactly representable.
    fn wires(count: usize, bias: f64) -> (Matrix, Vec<f64>) {
        let mut a = Matrix::new(count * N);
        let mut b = vec![0.; a.dim()];
        for start in (0..a.dim()).step_by(N) {
            let end = start + N - 1;
            for i in start..end {
                a.add(i, i, 8.);
                a.add(i + 1, i + 1, 8.);
                a.add(i, i + 1, -8.);
                a.add(i + 1, i, -8.);
            }
            let gm = 2f64.powi(-40);
            a.add(end, end, gm);
            a.add(end, start, -gm);
            a.add(start, start, bias);
            b[start] = bias;
        }
        a.freeze();
        (a, b)
    }

    #[test]
    fn strict_mid_band_is_bit_identical_across_workers() -> Result<()> {
        // Enough independent blocks to exercise all eight verification lanes.
        let (a, b) = wires(64, 2f64.powi(-34));
        let mut baseline = None;
        for workers in [1, 4, 8] {
            let log = RankLog::default();
            verify_observed(
                &a,
                &b,
                &vec![1.; a.dim()],
                &vec![0.; a.dim()],
                &vec![Reference::Ordinary; a.dim()],
                true,
                RankPolicy::Strict,
                workers,
                Some(&log),
                None,
            )?;
            let records = log.into_inner().unwrap();
            assert_eq!(records.len(), 64);
            for r in records {
                assert!(
                    r.rcond > 256. * f64::EPSILON && r.rcond <= r.tau,
                    "{}",
                    r.rcond
                );
                assert!(!r.grounded && !r.wire && r.failure.is_none());
            }
            let mut factor = Factorization::with_workers(&a, &Backend::Sparse, workers)?;
            let (x, _) = factor.solve_checked(&a, &b)?;
            assert!(x.iter().all(|v| (v - 1.).abs() < 0.01));
            let bits: Vec<_> = x.into_iter().map(f64::to_bits).collect();
            assert_eq!(baseline.get_or_insert_with(|| bits.clone()), &bits);
        }
        Ok(())
    }

    #[test]
    fn disconnected_singular_blocks_are_rejected() {
        for sign in [-1., 1.] {
            // Isolate a floating resistor or two duplicate equations
            // from a well-constrained first node.
            let mut a = Matrix::new(3);
            a.add(0, 0, 1.);
            a.add(1, 1, 1.);
            a.add(1, 2, sign);
            a.add(2, 1, sign);
            a.add(2, 2, 1.);
            a.freeze();
            let err = verify_blocks(
                &a,
                &[0.; 3],
                &[0.; 3],
                &[0.; 3],
                &[Reference::Ordinary; 3],
                true,
                RankPolicy::Strict,
            )
            .unwrap_err();
            assert!(err.to_string().contains("singular matrix block"), "{err}");
        }
    }

    #[test]
    fn contraction_rejects_bad_factors_and_nonfinite_products() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 1.);
        a.add(1, 1, 1.);
        let mut lu = GpLu::analyze(&CscPattern::from_matrix(&a)?.pattern)?;
        lu.load(&[1., 1.])?;
        lu.factor_fresh_loaded()?;
        let mut check = |value| {
            lu.values[0] = value;
            contracts(&lu, &mut Vec::new(), &mut [0.; 2], &mut [0.; 2])
        };
        assert!(check(1.125));
        assert!(!check(1.125_f64.next_up()));
        assert!(!check(f64::NAN));
        Ok(())
    }

    #[test]
    fn contraction_preserves_rank_vetoes() {
        let mid = 2f64.powi(-34);
        for (bias, policy, weak, residual) in [
            (mid, RankPolicy::Adjoint, false, 0.),
            (mid, RankPolicy::Strict, true, 0.),
            (mid, RankPolicy::Strict, false, mid),
            (mid / 16., RankPolicy::Strict, false, 0.),
            (0., RankPolicy::Strict, false, 0.),
        ] {
            let (a, b) = wires(1, bias);
            let mut references = [Reference::Ordinary; N];
            if weak {
                references[N - 1] = Reference::WeakTie(N - 1);
            }
            let log = RankLog::default();
            let err = verify_observed(
                &a,
                &b,
                &[1.; N],
                &[residual; N],
                &references,
                true,
                policy,
                1,
                Some(&log),
                None,
            )
            .unwrap_err();
            assert!(err.to_string().contains("singular matrix block"), "{err}");
            let records = log.into_inner().unwrap();
            let r = &records[0];
            assert_eq!(r.rcond > 256. * f64::EPSILON, bias == mid);
            assert_eq!(r.unresolved_cut, weak);
        }
    }
}
