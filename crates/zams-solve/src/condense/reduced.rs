//! Reduced-domain Newton assembly. Only the passive interior must be
//! invertible here: the passive boundary alone can legitimately float.

use super::lanczos3d::{Band, LanczosSchur, ModalPencil};
use super::{
    finite_solution, gather_slots, take_prefix, DirtySlots, PhaseTimer, ReducePhaseStats, Refresh,
    Rook, RESIDUAL_TAU, VALUE_JOB,
};
#[cfg(test)]
use super::{Kind, Plan};
use crate::circuit::circuit_components::Components;
use crate::linear::ldl_railless::{self, LdlWorkspace};
use crate::linear::{all_finite, parallel_jobs, Matrix, PlanSlot, ReducedPlan, SparseFactor};
use crate::sparse_lu::{CscPattern, PackedPlan};
use crate::{error, Result};
use std::ops::Range;
use std::sync::Arc;

#[path = "../circuit/modal.rs"]
pub(in crate::circuit) mod modal;
#[path = "rom_export.rs"]
pub(crate) mod rom_export;

// G and C are immutable within a workspace, so k's bits complete the passive key.
const CACHE_SLOTS: usize = 512;
// Keep partition eligibility independent of the per-workspace factor LRU.
const CACHE_BYTES: usize = 256 * 1024 * 1024;
const FACTOR_CACHE_BYTES: usize = 1024 * 1024 * 1024;
const PAR_MIN_COLUMN_ROWS: usize = 512;
const PAR_MIN_INTERIOR_ROWS: usize = 2_048;
// Amortize an extra cached row sum and two vector passes on large RC nets.
const MIN_CENTER_ROWS: usize = 512;
pub(in crate::circuit) const MIN_MODAL_ROWS: usize = 16;
const MAX_INTERIOR_REFINE: usize = 2;

// Bump when the passive border policy changes the partition or fallback.
pub(crate) const PASSIVE_BORDER_TAG: u64 =
    u64::from_le_bytes(*b"PBORDER5") ^ ldl_railless::FINGERPRINT;

// A coupling capacitor can join many short nets. Budget the dense
// correction and three n-vector passes per incident column before doing
// symbolic analysis or building a single inverse action. Bound each block
// separately so independent narrow nets can still share a large boundary.
pub(in crate::circuit) fn border_fits(n: usize, rows: usize, cols: usize) -> bool {
    // The three passes count traffic, not a resident n-by-cols array.
    // LDL streams four RHSs at a time (two n-vectors per parallel lane).
    // Only large interiors amortize a wider dense clique. Keep the old
    // cutoff for smaller, capacitively joined nets and cap both tiers.
    let budget = if n >= 32 * 1024 {
        CACHE_BYTES
    } else {
        CACHE_BYTES / 8
    };
    let correction = rows.saturating_mul(cols).saturating_mul(size_of::<Entry>());
    let traffic = n.saturating_mul(cols).saturating_mul(3 * size_of::<f64>());
    rows.max(cols) <= 256 && correction.saturating_add(traffic) <= budget
}

/// Breakdown of the two cumulative interior counters in `stats()`.
/// The first and second transpose solves count as reduce and expand.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct InteriorRefineStats {
    pub interior_refine_attempts_build: u64,
    pub interior_refine_recovered_build: u64,
    pub interior_refine_attempts_reduce: u64,
    pub interior_refine_recovered_reduce: u64,
    pub interior_refine_attempts_expand: u64,
    pub interior_refine_recovered_expand: u64,
}

#[derive(Clone, Copy)]
enum RefinePhase {
    Build,
    Reduce,
    Expand,
}

impl InteriorRefineStats {
    fn record(&mut self, phase: RefinePhase, log: &RefineLog) {
        let (attempts, recovered) = match phase {
            RefinePhase::Build => (
                &mut self.interior_refine_attempts_build,
                &mut self.interior_refine_recovered_build,
            ),
            RefinePhase::Reduce => (
                &mut self.interior_refine_attempts_reduce,
                &mut self.interior_refine_recovered_reduce,
            ),
            RefinePhase::Expand => (
                &mut self.interior_refine_attempts_expand,
                &mut self.interior_refine_recovered_expand,
            ),
        };
        *attempts += log.attempts;
        *recovered += log.recovered;
    }
}

// Emit one additive record per measured workspace, including workspaces
// discarded on a retry. The driver's aggregate line and keys stay unchanged.
#[derive(Default)]
struct RefineProfile(Option<InteriorRefineStats>);

impl Drop for RefineProfile {
    fn drop(&mut self) {
        use std::io::Write;
        if let Some(p) = self.0 {
            let _ = writeln!(std::io::stderr(),
                "profile InteriorRefineStats interior_refine_attempts_build={} interior_refine_recovered_build={} interior_refine_attempts_reduce={} interior_refine_recovered_reduce={} interior_refine_attempts_expand={} interior_refine_recovered_expand={}",
                p.interior_refine_attempts_build, p.interior_refine_recovered_build,
                p.interior_refine_attempts_reduce, p.interior_refine_recovered_reduce,
                p.interior_refine_attempts_expand, p.interior_refine_recovered_expand,
            );
        }
    }
}

// Each lane owns its refinement workspace. Merge only the counters and
// diagnostics in partition order, keeping the scratch for the next solve.
#[derive(Clone, Debug, Default, PartialEq)]
struct RefineLog {
    attempts: u64,
    recovered: u64,
    // Backward error before and after the first unsuccessful refinement.
    rejected: Option<(f64, f64)>,
    scratch: Vec<f64>,
    row_workers: usize,
    combined: bool,
}

impl RefineLog {
    fn merge(&mut self, other: &mut Self) {
        self.attempts += std::mem::take(&mut other.attempts);
        self.recovered += std::mem::take(&mut other.recovered);
        self.rejected = self.rejected.or(other.rejected.take());
    }
}

#[derive(Default)]
struct ColumnLane {
    log: RefineLog,
    scratch: Vec<f64>,
    corrections: Vec<Entry>,
}

impl ColumnLane {
    fn scratch(lanes: &mut Vec<Self>, len: usize) -> &mut [f64] {
        if lanes.is_empty() {
            lanes.push(Self::default());
        }
        let scratch = &mut lanes[0].scratch;
        scratch.resize(len, 0.);
        scratch
    }
}

struct Partition {
    blocks: Range<usize>,
    log: RefineLog,
    columns: Vec<ColumnLane>,
    // One entry per live A_bi row in each block. Never sum across blocks
    // here, even when consecutive rows update the same boundary node.
    transfers: Vec<(usize, f64)>,
}

#[derive(Clone, Copy)]
enum InteriorRhs<'a> {
    Reduce(&'a [f64]),
    Expand {
        history: &'a [f64],
        boundary: &'a [f64],
        same_stage: bool,
    },
    // The second transpose solve reuses the already adjusted packed RHS.
    Transpose(Option<&'a [f64]>),
}

impl<'a> InteriorRhs<'a> {
    // Gather one complete partition on its solve lane. In caller order,
    // forward solves can borrow the input until an edge changes the RHS.
    fn gather(self, order: Option<&[usize]>, start: usize, rhs: &mut [f64]) -> Option<&'a [f64]> {
        let source = match self {
            Self::Reduce(b) | Self::Expand { history: b, .. } if order.is_none() => return Some(b),
            Self::Reduce(b) | Self::Expand { history: b, .. } => b,
            Self::Transpose(b) => b?,
        };
        let rows = start..start + rhs.len();
        if let Some(order) = order {
            for (dst, &i) in rhs.iter_mut().zip(&order[rows]) {
                *dst = source[i];
            }
        } else {
            rhs.copy_from_slice(&source[rows]);
        }
        None
    }
}

/// Fixed passive RC partition, with boundary rows/columns first. Each
/// connected interior component is factored independently. A change to
/// either stamp or to the partition requires a new workspace.
pub struct PassiveSchur<const TIMED: bool = false> {
    boundary: usize,
    bb: Vec<Stamp>,
    blocks: Vec<Block>,
    // Packed interior offset -> caller's interior offset.
    order: Vec<usize>,
    ordered_interior: bool,
    build_by_column: bool,
    workers: usize,
    partitions: Vec<Partition>,
    cache: Vec<(u64, System)>,
    cached_bytes: usize,
    // Scratch is shared across coefficients. Never carry solves across stages.
    rhs: Vec<f64>,
    x: Vec<f64>,
    work: Vec<f64>,
    stats: ReducePhaseStats,
    refinements: InteriorRefineStats,
    profile: RefineProfile,
    rejected: Option<(f64, f64)>,
    // Fail this many expansions before solving anything.
    #[cfg(test)]
    reject_expansions: u32,
}

fn partition_blocks(blocks: &[Block], n: usize, workers: usize) -> Vec<Partition> {
    // One contiguous job per lane. Balance packed rows, keeping each
    // block and its mutable LDL workspace exclusively owned by one job.
    if blocks.is_empty() {
        return Vec::new();
    }
    let lanes = if n >= PAR_MIN_INTERIOR_ROWS {
        workers.min(blocks.len())
    } else {
        1
    };
    let mut start = 0;
    let mut partitions = Vec::with_capacity(lanes);
    for lane in 1..=lanes {
        let target = n / lanes * lane + (n % lanes).min(lane);
        let end = (blocks.partition_point(|b| b.range.end < target) + 1)
            .clamp(start + 1, blocks.len() - (lanes - lane));
        partitions.push(Partition {
            blocks: start..end,
            log: RefineLog::default(),
            columns: Vec::new(),
            transfers: Vec::new(),
        });
        start = end;
    }
    partitions
}

// Estimate one factorization and one solve per structural boundary column.
// A single wide SPD block can dominate even with a full set of partitions.
// Decide once per partition layout, before numeric cancellations at a given k.
fn build_by_column(blocks: &[Block], lanes: usize) -> bool {
    if lanes <= 1 {
        return true;
    }
    let mut total = 0usize;
    let mut largest = 0;
    for block in blocks {
        let n = block.range.len();
        let columns = block.ib.chunk_by(|a, b| a.i == b.i).count();
        let work = n.saturating_mul(1 + columns);
        total = total.saturating_add(work);
        if n >= PAR_MIN_COLUMN_ROWS
            && columns > 1
            && block.sparse.as_ref().is_some_and(|p| p.spd.is_some())
        {
            largest = largest.max(work);
        }
    }
    largest > total / 2
}

impl PassiveSchur {
    pub fn new(g: Matrix, c: Matrix, boundary: usize, workers: usize) -> Result<Self> {
        Self::build(g, c, boundary, workers)
    }

    /// Opt into nanosecond sub-phase totals in stats().
    pub fn new_timed(
        g: Matrix,
        c: Matrix,
        boundary: usize,
        workers: usize,
    ) -> Result<PassiveSchur<true>> {
        PassiveSchur::build(g, c, boundary, workers)
    }
}

impl<const TIMED: bool> PassiveSchur<TIMED> {
    fn build(g: Matrix, c: Matrix, boundary: usize, workers: usize) -> Result<Self> {
        if g.dim() != c.dim() || boundary == 0 || boundary >= g.dim() || workers == 0 {
            return Err(error("invalid passive Schur dimensions or worker count"));
        }
        // Use the union of both directed patterns, even when a particular
        // coefficient happens to cancel an edge or opens a capacitor.
        let n = g.dim() - boundary;
        let mut sets = Components::new(n);
        for matrix in [&g, &c] {
            for i in 0..matrix.dim() {
                for &(j, v) in matrix.row(i) {
                    if j >= matrix.dim() || !v.is_finite() {
                        return Err(error("invalid passive RC stamp"));
                    }
                    if i >= boundary && j >= boundary && i != j && v != 0. {
                        sets.join(i - boundary, j - boundary);
                    }
                }
            }
        }
        // Number blocks by first row and local pivots by original row.
        // Grow just the counts until we know the exact number of blocks.
        let mut lengths = Vec::new();
        let mut owners = vec![None; n];
        let mut local = Vec::with_capacity(n);
        for i in 0..n {
            let id = *owners[sets.root(i)].get_or_insert_with(|| {
                lengths.push(0);
                lengths.len() - 1
            });
            local.push((id, lengths[id]));
            lengths[id] += 1;
        }
        let mut start = 0;
        let mut largest = 0;
        let mut blocks = Vec::with_capacity(lengths.len());
        for len in lengths {
            largest = largest.max(len);
            blocks.push(Block {
                range: start..start + len,
                ii: Vec::with_capacity(len),
                ..Block::default()
            });
            start += len;
        }
        let mut order = vec![0; n];
        for (i, &(id, offset)) in local.iter().enumerate() {
            order[blocks[id].range.start + offset] = i;
        }

        let mut bb = Vec::new();
        for i in 0..g.dim() {
            let mut stamp = |j: usize, g, c| {
                // Store both couplings boundary-first, without assuming symmetry.
                let (dst, i, j) = match (i < boundary, j < boundary) {
                    (true, true) => (&mut bb, i, j),
                    (true, false) => {
                        let (id, col) = local[j - boundary];
                        (&mut blocks[id].bi, i, col)
                    }
                    (false, true) => {
                        let (id, row) = local[i - boundary];
                        (&mut blocks[id].ib, j, row)
                    }
                    (false, false) => {
                        let (id, row) = local[i - boundary];
                        (&mut blocks[id].ii, row, local[j - boundary].1)
                    }
                };
                dst.push(Stamp { i, j, g, c });
            };
            for &(j, v) in g.row(i) {
                if v != 0. {
                    stamp(j, v, c.get(i, j));
                }
            }
            for &(j, v) in c.row(i) {
                if v != 0. && g.get(i, j) == 0. {
                    stamp(j, 0., v);
                }
            }
        }
        let mut partitions = partition_blocks(&blocks, n, workers);
        let lanes = partitions.len();
        // Compilation depends only on the stamps of each block. Use the
        // same ordered partitions as the numeric builds and solves.
        let mut remaining = &mut blocks[..];
        let jobs = partitions.iter_mut().map(|part| {
            let blocks = take_prefix(&mut remaining, part.blocks.len());
            (blocks, &mut part.transfers)
        });
        parallel_jobs(jobs, lanes, |(blocks, transfers)| {
            let mut rows = 0;
            for block in blocks {
                rows += block.compile()?;
            }
            if lanes > 1 {
                transfers.reserve_exact(rows);
            }
            Ok(())
        })?;

        let scratch = if lanes > 1 { n } else { largest };
        Ok(Self {
            boundary,
            bb,
            build_by_column: build_by_column(&blocks, lanes),
            blocks,
            ordered_interior: order.iter().copied().eq(0..n),
            order,
            workers,
            partitions,
            cache: Vec::new(),
            cached_bytes: 0,
            rhs: vec![0.; n],
            x: vec![0.; n],
            work: vec![0.; scratch],
            stats: ReducePhaseStats::default(),
            refinements: InteriorRefineStats::default(),
            profile: RefineProfile::default(),
            rejected: None,
            #[cfg(test)]
            reject_expansions: 0,
        })
    }

    // Set up the voltage coordinates once, before the first numeric build.
    pub(in crate::circuit) fn prepare_endpoint_origins(&mut self) {
        assert!(self.cache.is_empty());
        for block in &mut self.blocks {
            if let Some(compiled) = &mut block.sparse {
                if compiled.spd.is_some() {
                    compiled.origins = NetOrigins::new(block.range.len(), &block.ii, &block.ib);
                }
            }
        }
    }

    // A failed dispatch still reports the solves that led to it.
    fn collect_logs(&mut self, phase: RefinePhase) {
        let mut total = RefineLog::default();
        for part in &mut self.partitions {
            total.merge(&mut part.log);
        }
        self.stats.interior_refine_attempts += total.attempts;
        self.stats.interior_refine_recovered += total.recovered;
        self.refinements.record(phase, &total);
        if TIMED && crate::profiling::Stage::Assembly.enter().is_some() {
            self.profile.0.get_or_insert_default().record(phase, &total);
        }
        self.rejected = total.rejected;
    }

    pub fn refinement_stats(&self) -> InteriorRefineStats {
        self.refinements
    }

    pub fn stats(&self) -> ReducePhaseStats {
        self.stats
    }

    pub fn cache_len(&self) -> usize {
        self.cache.len()
    }

    /// Prepare and borrow H_red = A_bb - A_bi A_ii^-1 A_ib for A = G + k C.
    /// Inverse actions use the cached factors, including for a new RHS.
    pub fn prepare_for_k(&mut self, k: f64) -> Result<&Matrix> {
        if !k.is_finite() {
            return Err(error("nonfinite passive integration coefficient"));
        }
        let key = k.to_bits();
        // Most recently used last. Move only the small Vec/Matrix handles.
        if let Some(index) = self.cache.iter().rposition(|entry| entry.0 == key) {
            self.stats.cache_hits += 1;
            self.cache[index..].rotate_left(1);
        } else {
            self.stats.cache_misses += 1;
            // A failed trial leaves both the contents and LRU order intact.
            let system = self
                .build_system(k)
                .inspect_err(|_| self.stats.fallbacks += 1)?;
            self.cached_bytes += system.bytes();
            self.cache.push((key, system));
            self.evict_to(FACTOR_CACHE_BYTES);
        }
        Ok(&self.cache.last().unwrap().1.h)
    }

    pub fn h_red(&mut self, k: f64) -> Result<&Matrix> {
        self.prepare_for_k(k)
    }

    // A single oversized system must remain usable. Evict only after a
    // successful build or projection, retaining the MRU at the tail.
    fn evict_to(&mut self, budget: usize) {
        let mut count = 0;
        // Bound lookup and rotation work even when each system is tiny.
        while count + 1 < self.cache.len()
            && (self.cache.len() - count > CACHE_SLOTS || self.cached_bytes > budget)
        {
            self.cached_bytes -= self.cache[count].1.bytes();
            count += 1;
        }
        self.cache.drain(..count);
    }

    fn build_system(&mut self, k: f64) -> Result<System> {
        let mut timer = PhaseTimer::<TIMED>::start();
        let mut results: Vec<_> = self.blocks.iter().map(|_| None).collect();
        // Dispatch on only one axis. In column mode the outer loop runs
        // serially, so the current block can use the entire worker budget.
        let lanes = self.partitions.len();
        let by_column = self.build_by_column;
        let column_workers = if by_column { self.workers } else { 1 };
        let mut plans = &mut self.blocks[..];
        let mut output = &mut results[..];
        let jobs = self.partitions.iter_mut().map(|part| {
            (
                take_prefix(&mut plans, part.blocks.len()),
                take_prefix(&mut output, part.blocks.len()),
                part,
            )
        });
        let built = parallel_jobs(
            jobs,
            if by_column { 1 } else { lanes },
            |(blocks, results, part)| {
                for (block, result) in blocks.iter_mut().zip(results) {
                    *result =
                        Some(block.build(k, column_workers, &mut part.log, &mut part.columns)?);
                }
                Ok(())
            },
        );
        self.collect_logs(RefinePhase::Build);
        built?;
        timer.record(&mut self.stats.schur_solve_ns);

        // Workers never update shared boundary entries. Merge complete
        // block corrections in the same order for every thread count.
        let (mut h, blocks) = if self.boundary > 256 {
            self.merge_wide(k, results)?
        } else {
            self.merge_small(k, results)?
        };
        h.freeze();
        timer.record(&mut self.stats.assemble_red_ns);
        Ok(System {
            h,
            blocks,
            csc: None,
        })
    }

    fn merge_wide(&self, k: f64, results: Vec<Option<Built>>) -> Result<(Matrix, Vec<Numeric>)> {
        let n = self.boundary;
        // Stable row buckets preserve tap order and then the original
        // block/column order, even when several blocks share a port.
        let mut rows = vec![Vec::new(); n];
        for stamp in &self.bb {
            let v = stamp.value(k)?;
            if v != 0. {
                rows[stamp.i].push((stamp.j, v));
            }
        }
        let taps: Vec<_> = rows.iter().map(Vec::len).collect();
        let mut blocks = Vec::with_capacity(results.len());
        for result in results {
            let Built {
                numeric,
                corrections,
            } = result.unwrap();
            blocks.push(numeric);
            for (i, j, v) in corrections {
                rows[i].push((j, -v));
            }
        }

        // Touch only present columns. A cancelled slot remains present.
        // As in the small merge, check each correction before the next.
        let mut sums = vec![None; n];
        let mut touched = Vec::new();
        let mut columns = vec![Vec::new(); n];
        for (i, row) in rows.iter_mut().enumerate() {
            for (p, (j, v)) in row.drain(..).enumerate() {
                let sum = match sums[j] {
                    Some(old) => old + v,
                    None => {
                        touched.push(j);
                        v
                    }
                };
                if p >= taps[i] && !sum.is_finite() {
                    return Err(error("nonfinite passive Schur complement"));
                }
                sums[j] = Some(sum);
            }
            for j in touched.drain(..) {
                columns[j].push((i, sums[j].take().unwrap()));
            }
        }
        // Scatter back in column order for sorted CSR in linear time.
        for (j, column) in columns.into_iter().enumerate() {
            for (i, v) in column {
                rows[i].push((j, v));
            }
        }
        let mut h = Matrix::new(n);
        for (i, row) in rows.into_iter().enumerate() {
            h.replace_row(i, row);
        }
        Ok((h, blocks))
    }

    fn merge_small(
        &mut self,
        k: f64,
        results: Vec<Option<Built>>,
    ) -> Result<(Matrix, Vec<Numeric>)> {
        // The set of taps is fixed once the first system is built. Sort
        // stably so that coalescing a modal tap reproduces Matrix::add,
        // including the order of cancellations at a shared port.
        if self.cache.is_empty() {
            self.bb.sort_by_key(|s| (s.i, s.j));
        }
        let mut h = Matrix::new(self.boundary);
        for stamps in self.bb.chunk_by(|a, b| a.i == b.i) {
            let mut row = Vec::with_capacity(stamps.len());
            for stamp in stamps {
                let v = stamp.value(k)?;
                if v == 0. {
                    continue;
                }
                match row.last_mut() {
                    Some((j, sum)) if *j == stamp.j => *sum += v,
                    _ => row.push((stamp.j, v)),
                }
            }
            h.replace_row(stamps[0].i, row);
        }
        // Many wide blocks can update the same small border hundreds of
        // times. Avoid two binary searches per correction when there is
        // enough work to cover a bounded, direct-indexed boundary table.
        // None distinguishes an absent slot from cancellation to zero.
        let n = self.boundary;
        let mut dense = if results
            .iter()
            .flatten()
            .map(|b| b.corrections.len())
            .sum::<usize>()
            >= n * n
        {
            let mut slots = vec![None; n * n];
            for i in 0..n {
                for &(j, v) in h.row(i) {
                    slots[i * n + j] = Some(v);
                }
            }
            Some(slots)
        } else {
            None
        };
        let mut blocks = Vec::with_capacity(results.len());
        // Transfer each worker's packed storage directly to the cache.
        // The serial merge only visits the boundary corrections.
        for result in results {
            let Built {
                numeric,
                corrections,
            } = result.unwrap();
            blocks.push(numeric);
            for (i, j, v) in corrections {
                let sum = if let Some(slots) = &mut dense {
                    let slot = &mut slots[i * n + j];
                    let sum = slot.map_or(-v, |old| old + -v);
                    *slot = Some(sum);
                    sum
                } else {
                    h.add(i, j, -v);
                    h.get(i, j)
                };
                if !sum.is_finite() {
                    return Err(error("nonfinite passive Schur complement"));
                }
            }
        }
        if let Some(slots) = dense {
            for (i, row) in slots.chunks_exact(n).enumerate() {
                h.replace_row(
                    i,
                    row.iter()
                        .enumerate()
                        .filter_map(|(j, v)| v.map(|v| (j, v)))
                        .collect(),
                );
            }
        }
        Ok((h, blocks))
    }

    fn solve(&mut self, input: InteriorRhs<'_>, full_rows: Option<&[usize]>) -> Result<()> {
        let system = &self.cache.last().unwrap().1;
        let workers = self.partitions.len();
        let stage_transfers = workers > 1 && matches!(input, InteriorRhs::Reduce(_));
        let order = full_rows.or_else(|| (!self.ordered_interior).then_some(self.order.as_slice()));
        let mut rhs = &mut self.rhs[..];
        let mut x = &mut self.x[..];
        let mut work = &mut self.work[..];
        // Never nest pool dispatches. A single partition leaves the full
        // budget available for complete rows within a large component.
        let row_workers = if workers == 1 { self.workers } else { 1 };
        let phase = match input {
            InteriorRhs::Reduce(_) | InteriorRhs::Transpose(Some(_)) => RefinePhase::Reduce,
            InteriorRhs::Expand { .. } | InteriorRhs::Transpose(None) => RefinePhase::Expand,
        };
        let mut plans = &mut self.blocks[..];
        let jobs = self.partitions.iter_mut().map(|part| {
            let plans = take_prefix(&mut plans, part.blocks.len());
            let factors = &system.blocks[part.blocks.clone()];
            let start = plans[0].range.start;
            let len = plans.last().unwrap().range.end - start;
            let scratch = if workers == 1 { work.len() } else { len };
            (
                plans,
                factors,
                take_prefix(&mut rhs, len),
                take_prefix(&mut x, len),
                take_prefix(&mut work, scratch),
                part,
            )
        });
        let (boundary, same_stage) = match input {
            InteriorRhs::Expand {
                boundary,
                same_stage,
                ..
            } => (Some(boundary), same_stage),
            _ => (None, false),
        };
        let solve = if matches!(input, InteriorRhs::Transpose(_)) {
            InteriorFactor::solve_transpose
        } else {
            InteriorFactor::solve
        };
        let solved = parallel_jobs(
            jobs,
            workers,
            |(plans, factors, mut rhs, mut x, work, part)| {
                let start = plans[0].range.start;
                let direct = if let (
                    Some(rows),
                    InteriorRhs::Expand {
                        history,
                        same_stage: true,
                        ..
                    },
                ) = (full_rows, input)
                {
                    // Reduction left a validated copy of this stage's packed
                    // history. Only rows with boundary terms could have been
                    // changed by a previous endpoint trial. Reset all of them
                    // before applying even the first (possibly tied) term.
                    for plan in &*plans {
                        if plan.diagonal_modes {
                            // Every mode has a dense column of port taps.
                            // Restore a single copy of each modal history.
                            for i in plan.range.clone() {
                                rhs[i - start] = history[rows[i]];
                            }
                            continue;
                        }
                        for edge in &plan.ib {
                            let i = plan.range.start + edge.j;
                            rhs[i - start] = history[rows[i]];
                        }
                    }
                    None
                } else {
                    let direct = input.gather(order, start, rhs);
                    if full_rows.is_some() {
                        finite_solution(rhs)?;
                    }
                    direct
                };
                if stage_transfers {
                    part.transfers.clear();
                }
                part.log.row_workers = row_workers;
                for (plan, block) in plans.iter_mut().zip(factors) {
                    let n = plan.range.len();
                    let scratch = take_prefix(&mut rhs, n);
                    let solution = take_prefix(&mut x, n);
                    // An island without A_ib has the same RHS for every
                    // boundary trial. Its certified reduction already lives in
                    // x, even after a rejected endpoint in this Newton stage.
                    if same_stage && plan.ib.is_empty() {
                        continue;
                    }
                    let mut source = direct.map(|b| &b[plan.range.clone()]);
                    if let Some(boundary) = boundary.filter(|_| plan.diagonal_modes) {
                        if let Some(b) = source.take() {
                            scratch.copy_from_slice(b);
                        }
                        // Modal taps are packed as contiguous r-vectors
                        // in port order. Apply each voltage to all modes.
                        let taps = &block.values[plan.ib_slots.clone()];
                        for (port, column) in plan.ib.chunks_exact(n).zip(taps.chunks_exact(n)) {
                            let voltage = boundary[port[0].i];
                            for (v, &a) in scratch.iter_mut().zip(column) {
                                *v -= a * voltage;
                            }
                        }
                    } else if let Some(boundary) = boundary {
                        // Borrow ordered history until the first live coupling.
                        // check_rhs already validated every untouched row.
                        for (edge, &a) in plan.ib.iter().zip(&block.values[plan.ib_slots.clone()]) {
                            if a != 0. {
                                if let Some(b) = source.take() {
                                    scratch.copy_from_slice(b);
                                }
                                let dst = &mut scratch[edge.j];
                                *dst -= a * boundary[edge.i];
                                if !dst.is_finite() {
                                    return Err(error("nonfinite condensed solution"));
                                }
                            }
                        }
                    }
                    let b = source.unwrap_or(scratch);
                    let before = part.log.attempts;
                    part.log.combined = plan.refined[phase as usize];
                    let result = solve(
                        &block.factor,
                        plan,
                        &block.values,
                        (b, boundary),
                        solution,
                        &mut work[..n],
                        &mut part.log,
                    );
                    plan.refined[phase as usize] = part.log.attempts != before;
                    result?;
                    if stage_transfers {
                        part.transfers.extend(plan.rhs_transfers(block, solution));
                    }
                }
                Ok(())
            },
        );
        self.collect_logs(phase);
        solved
    }

    /// Solve (G + k C)ᵀ x = b in boundary-first order. Reuse the cached
    /// interior LU and the forward Schur matrix, even for directed stamps.
    pub fn solve_transpose(&mut self, k: f64, b: &[f64]) -> Result<Vec<f64>> {
        if b.len() != self.boundary + self.order.len() {
            return Err(error("wrong passive Schur vector length"));
        }
        finite_solution(b)?;
        self.prepare_for_k(k)?;
        let (bb, bi) = b.split_at(self.boundary);
        self.solve(InteriorRhs::Transpose(Some(bi)), None)?;
        let system = &self.cache.last().unwrap().1;
        let mut reduced = bb.to_vec();
        for (plan, block) in self.blocks.iter().zip(&system.blocks) {
            let data = &block.values;
            for (i, row) in groups(&plan.ib, &data[plan.ib_slots.clone()]) {
                reduced[i] -= dot(row, &self.x[plan.range.clone()]);
            }
        }
        let mut factor = crate::linear::LinearLu::factor(
            &system.h,
            &crate::linear::Backend::Auto,
            self.workers,
        )?;
        let mut x = factor.solve_transpose(&reduced)?;
        for (plan, block) in self.blocks.iter().zip(&system.blocks) {
            let data = &block.values;
            let rhs = &mut self.rhs[plan.range.clone()];
            for (edge, &a) in plan.bi.iter().zip(&data[plan.bi_slots.clone()]) {
                rhs[edge.j] -= a * x[edge.i];
            }
        }
        self.solve(InteriorRhs::Transpose(None), None)?;
        x.resize(b.len(), 0.);
        for (&i, &v) in self.order.iter().zip(&self.x) {
            x[self.boundary + i] = v;
        }
        Ok(x)
    }

    /// Overwrite b_red_out with the passive interior contribution
    /// -A_bi A_ii^-1 b_i. The caller supplies boundary sources separately.
    pub fn reduce_passive_rhs_into(
        &mut self,
        k: f64,
        b_i_passive: &[f64],
        b_red_out: &mut [f64],
    ) -> Result<()> {
        self.reduce(k, b_i_passive, b_red_out, true, None)
    }

    fn check_rhs(
        &self,
        boundary: usize,
        interior: &[f64],
        full_rows: Option<&[usize]>,
    ) -> Result<()> {
        if boundary != self.boundary
            || full_rows.map_or(interior.len(), <[usize]>::len) != self.order.len()
        {
            return Err(error("wrong passive Schur vector length"));
        }
        if full_rows.is_none() && !all_finite(interior) {
            return Err(error("nonfinite condensed solution"));
        }
        Ok(())
    }

    fn reduce(
        &mut self,
        k: f64,
        b: &[f64],
        out: &mut [f64],
        clear: bool,
        full_rows: Option<&[usize]>,
    ) -> Result<()> {
        // Only source validation remains on the caller. The solve timer
        // includes lane-local gathers and dot products in the same dispatch.
        let mut timer = PhaseTimer::<TIMED>::start();
        self.check_rhs(out.len(), b, full_rows)?;
        timer.record(&mut self.stats.gather_b_ns);
        self.prepare_for_k(k)?;
        let mut timer = PhaseTimer::<TIMED>::start();
        self.solve(InteriorRhs::Reduce(b), full_rows)?;
        timer.record(&mut self.stats.rhs_solve_ns);
        if clear {
            out.fill(0.);
        }
        if self.partitions.len() == 1 {
            let system = &self.cache.last().unwrap().1;
            for (plan, block) in self.blocks.iter().zip(&system.blocks) {
                for (i, v) in plan.rhs_transfers(block, &self.x[plan.range.clone()]) {
                    out[i] -= v;
                }
            }
        } else {
            // Contiguous partitions preserve the serial block order. Replay
            // every subtraction against the actual boundary sources.
            for part in &self.partitions {
                for &(i, v) in &part.transfers {
                    out[i] -= v;
                }
            }
        }
        finite_solution(out)?;
        timer.record(&mut self.stats.assemble_red_ns);
        self.stats.rhs_reductions += 1;
        Ok(())
    }

    /// Eliminate the current passive sources: b_b - A_bi A_ii^-1 b_i.
    pub fn reduce_passive_rhs(
        &mut self,
        k: f64,
        b_b_passive: &[f64],
        b_i_passive: &[f64],
    ) -> Result<Vec<f64>> {
        finite_solution(b_b_passive)?;
        let mut out = b_b_passive.to_vec();
        self.reduce(k, b_i_passive, &mut out, false, None)?;
        Ok(out)
    }

    /// Recover x_i = A_ii^-1 (b_i - A_ib x_b) in original interior order.
    pub fn expand_passive_internal_into(
        &mut self,
        k: f64,
        x_b: &[f64],
        b_i_passive: &[f64],
        x_i_out: &mut [f64],
    ) -> Result<()> {
        if x_i_out.len() != self.order.len() {
            return Err(error("wrong passive Schur vector length"));
        }
        self.expand(k, x_b, b_i_passive, false, None, |s| {
            s.write_interior(x_i_out)
        })
    }

    fn write_interior(&self, out: &mut [f64]) {
        if self.ordered_interior {
            out.copy_from_slice(&self.x);
        } else {
            for (&i, &v) in self.order.iter().zip(&self.x) {
                out[i] = v;
            }
        }
    }

    fn expand<T>(
        &mut self,
        k: f64,
        x_b: &[f64],
        b_i_passive: &[f64],
        same_stage: bool,
        full_rows: Option<&[usize]>,
        scatter: impl FnOnce(&Self) -> T,
    ) -> Result<T> {
        self.check_rhs(x_b.len(), b_i_passive, full_rows)?;
        finite_solution(x_b)?;
        #[cfg(test)]
        if self.reject_expansions > 0 {
            self.reject_expansions -= 1;
            return Err(error("rejected test expansion"));
        }
        self.prepare_for_k(k)?;
        let mut timer = PhaseTimer::<TIMED>::start();
        self.solve(
            InteriorRhs::Expand {
                history: b_i_passive,
                boundary: x_b,
                same_stage,
            },
            full_rows,
        )?;
        // Publish only after every partition has passed certification.
        let out = scatter(self);
        timer.record(&mut self.stats.expand_ns);
        self.stats.endpoint_expansions += 1;
        Ok(out)
    }

    pub fn expand_passive_endpoint(
        &mut self,
        k: f64,
        x_b: &[f64],
        b_i_passive: &[f64],
    ) -> Result<Vec<f64>> {
        self.expand(k, x_b, b_i_passive, false, None, |s| {
            if s.ordered_interior {
                return s.x.clone();
            }
            let mut out = vec![0.; s.order.len()];
            s.write_interior(&mut out);
            out
        })
    }
}

/// Direct Newton workspace for a fixed first-level reduced pattern. The
/// passive matrices use boundary-first numbering. Active coordinates always
/// refer to the reduced rows, including for private device Schur updates.
pub struct ReducedDomainAssembler<const TIMED: bool = false> {
    passive: PassiveSchur<TIMED>,
    pub(in crate::circuit) modal: Option<Box<modal::ModalPassiveBlock>>,
    pub(in crate::circuit) lanczos: Option<Box<super::lanczos3d::LanczosBlock>>,
    lanczos_setup: std::time::Duration,
    evolving: Vec<Arc<ModalPencil>>,
    pattern: CscPattern,
    active: ActiveSlots,
    // RHS-only calls can move the passive LRU without changing this overlay.
    assembled_k: Option<u64>,
    values: Vec<f64>,
    #[cfg(test)]
    rhs: Vec<f64>,
    full_dim: usize,
    kept: Vec<usize>,
    // Packed solve order -> full endpoint row.
    interior: Vec<usize>,
}

// Each slot has a list of input indices. Binding depends on coordinates
// alone, so most Newton iterations can reuse the lists verbatim.
struct ActiveSlots {
    head: Vec<usize>,
    links: Vec<ActiveInput>,
    dirty: DirtySlots,
}

struct ActiveInput {
    entry: Entry,
    slot: usize,
    next: usize,
}

impl ActiveSlots {
    fn refresh(
        &mut self,
        pattern: &CscPattern,
        a: &[Entry],
        b: &[Entry],
        same_k: bool,
    ) -> Result<Refresh> {
        let entries = a.iter().chain(b);
        self.dirty.clear();
        if self.links.len() == a.len() + b.len() {
            let mut refresh = if same_k {
                Refresh::Unchanged
            } else {
                Refresh::Full
            };
            let bound = self
                .links
                .iter_mut()
                .zip(entries.clone())
                .all(|(link, &(i, j, v))| {
                    let (r, c, old) = &mut link.entry;
                    if (*r, *c) != (i, j) {
                        return false;
                    }
                    if old.to_bits() != v.to_bits() {
                        *old = v;
                        if same_k {
                            self.dirty.mark(link.slot);
                            refresh = Refresh::Partial;
                        }
                    }
                    true
                });
            if bound {
                return Ok(refresh);
            }
        }

        // Bucket by column, then by slot. Two reversals preserve the order
        // of tied pins. Both passes are linear even for a dense supply rail.
        let mut columns = vec![usize::MAX; pattern.n];
        let mut links = Vec::with_capacity(a.len() + b.len());
        for &entry @ (i, j, _) in entries {
            if i >= pattern.n || j >= pattern.n {
                return Err(error("active stamp outside reduced domain"));
            }
            links.push(ActiveInput {
                entry,
                slot: usize::MAX,
                next: columns[j],
            });
            columns[j] = links.len() - 1;
        }
        let mut rows = vec![usize::MAX; pattern.n];
        let mut head = vec![usize::MAX; self.head.len()];
        for (j, mut input) in columns.into_iter().enumerate() {
            let col = pattern.col_ptr[j]..pattern.col_ptr[j + 1];
            for slot in col.clone() {
                rows[pattern.row_idx[slot]] = slot;
            }
            while input != usize::MAX {
                let link = &mut links[input];
                let slot = rows[link.entry.0];
                if !col.contains(&slot) {
                    return Err(error("active stamp missing from reduced pattern"));
                }
                link.slot = slot;
                let next = link.next;
                link.next = head[slot];
                head[slot] = input;
                input = next;
            }
        }
        self.head = head;
        self.links = links;
        // Rebuild even slots whose last contributing input disappeared.
        Ok(Refresh::Full)
    }

    fn overlay(
        &self,
        base: &[f64],
        values: &mut [f64],
        refresh: Refresh,
        workers: usize,
    ) -> Result<()> {
        let dirty = match refresh {
            Refresh::Unchanged => return Ok(()),
            Refresh::Partial => Some(&self.dirty),
            // A new rung often adds only a few voltage sources to the
            // passive CSC. Links already have input order, including ties.
            Refresh::Full if self.links.len() <= values.len() / 8 => {
                values.copy_from_slice(base);
                for link in &self.links {
                    values[link.slot] += link.entry.2;
                }
                return if all_finite(values) {
                    Ok(())
                } else {
                    Err(error("nonfinite reduced Jacobian"))
                };
            }
            Refresh::Full => None,
        };
        let workers = dirty.map_or(workers, |set| set.cap_lanes(workers, VALUE_JOB));
        let jobs = values.chunks_mut(VALUE_JOB).enumerate();
        parallel_jobs(jobs, workers, |(chunk, part)| {
            let start = chunk * VALUE_JOB;
            gather_slots(dirty, start, part.len(), |i| {
                // Replay all tied pins in input order. Applying deltas to a
                // rounded sum would make the result depend on cache history.
                let slot = start + i;
                let mut sum = base[slot];
                let mut input = self.head[slot];
                while input != usize::MAX {
                    let link = &self.links[input];
                    sum += link.entry.2;
                    input = link.next;
                }
                if !sum.is_finite() {
                    return Err(error("nonfinite reduced Jacobian"));
                }
                part[i] = sum;
                Ok(())
            })
        })
    }
}

// The numeric H can omit structurally present zeros (e.g. at DC). As
// rows advance, each cursor crosses each reduced CSC slot at most once.
fn project_passive(h: &Matrix, pattern: &CscPattern) -> Result<Vec<f64>> {
    let mut cursor = pattern.col_ptr[..pattern.n].to_vec();
    let mut base = vec![0.; pattern.row_idx.len()];
    for i in 0..pattern.n {
        for &(j, v) in h.row(i) {
            let end = pattern.col_ptr[j + 1];
            let slot = &mut cursor[j];
            while *slot < end && pattern.row_idx[*slot] < i {
                *slot += 1;
            }
            if *slot == end || pattern.row_idx[*slot] != i {
                return Err(error("passive Schur entry missing from reduced pattern"));
            }
            base[*slot] = v;
        }
    }
    Ok(base)
}

impl<const TIMED: bool> ReducedDomainAssembler<TIMED> {
    /// Use the passive partition's boundary-first ordering for endpoints.
    pub fn new(passive: PassiveSchur<TIMED>, reduced: &ReducedPlan) -> Result<Self> {
        let pattern = reduced.slots().0;
        let n = pattern.n;
        if n != passive.boundary {
            return Err(error("passive boundary does not match reduced pattern"));
        }
        let nnz = pattern.row_idx.len();
        Ok(Self {
            full_dim: n + passive.order.len(),
            kept: (0..n).collect(),
            interior: passive.order.iter().map(|i| n + i).collect(),
            passive,
            modal: None,
            lanczos: None,
            lanczos_setup: std::time::Duration::ZERO,
            evolving: Vec::new(),
            pattern: pattern.clone(),
            active: ActiveSlots {
                head: vec![usize::MAX; nnz],
                links: Vec::new(),
                dirty: DirtySlots::new(nnz),
            },
            assembled_k: None,
            values: vec![0.; nnz],
            #[cfg(test)]
            rhs: vec![0.; n],
        })
    }

    /// Bind the original circuit numbering once. Passive interiors follow
    /// increasing full row number after the kept prefix in G, C and b_i.
    /// Private device interiors belong to the Class B back-substitution.
    #[cfg(test)]
    fn from_plan(passive: PassiveSchur<TIMED>, plan: &Plan) -> Result<Self> {
        let mut rows: Vec<_> = plan
            .blocks
            .iter()
            .filter(|block| block.kind == Kind::Mesh)
            .flat_map(|block| block.interior.iter().copied())
            .collect();
        if rows.len() != passive.order.len() {
            return Err(error("passive interiors do not match condensation plan"));
        }
        rows.sort_unstable();
        let mut out = Self::new(passive, &plan.symbolic)?;
        out.bind_rows(plan.index.len(), &plan.kept, &rows);
        Ok(out)
    }

    pub fn stats(&self) -> ReducePhaseStats {
        self.passive.stats()
    }

    pub(in crate::circuit) fn active_modal(&mut self) -> Option<&mut modal::ModalPassiveBlock> {
        self.modal.as_deref_mut().filter(|m| m.active())
    }

    /// Backward error before and after refinement, if the most recent
    /// dispatch of interior solves rejected one of them.
    pub(in crate::circuit) fn rejected_solve(&self) -> Option<(f64, f64)> {
        self.passive.rejected
    }

    #[cfg(test)]
    pub(in crate::circuit) fn reject_expansions(&mut self, count: u32) {
        self.passive.reject_expansions = count;
    }

    /// Return (CSC values, RHS) in the supplied ReducedPlan's order. Both
    /// active lists contain additive (row, column, value) triplets. Include
    /// the private Schur source transfers in b_red_active.
    #[cfg(test)]
    pub fn assemble_reduced(
        &mut self,
        k: f64,
        active_class_a_triplets: &[Entry],
        active_class_b_schur_updates: &[Entry],
        b_red_active: &[f64],
        b_i_passive: &[f64],
    ) -> Result<(&[f64], &[f64])> {
        self.assemble_reduced_rhs_only(k, b_red_active, b_i_passive)?;
        self.assemble_matrix(
            k,
            active_class_a_triplets,
            active_class_b_schur_updates,
            None,
        )?;
        Ok((&self.values, &self.rhs))
    }

    fn assemble_matrix(
        &mut self,
        k: f64,
        active_class_a_triplets: &[Entry],
        active_class_b_schur_updates: &[Entry],
        modal: Option<&Matrix>,
    ) -> Result<()> {
        let mut timer = PhaseTimer::<TIMED>::start();
        let projected;
        let base = if let Some(h) = modal {
            projected = project_passive(h, &self.pattern)?;
            &projected
        } else {
            // The RHS reduction already selected the matching cache entry.
            let system = &mut self.passive.cache.last_mut().unwrap().1;
            if system.csc.is_none() {
                let base = project_passive(&system.h, &self.pattern)?;
                self.passive.cached_bytes += base.capacity() * size_of::<f64>();
                system.csc = Some(base);
                self.passive.evict_to(FACTOR_CACHE_BYTES);
            }
            self.passive.cache.last().unwrap().1.csc.as_ref().unwrap()
        };
        // A failed bind or gather can leave a partially updated stamp.
        // Only publish the key once all slots have succeeded.
        let key = k.to_bits();
        let refresh = self.active.refresh(
            &self.pattern,
            active_class_a_triplets,
            active_class_b_schur_updates,
            self.assembled_k.take() == Some(key),
        )?;
        self.active
            .overlay(base, &mut self.values, refresh, self.passive.workers)?;
        self.assembled_k = Some(key);
        timer.record(&mut self.passive.stats.assemble_red_ns);
        Ok(())
    }

    /// Select once at cold DC. An observed component must keep both its
    /// exact Schur columns and its physical history, even on a later retry.
    pub(in crate::circuit) fn certify_evolution(
        &mut self,
        reference_max_step: f64,
        dc: &[f64],
        observed: &[bool],
        shunts: &[Option<f64>],
    ) -> Vec<Arc<ModalPencil>> {
        if self.passive.order.len() < MIN_MODAL_ROWS
            || !(reference_max_step > 0. && reference_max_step.is_finite())
        {
            return Vec::new();
        }
        let knee = (2. / reference_max_step).max(1e10);
        let band = Band {
            k: 0.1 * knee..=40. * knee,
            f_knee: knee,
        };
        let now = std::time::Instant::now();
        // A tall block parallelizes its panels. Schedule shorter blocks
        // and independent grounding checks across the same pool instead.
        // Assign output slots before dispatch so the final layout and
        // all later boundary sums follow the original component order.
        let mut jobs: Vec<_> = self
            .passive
            .blocks
            .iter()
            .filter_map(|block| {
                let rows = &self.interior[block.range.clone()];
                (rows.len() >= MIN_MODAL_ROWS && !rows.iter().any(|&i| observed[i]))
                    .then_some((block, rows, None))
            })
            .collect();
        let workers = self.passive.workers;
        let certify = |block: &Block, rows: &[usize], lanes| {
            if block.ib.is_empty() && block.bi.is_empty() {
                // All sources, controls and active stamps are kept by
                // the partition. No port and exactly zero DC imply a
                // homogeneous history for every integration stencil.
                if rows.iter().any(|&i| dc[i] != 0.) {
                    return None;
                }
                let (g, c) = block.interior_matrices(0);
                return ModalPencil::isolated(rows, &g, &c).ok().map(Arc::new);
            }
            let caps = block
                .ib
                .first()
                .filter(|tap| {
                    block.ib.iter().all(|other| other.i == tap.i)
                        && block.ib.iter().any(|edge| edge.g != 0.)
                })
                .and_then(|_| rows.iter().map(|&i| shunts[i]).collect::<Option<Vec<_>>>());
            block
                .project(band.clone(), lanes, caps.as_deref())?
                .evolution(rows, &self.kept, dc)
                .map(Arc::new)
        };
        let tall =
            |block: &Block| block.range.len() >= 2 * PAR_MIN_COLUMN_ROWS && !block.ib.is_empty();
        for (block, rows, out) in &mut jobs {
            if tall(block) {
                *out = certify(block, rows, workers);
            }
        }
        let small = jobs.iter_mut().filter(|(block, _, _)| !tall(block));
        if parallel_jobs(small, workers, |(block, rows, out)| {
            *out = certify(block, rows, 1);
            Ok(())
        })
        .is_err()
        {
            return Vec::new();
        }
        let pencils = jobs.into_iter().filter_map(|(_, _, p)| p).collect();
        self.lanczos_setup = now.elapsed();
        pencils
    }

    /// Replace whole blocks before any coefficient enters the LRU. The
    /// active ordering is shared by gather, expansion and the chord seed.
    /// No factor or transfer slot for the discarded RC rows survives.
    pub(in crate::circuit) fn bind_evolution(
        &mut self,
        pencils: &[Arc<ModalPencil>],
    ) -> Result<Vec<usize>> {
        let s = &mut self.passive;
        assert!(s.cache.is_empty());
        let mut selected = pencils.iter().peekable();
        let mut rows = Vec::new();
        for block in &mut s.blocks {
            let original = &self.interior[block.range.clone()];
            let start = rows.len();
            if let Some(p) = selected.next_if(|p| p.rows == original) {
                if !p
                    .boundary
                    .iter()
                    .map(|&i| self.kept[i])
                    .eq(p.ports.iter().copied())
                {
                    return Err(error("modal port mapping changed"));
                }
                let rank = p.diagonal.len();
                rows.extend_from_slice(&original[..rank]);
                *block = Block {
                    diagonal_modes: true,
                    ..Default::default()
                };
                for (i, &(g, c)) in p.diagonal.iter().enumerate() {
                    block.ii.push(Stamp { i, j: i, g, c });
                }
                for (a, &i) in p.boundary.iter().enumerate() {
                    // Remove the tap pair before scaling by k. In particular
                    // never subtract a large resistive tap from a tiny Y(k).
                    let (g, c) = p.taps[a];
                    if let Some(diag) = s.bb.iter_mut().find(|x| x.i == i && x.j == i) {
                        diag.g -= g;
                        diag.c -= c;
                    } else {
                        return Err(error("missing modal tap diagonal"));
                    }
                    for (b, &j) in p.boundary.iter().enumerate() {
                        s.bb.push(Stamp {
                            i,
                            j,
                            g: p.s0[a][b],
                            c: p.ce[a][b],
                        });
                    }
                    for (j, y) in p.coupling.iter().enumerate() {
                        let c = y[a];
                        block.ib.push(Stamp { i, j, g: 0., c });
                        block.bi.push(Stamp { i, j, g: 0., c });
                    }
                }
                block.bi_slots = rank..rank + block.bi.len();
                block.ib_slots = block.bi_slots.end..block.bi_slots.end + block.ib.len();
            } else {
                rows.extend_from_slice(original);
            }
            block.range = start..rows.len();
        }
        if selected.next().is_some() {
            return Err(error("modal interior mapping changed"));
        }
        s.blocks.retain(|b| !b.range.is_empty());
        self.evolving = pencils.to_vec();
        let n = rows.len();
        self.interior.clone_from(&rows);
        s.order = (0..n).collect();
        s.ordered_interior = true;
        s.rhs.truncate(n);
        s.x.truncate(n);
        s.work.resize(n, 0.);
        s.partitions = partition_blocks(&s.blocks, n, s.workers);
        s.build_by_column = build_by_column(&s.blocks, s.partitions.len());
        Ok(rows)
    }

    pub(in crate::circuit) fn lanczos_profile(&self) -> Option<String> {
        let count = self.evolving.len();
        let rows: usize = self.evolving.iter().map(|p| p.rows.len()).sum();
        let rank: usize = self.evolving.iter().map(|p| p.diagonal.len()).sum();
        let error = self.evolving.iter().map(|p| p.relative).fold(0., f64::max);
        let active = self.interior.len() - rank;
        let isolated = self.evolving.iter().filter(|p| p.ports.is_empty()).count();
        let builds = self.passive.stats.cache_misses * (count - isolated) as u64;
        let time = self.lanczos_setup.as_secs_f64();
        (count > 0).then(|| {
            format!(
                "profile lanczos_components={count} lanczos_rows={rows} lanczos_states={rank} \
             lanczos_setup_s={time:.9} lanczos_relative={error:e} lanczos_block_builds={builds} \
             active_physical_interior={active} isolated_components={isolated}"
            )
        })
    }

    #[cfg(test)]
    pub(in crate::circuit) fn lanczos_builds(&self) -> usize {
        self.passive.stats.cache_misses as usize
            * self.evolving.iter().filter(|p| !p.ports.is_empty()).count()
    }

    #[cfg(test)]
    pub(in crate::circuit) fn only_modal_solves(&self) -> bool {
        !self.evolving.is_empty()
            && !self.passive.cache.is_empty()
            && self
                .passive
                .blocks
                .iter()
                .all(|b| b.diagonal_modes && b.sparse.is_none())
            && self.passive.cache.iter().all(|(_, system)| {
                system
                    .blocks
                    .iter()
                    .all(|b| matches!(b.factor, InteriorFactor::Modal))
            })
    }

    // Fuse the block permutation with the full-to-passive gather. The
    // predictor still consumes the original order in take_expanded_interior.
    pub(in crate::circuit) fn bind_rows(
        &mut self,
        full_dim: usize,
        kept: &[usize],
        rows: &[usize],
    ) {
        self.full_dim = full_dim;
        self.kept.copy_from_slice(kept);
        assert_eq!(rows.len(), self.interior.len());
        for (dst, &i) in self.interior.iter_mut().zip(&self.passive.order) {
            *dst = rows[i];
        }
    }

    /// The Newton driver owns its boundary sources and consumes them in place.
    pub(in crate::circuit) fn assemble_in_place(
        &mut self,
        k: f64,
        active: Option<(&[Entry], &[Entry])>,
        boundary: &mut [f64],
        interior: &[f64],
        mapped: bool,
    ) -> Result<Option<&[f64]>> {
        finite_solution(boundary)?;
        let modal = if let Some(block) = &mut self.lanczos {
            block.reduce(k, boundary, interior, active.is_some())?
        } else {
            let modal = match &mut self.modal {
                Some(block) => block.reduce(k, boundary, interior)?,
                None => None,
            };
            if modal.is_none() {
                self.passive.reduce(
                    k,
                    interior,
                    boundary,
                    false,
                    mapped.then_some(&self.interior),
                )?;
            }
            modal
        };
        if let Some((g, c)) = active {
            self.assemble_matrix(k, g, c, modal.as_ref())?;
            Ok(Some(&self.values))
        } else {
            Ok(None)
        }
    }

    /// Replay only sources. A chord never reads or writes the Jacobian.
    #[cfg(test)]
    pub fn assemble_reduced_rhs_only(
        &mut self,
        k: f64,
        b_red_active: &[f64],
        b_i_passive: &[f64],
    ) -> Result<&[f64]> {
        if b_red_active.len() != self.rhs.len() {
            return Err(error("wrong reduced RHS length"));
        }
        finite_solution(b_red_active)?;
        self.rhs.copy_from_slice(b_red_active);
        self.passive
            .reduce(k, b_i_passive, &mut self.rhs, false, None)?;
        Ok(&self.rhs)
    }

    pub(in crate::circuit) fn workers(&self) -> usize {
        self.passive.workers
    }

    /// Newton has already written kept and private rows. Visit just the
    /// solved interiors, using the same offsets as the passive RHS.
    /// Always follows assemble_in_place with this stage's immutable k and
    /// history, before take_expanded_interior can consume the packed state.
    pub(in crate::circuit) fn expand_interior(
        &mut self,
        k: f64,
        x_b: &[f64],
        b_i_passive: &[f64],
        mapped: bool,
        mut scatter: impl FnMut(usize, f64),
    ) -> Result<()> {
        let s = &mut self.passive;
        if let Some(block) = &mut self.lanczos {
            block.expand(k, x_b, b_i_passive, &mut s.rhs)?;
        } else if let Some(block) = self.modal.as_deref().filter(|m| m.active()) {
            block.expand(k, x_b, &mut s.rhs)?;
        } else {
            // The callback can evaluate charge against previously emitted rows.
            // The precomposed full row indices preserve packed emission order.
            let rows = &self.interior;
            return s.expand(k, x_b, b_i_passive, true, mapped.then_some(rows), |s| {
                for (&i, &v) in rows.iter().zip(&s.x) {
                    scatter(i, v);
                }
            });
        }
        // Modal columns follow caller order. Preserve the packed copy
        // used by take_expanded_interior for a possible entry chord.
        for ((&i, dst), &row) in s.order.iter().zip(&mut s.x).zip(&self.interior) {
            *dst = s.rhs[i];
            scatter(row, *dst);
        }
        Ok(())
    }

    /// After successful expansion the source history is dead and the next
    /// passive solve overwrites every x. Preserve original row order for the
    /// predictor's RMS reduction even when blocks interleave.
    pub(in crate::circuit) fn take_expanded_interior(&mut self, history: &mut Vec<f64>) {
        assert_eq!(history.len(), self.passive.x.len());
        if self.passive.ordered_interior {
            std::mem::swap(history, &mut self.passive.x);
        } else {
            self.passive.write_interior(history);
        }
    }

    /// Scatter kept and reconstructed passive rows for acceptance or LTE.
    /// Leave any independently recovered private device rows intact.
    #[cfg(test)]
    pub fn expand_accepted_endpoint(
        &mut self,
        k: f64,
        x_b: &[f64],
        b_i_passive: &[f64],
        x_full_out: &mut [f64],
    ) -> Result<()> {
        if x_full_out.len() != self.full_dim {
            return Err(error("wrong full endpoint length"));
        }
        self.passive.expand(k, x_b, b_i_passive, false, None, |s| {
            for (&i, &v) in self.interior.iter().zip(&s.x) {
                x_full_out[i] = v;
            }
        })?;
        for (&row, &v) in self.kept.iter().zip(x_b) {
            x_full_out[row] = v;
        }
        Ok(())
    }
}

struct Stamp {
    i: usize,
    j: usize,
    g: f64,
    c: f64,
}

impl Stamp {
    fn value(&self, k: f64) -> Result<f64> {
        let value = self.g + k * self.c;
        if !value.is_finite() {
            return Err(error("nonfinite passive step matrix"));
        }
        Ok(value)
    }
}

#[derive(Default)]
struct Block {
    diagonal_modes: bool,
    range: Range<usize>,
    ii: Vec<Stamp>,
    bi: Vec<Stamp>,
    ib: Vec<Stamp>,
    // The packed factor follows ii, bi, ib. Centered LDL adds n row sums.
    bi_slots: Range<usize>,
    ib_slots: Range<usize>,
    sparse: Option<Box<CompiledInterior>>,
    // Hints only. Reducing the next RHS must not erase the expansion hint.
    refined: [bool; 3],
    lanczos: Option<Box<LanczosSchur>>,
}

// In a quiet net, roundoff from LDL fill across coupling capacitors can
// dominate rows whose own terms are all tiny. Center each singly driven
// resistive net at its boundary voltage so that the factor sees only
// departures from those levels. No change to A_ii or the Schur columns.
struct NetOrigins {
    // Row of P in x = P xb + dx. Uncontacted nets have zero origin.
    ports: Vec<usize>,
    // Off-net entries (row, slot in A_ii, port) in original CSR order.
    cross: Vec<(usize, usize, usize)>,
}

impl NetOrigins {
    fn new(n: usize, ii: &[Stamp], ib: &[Stamp]) -> Option<Self> {
        if n < MIN_CENTER_ROWS || ib.is_empty() {
            return None;
        }
        let mut nets = Components::new(n);
        for s in ii {
            if s.g != 0. {
                nets.join(s.i, s.j);
            }
        }
        // A resistive path between different ports has no single reference.
        let mut driver = vec![usize::MAX; n];
        for s in ib {
            if s.g != 0. {
                let port = &mut driver[nets.root(s.j)];
                if *port != usize::MAX && *port != s.i {
                    return None;
                }
                *port = s.i;
            }
        }
        let ports: Vec<_> = (0..n).map(|i| driver[nets.root(i)]).collect();
        let cross: Vec<_> = ii
            .iter()
            .enumerate()
            .filter_map(|(slot, s)| {
                let other = ports[s.j];
                (ports[s.i] != other && other != usize::MAX).then_some((s.i, slot, other))
            })
            .collect();
        (!cross.is_empty()).then_some(Self { ports, cross })
    }

    // Collapse A_ii P once per coefficient. Sum the actual rounded stamps
    // with compensation since conductances can nearly cancel on a net.
    fn pack_sums(&self, matrix: &Matrix, values: &mut Vec<f64>) {
        for (i, &port) in self.ports.iter().enumerate() {
            let (mut sum, mut tail) = (0., 0.);
            for (&(j, _), &a) in matrix.row(i).iter().zip(&values[matrix.row_slots(i)]) {
                if self.ports[j] == port {
                    let (next, low) = crate::linear::two_sum(sum, a);
                    sum = next;
                    tail += low;
                }
            }
            values.push(sum + tail);
        }
    }

    // Set x to b - A_ii P xb. The original b = history - A_ib xb
    // remains intact for the unshifted residual check and any refinement.
    fn center(
        &self,
        ii: &[f64],
        sums: &[f64],
        boundary: &[f64],
        b: &[f64],
        x: &mut [f64],
        offset: &mut [f64],
    ) {
        for (v, &port) in offset.iter_mut().zip(&self.ports) {
            *v = boundary.get(port).copied().unwrap_or(0.);
        }
        for ((dst, &rhs), (&a, &v)) in x.iter_mut().zip(b).zip(sums.iter().zip(&*offset)) {
            *dst = rhs - a * v;
        }
        for &(i, slot, j) in &self.cross {
            x[i] -= ii[slot] * boundary[j];
        }
    }
}

// Large extracted RC blocks repeatedly screen the same short rows. Keep
// only symbolic indices here. The coefficients must come from the selected
// cache entry, since the workspace matrix can hold another step's stamp.
struct ShortRow<const N: usize> {
    row: u16,
    slot: u16,
    cols: [u16; N],
}

#[derive(Default)]
struct ShortRows {
    three: Vec<ShortRow<3>>,
    four: Vec<ShortRow<4>>,
    rest: Vec<u16>,
}

impl ShortRows {
    fn bind(matrix: &Matrix) -> Option<Self> {
        let n = matrix.dim();
        if n < 512 || n > u16::MAX as usize || matrix.nnz() > u16::MAX as usize {
            return None;
        }
        let mut rows = Self::default();
        for i in 0..n {
            let row = i as u16;
            let slot = matrix.row_slots(i).start as u16;
            let entries = matrix.row(i);
            let col = |j: usize| entries[j].0 as u16;
            match entries.len() {
                3 => rows.three.push(ShortRow {
                    row,
                    slot,
                    cols: std::array::from_fn(col),
                }),
                4 => rows.four.push(ShortRow {
                    row,
                    slot,
                    cols: std::array::from_fn(col),
                }),
                1..=crate::linear::DENSE_MAX => rows.rest.push(row),
                _ => return None,
            }
        }
        (rows.rest.len() <= n / 4).then_some(rows)
    }

    // Only the boolean reduction is reordered. Keep the CSR product and
    // denominator in the same order within each row. Ties, overflow and any
    // questionable result fall back to the full screen and compensation.
    fn passes(&self, matrix: &Matrix, values: &[f64], x: &[f64], b: &[f64]) -> bool {
        #[cfg(any(test, feature = "profiling-counters"))]
        let _phase = crate::profiling::Phase::Residual.enter();
        #[inline]
        fn passes(rhs: f64, sum: f64, scale: f64) -> bool {
            let r = (rhs - sum).abs();
            scale.is_finite() & ((r < RESIDUAL_TAU * scale) | (r == 0.))
        }
        fn check<const N: usize>(rows: &[ShortRow<N>], a: &[f64], x: &[f64], b: &[f64]) -> bool {
            let mut ok = true;
            for row in rows {
                let rhs = b[row.row as usize];
                let v = &a[row.slot as usize..][..N];
                let mut sum = 0.;
                let mut scale = rhs.abs();
                for (&a, &j) in v.iter().zip(&row.cols) {
                    let term = a * x[j as usize];
                    sum += term;
                    scale += term.abs();
                }
                ok &= passes(rhs, sum, scale);
            }
            ok
        }
        check(&self.three, values, x, b)
            && check(&self.four, values, x, b)
            && self.rest.iter().all(|&row| {
                let i = row as usize;
                let rhs = b[i];
                let mut sum = 0.;
                let mut scale = rhs.abs();
                for (&(j, _), &a) in matrix.row(i).iter().zip(&values[matrix.row_slots(i)]) {
                    let term = a * x[j];
                    sum += term;
                    scale += term.abs();
                }
                passes(rhs, sum, scale)
            })
    }
}

fn certify_spd(
    matrix: &Matrix,
    rows: Option<&ShortRows>,
    ii: &[f64],
    x: &mut [f64],
    b: &[f64],
    log: &mut RefineLog,
    solve: impl FnMut(&[f64], &mut [f64]) -> Result<()>,
) -> Result<()> {
    if !log.combined && log.row_workers <= 1 && rows.is_some_and(|r| r.passes(matrix, ii, x, b)) {
        return finite_solution(x);
    }
    certify_interior(matrix, ii, x, b, log, solve)
}

// Each short LDL row is a sequence of x[dst] -= L[slot] * x[src].
// Pair the two endpoints once, in packed factor order. Both triangular
// solves then stream the same indices and coefficients without a nested
// variable-length row loop, including for disconnected rows.
struct TriangularUpdates(Vec<[u16; 2]>);

impl TriangularUpdates {
    fn bind(a: &CscPattern, plan: &ldl_railless::Plan) -> Option<Self> {
        let n = plan.dim();
        let nnz = plan.factor_nnz();
        // This schedule consumes the packed up-looking LDL layout. Leave
        // ladders, wide indices and compensated hubs to the general solve.
        if ldl_railless::FINGERPRINT != 0x4c44_4c03
            || !(PAR_MIN_INTERIOR_ROWS..=u16::MAX as usize).contains(&n)
            || nnz > u16::MAX as usize
            || (0..n).all(|j| {
                a.row_idx[a.col_ptr[j]..a.col_ptr[j + 1]]
                    .iter()
                    .all(|i| i.abs_diff(j) <= 1)
            })
        {
            return None;
        }
        let mut inverse: Vec<_> = (0..n).collect();
        let order = crate::sparse_lu::ordering::amd(a, &inverse);
        for (k, &i) in order.iter().enumerate() {
            inverse[i] = k;
        }

        // Walk each filled row's reach in the factor's slot order. The
        // first reach of an unparented node supplies its tree parent.
        // Symmetry was checked when binding the SPD plan.
        let mut parent = vec![n; n];
        let mut seen = vec![n; n];
        let mut starts = Vec::new();
        let mut edges = Vec::with_capacity(nnz);
        for (k, &row) in order.iter().enumerate() {
            starts.clear();
            starts.extend(
                a.row_idx[a.col_ptr[row]..a.col_ptr[row + 1]]
                    .iter()
                    .map(|&j| inverse[j])
                    .filter(|&j| j < k),
            );
            starts.sort_unstable();
            let begin = edges.len();
            for &j in &starts {
                let mut i = j;
                let path = edges.len();
                while i < k && seen[i] != k {
                    seen[i] = k;
                    edges.push([row as u16, order[i] as u16]);
                    if parent[i] == n {
                        parent[i] = k;
                    }
                    i = parent[i];
                }
                edges[path..].reverse();
            }
            if edges.len() - begin > 256 {
                return None;
            }
            edges[begin..].reverse();
        }
        (edges.len() == nnz).then_some(Self(edges))
    }

    fn solve(&self, packed: &[f64], x: &mut [f64]) {
        let (l, d) = packed.split_at(self.0.len());
        let terms = self.0.iter().zip(l);
        for (&[i, j], &v) in terms.clone() {
            x[i as usize] -= v * x[j as usize];
        }
        for (v, &scale) in x.iter_mut().zip(d) {
            *v *= scale;
        }
        // Each earlier row appears at most once in a reach. Reversing
        // the edges therefore preserves the order of every L^T sum.
        for (&[i, j], &v) in terms.rev() {
            x[j as usize] -= v * x[i as usize];
        }
    }
}

struct CompiledSpd {
    plan: Arc<ldl_railless::Plan>,
    ws: LdlWorkspace,
    slots: ldl_railless::GroundingSlots,
    sets: Components,
}

impl CompiledSpd {
    // The full symmetric pattern is fixed, but cancellations can split
    // components at every new coefficient. Reuse storage, never the joins.
    fn grounded(&mut self, matrix: &Matrix, ii: &[f64]) -> bool {
        self.sets.reset(self.plan.dim() + 1);
        check_grounding(
            matrix,
            Some(ii),
            |i| self.slots.diagonal(ii, i),
            &mut self.sets,
        )
    }
}

struct CompiledInterior {
    updates: Option<TriangularUpdates>,
    short_rows: Option<ShortRows>,
    origins: Option<NetOrigins>,
    // A block belongs exclusively to one worker during a build. Only
    // immutable plans and packed numeric data survive the cache merge.
    spd: Option<CompiledSpd>,
    matrix: Matrix,
    plan: PlanSlot,
    // At DC or exact cancellation Matrix::add omitted the zero slots.
    // Keep that exceptional binding separate from the union pattern.
    subset: PlanSlot,
    // Aᵀ and the forward slot of each of its entries. An SPD plan implies
    // that G and C are symmetric, so those blocks do not need one.
    transpose: Option<(Matrix, Vec<usize>)>,
}

type Entry = (usize, usize, f64);

fn groups<'a>(
    edges: &'a [Stamp],
    mut values: &'a [f64],
) -> impl Iterator<Item = (usize, (&'a [Stamp], &'a [f64]))> {
    edges.chunk_by(|a, b| a.i == b.i).filter_map(move |row| {
        let (part, rest) = values.split_at(row.len());
        values = rest;
        part.iter()
            .any(|&v| v != 0.)
            .then_some((row[0].i, (row, part)))
    })
}

fn dot((edges, values): (&[Stamp], &[f64]), x: &[f64]) -> f64 {
    edges
        .iter()
        .zip(values)
        .filter(|&(_, &v)| v != 0.)
        .map(|(e, &v)| v * x[e.j])
        .sum()
}

struct System {
    h: Matrix,
    blocks: Vec<Numeric>,
    // Project once on the first Jacobian request for this exact k.
    csc: Option<Vec<f64>>,
}

impl System {
    fn bytes(&self) -> usize {
        // CompiledInterior owns the fixed SPD plan for the workspace lifetime.
        // Its packed numeric factor is already in values. Sparse plans can be
        // rematched, so charge those in full, independent of Arc counts.
        size_of::<(u64, Self)>()
            + self.h.frozen_bytes()
            + self.blocks.capacity() * size_of::<Numeric>()
            + self
                .csc
                .as_ref()
                .map_or(0, |v| v.capacity() * size_of::<f64>())
            + self
                .blocks
                .iter()
                .map(|b| {
                    size_of_val(&*b.values)
                        + match &b.factor {
                            InteriorFactor::Sparse(p) => p.bytes(),
                            _ => 0,
                        }
                })
                .sum::<usize>()
    }
}

struct Numeric {
    factor: InteriorFactor,
    values: Box<[f64]>,
}

// Worker-local until the deterministic block-order merge.
struct Built {
    numeric: Numeric,
    corrections: Vec<Entry>,
}

impl Block {
    fn interior_matrices(&self, p: usize) -> (Matrix, Matrix) {
        let n = self.range.len();
        let mut g = Matrix::new(n + p);
        let mut c = Matrix::new(n + p);
        for s in &self.ii {
            if s.g != 0. {
                g.add(s.i + p, s.j + p, s.g);
            }
            if s.c != 0. {
                c.add(s.i + p, s.j + p, s.c);
            }
        }
        (g, c)
    }

    fn project(&self, band: Band, workers: usize, ground: Option<&[f64]>) -> Option<LanczosSchur> {
        let n = self.range.len();
        if n < MIN_MODAL_ROWS || self.ib.is_empty() || self.ib.len() != self.bi.len() {
            return None;
        }
        let compiled = self.sparse.as_ref()?;
        compiled.spd.as_ref()?;
        if !self
            .ib
            .iter()
            .zip(&self.bi)
            .all(|(a, b)| (a.i, a.j, a.g, a.c) == (b.i, b.j, b.g, b.c))
        {
            return None;
        }
        let ports: Vec<_> = self
            .ib
            .chunk_by(|a, b| a.i == b.i)
            .map(|row| row[0].i)
            .collect();
        let p = ports.len();
        if p > 16 || n.saturating_mul(p) > 512 * 1024 {
            return None;
        }
        // Only this component's tap diagonals belong to its local pencil.
        // Retain every physical shunt on ii and both halves of each tap.
        let (mut g, mut c) = self.interior_matrices(p);
        for s in &self.ib {
            let i = ports.binary_search(&s.i).ok()?;
            for (a, v) in [(&mut g, s.g), (&mut c, s.c)] {
                if v != 0. {
                    a.add(i, i, -v);
                    a.add(i, s.j + p, v);
                    a.add(s.j + p, i, v);
                }
            }
        }
        let nets = compiled.origins.as_ref().map(|origins| {
            origins
                .ports
                .iter()
                .map(|port| ports.binary_search(port).unwrap_or(p))
                .collect::<Vec<_>>()
        });
        LanczosSchur::new(&g, &c, ports, nets.as_deref(), ground, band, workers).ok()
    }

    fn rhs_transfers<'a>(
        &'a self,
        block: &'a Numeric,
        x: &'a [f64],
    ) -> impl Iterator<Item = (usize, f64)> + 'a {
        groups(&self.bi, &block.values[self.bi_slots.clone()]).map(move |(i, row)| (i, dot(row, x)))
    }

    // Return the maximum number of RHS transfers, including rows that
    // disappear at DC or cancel at particular integration coefficients.
    fn compile(&mut self) -> Result<usize> {
        for edges in [&mut self.ii, &mut self.bi, &mut self.ib] {
            edges.sort_unstable_by_key(|e| (e.i, e.j));
        }
        let width = |edges: &[Stamp]| edges.chunk_by(|a, b| a.i == b.i).count();
        let rows = width(&self.bi);
        if !border_fits(self.range.len(), rows, width(&self.ib)) {
            return Err(error("passive Schur border exceeds budget"));
        }
        self.bi_slots = self.ii.len()..self.ii.len() + self.bi.len();
        self.ib_slots = self.bi_slots.end..self.bi_slots.end + self.ib.len();
        let n = self.range.len();
        if n > 2 {
            let mut matrix = Matrix::new(n);
            for s in &self.ii {
                matrix.add(s.i, s.j, 1.);
            }
            matrix.freeze();
            // For symmetric G and C, the sorted CSR stamps are also CSC
            // in exactly the same numeric order, even at cancellation.
            let mut updates = None;
            let spd = CscPattern::from_matrix(&matrix).ok().and_then(|map| {
                if !self.ii.iter().zip(&map.csr_to_csc).all(|(s, &p)| {
                    let t = &self.ii[p];
                    (s.i, s.j, s.g, s.c) == (t.j, t.i, t.g, t.c)
                }) {
                    return None;
                }
                let a = map.pattern;
                let plan = ldl_railless::Plan::build_interior(n, &a.col_ptr, &a.row_idx).ok()?;
                updates = TriangularUpdates::bind(&a, &plan);
                Some(CompiledSpd {
                    ws: LdlWorkspace::new(&plan),
                    slots: plan.grounding_slots(&a.row_idx),
                    sets: Components::new(n + 1),
                    plan,
                })
            });
            let transpose = spd.is_none().then(|| {
                let mut slots: Vec<_> = (0..self.ii.len()).collect();
                slots.sort_unstable_by_key(|&p| (self.ii[p].j, self.ii[p].i));
                let mut matrix = Matrix::new(n);
                for s in &self.ii {
                    matrix.add(s.j, s.i, 1.);
                }
                matrix.freeze();
                (matrix, slots)
            });
            self.sparse = Some(Box::new(CompiledInterior {
                updates,
                short_rows: spd.as_ref().and_then(|_| ShortRows::bind(&matrix)),
                origins: None,
                transpose,
                spd,
                matrix,
                // SparseFactor::analyze_with binds each pattern on first
                // use. Grounded LDL blocks need neither map.
                plan: PlanSlot::default(),
                subset: PlanSlot::default(),
            }));
        }
        Ok(rows)
    }

    fn build(
        &mut self,
        k: f64,
        workers: usize,
        log: &mut RefineLog,
        lanes: &mut Vec<ColumnLane>,
    ) -> Result<Built> {
        let before = log.attempts;
        log.combined = self.refined[RefinePhase::Build as usize];
        // Workers split columns only. Even a singleton or a cancelled
        // batch must take the same row certificate as a serial build.
        log.row_workers = 1;
        let n = self.range.len();
        // The LDL layout is fixed by the symbolic plan. Reserve its tail
        // up front so packing the factor need not relocate the stamps.
        let tail = match n {
            _ if self.diagonal_modes => 0,
            1 => 0,
            2 => 4,
            _ => {
                let compiled = self.sparse.as_ref().unwrap();
                compiled.spd.as_ref().map_or(0, |spd| {
                    let sums = if compiled.origins.is_some() { n } else { 0 };
                    spd.plan.factor_nnz() + n + sums
                })
            }
        };
        let mut values = Vec::with_capacity(self.ib_slots.end + tail);
        for stamp in self.ii.iter().chain(&self.bi).chain(&self.ib) {
            values.push(stamp.value(k)?);
        }
        let grounded = self.lanczos.as_ref().is_some_and(|m| m.grounded(k));
        let factor = if self.diagonal_modes {
            // The real/imaginary certificate qualifies the continuous RC
            // model. Every positive implicit step solves that same passive
            // DAE, including substeps, corners and shortened final steps.
            if k <= 0. || values[..n].iter().any(|&d| d <= 0.) {
                return Err(error("nonpositive modal companion"));
            }
            InteriorFactor::Modal
        } else {
            InteriorFactor::new(self, &mut values, grounded)?
        };
        if matches!(factor, InteriorFactor::Spd(_)) {
            if let Some(corrections) = self.lanczos.as_mut().and_then(|b| b.correction(k)) {
                return Ok(Built {
                    numeric: Numeric {
                        factor,
                        values: values.into_boxed_slice(),
                    },
                    corrections,
                });
            }
        }
        let mut corrections = Vec::new();
        let append = |corrections: &mut Vec<Entry>, j, x: &[f64]| {
            for (i, row) in groups(&self.bi, &values[self.bi_slots.clone()]) {
                let v = dot(row, x);
                if v != 0. {
                    corrections.push((i, j, v));
                }
            }
        };
        let columns = groups(&self.ib, &values[self.ib_slots.clone()]);
        if let InteriorFactor::Spd(plan) = &factor {
            let compiled = self.sparse.as_mut().unwrap();
            let ws = &mut compiled.spd.as_mut().unwrap().ws;
            let ii = &values[..self.ii.len()];
            let columns: Vec<_> = columns.collect();
            let count = workers.min(columns.len());
            if n >= PAR_MIN_COLUMN_ROWS && count > 1 {
                // Each lane owns a contiguous column range. Share only the
                // factored workspace and concatenate in original column order.
                let ws = &*ws;
                if lanes.len() < count {
                    lanes.resize_with(count, ColumnLane::default);
                }
                let combined = log.combined;
                let jobs = lanes[..count].iter_mut().enumerate();
                let solved = parallel_jobs(jobs, count, |(lane, part)| {
                    let start = columns.len() * lane / count;
                    let end = columns.len() * (lane + 1) / count;
                    let log = &mut part.log;
                    log.combined = combined;
                    log.row_workers = 1;
                    part.scratch.resize(2 * n, 0.);
                    let (rhs, x) = part.scratch.split_at_mut(n);
                    for &(j, column) in &columns[start..end] {
                        fill_rhs(rhs, column);
                        x.copy_from_slice(rhs);
                        apply_ldl(plan, ws, x)?;
                        certify_spd(
                            &compiled.matrix,
                            compiled.short_rows.as_ref(),
                            ii,
                            x,
                            rhs,
                            log,
                            |r, d| {
                                d.copy_from_slice(r);
                                apply_ldl(plan, ws, d)
                            },
                        )?;
                        append(&mut part.corrections, j, x);
                    }
                    Ok(())
                });
                for lane in &mut lanes[..count] {
                    corrections.append(&mut lane.corrections);
                    log.merge(&mut lane.log);
                }
                solved?;
            } else {
                let (rhs, x) = ColumnLane::scratch(lanes, 2 * n).split_at_mut(n);
                // Even a partial batch shares the sparse traversal. Keep
                // a singleton tail scalar and leave unused lanes at zero.
                let single = usize::from(columns.len() % 4 == 1);
                let (batches, tail) = columns.split_at(columns.len() - single);
                for batch in batches.chunks(4) {
                    let rows = ws.rhs4_mut();
                    rows.fill([0.; 4]);
                    for (lane, &(_, (edges, col))) in batch.iter().enumerate() {
                        for (edge, &v) in edges.iter().zip(col) {
                            if v != 0. {
                                rows[edge.j][lane] = v;
                            }
                        }
                    }
                    plan.apply_multi4(ws)
                        .map_err(|_| error("invalid passive LDL workspace"))?;
                    // Recreate each sparse RHS for the original residual check.
                    // Emit corrections column-first, exactly as for scalar solves.
                    for (lane, &(j, column)) in batch.iter().enumerate() {
                        fill_rhs(rhs, column);
                        for (dst, row) in x.iter_mut().zip(ws.rhs4_mut()) {
                            *dst = row[lane];
                        }
                        // Refine a failing lane alone. The others keep their bits.
                        certify_spd(
                            &compiled.matrix,
                            compiled.short_rows.as_ref(),
                            ii,
                            x,
                            rhs,
                            log,
                            |r, d| {
                                d.copy_from_slice(r);
                                apply_ldl(plan, ws, d)
                            },
                        )?;
                        append(&mut corrections, j, x);
                    }
                }
                for &(j, column) in tail {
                    fill_rhs(rhs, column);
                    x.copy_from_slice(rhs);
                    apply_ldl(plan, ws, x)?;
                    certify_spd(
                        &compiled.matrix,
                        compiled.short_rows.as_ref(),
                        ii,
                        x,
                        rhs,
                        log,
                        |r, d| {
                            d.copy_from_slice(r);
                            apply_ldl(plan, ws, d)
                        },
                    )?;
                    append(&mut corrections, j, x);
                }
            }
        } else {
            let mut small = [0.; 6];
            let scratch = if n <= 2 {
                &mut small[..3 * n]
            } else {
                ColumnLane::scratch(lanes, 3 * n)
            };
            let (rhs, rest) = scratch.split_at_mut(n);
            let (x, work) = rest.split_at_mut(n);
            for (j, column) in columns {
                fill_rhs(rhs, column);
                factor.solve(self, &values, (rhs, None), x, work, log)?;
                append(&mut corrections, j, x);
            }
        }
        self.refined[RefinePhase::Build as usize] = log.attempts != before;
        Ok(Built {
            numeric: Numeric {
                factor,
                values: values.into_boxed_slice(),
            },
            corrections,
        })
    }
}

fn fill_rhs(rhs: &mut [f64], (edges, col): (&[Stamp], &[f64])) {
    rhs.fill(0.);
    for (edge, &v) in edges.iter().zip(col) {
        if v != 0. {
            rhs[edge.j] = v;
        }
    }
}

fn apply_ldl(plan: &ldl_railless::Plan, ws: &LdlWorkspace, x: &mut [f64]) -> Result<()> {
    plan.apply_into(ws, x)
        .map_err(|_| error("invalid passive LDL workspace"))
}

// Accept x unchanged when it already meets the residual limit. Otherwise
// refine it with solve(r, d), which overwrites d with the cached factor's
// solution of A d = r. ii holds the packed entries of this coefficient. The
// stored values of matrix can belong to a different one.
fn certify_interior(
    matrix: &Matrix,
    ii: &[f64],
    x: &mut [f64],
    b: &[f64],
    log: &mut RefineLog,
    solve: impl FnMut(&[f64], &mut [f64]) -> Result<()>,
) -> Result<()> {
    if !log.combined
        && !matrix.interior_screen_failed::<false>(ii, x, b, RESIDUAL_TAU, log.row_workers)
    {
        return Ok(());
    }
    refine_interior(matrix, ii, x, b, log, solve)
}

fn refine_interior(
    matrix: &Matrix,
    ii: &[f64],
    x: &mut [f64],
    b: &[f64],
    log: &mut RefineLog,
    mut solve: impl FnMut(&[f64], &mut [f64]) -> Result<()>,
) -> Result<()> {
    // Keep the high-water mark across blocks. Each slice is overwritten
    // before use, including the first residual of every new solve.
    let n = x.len();
    if log.scratch.len() < 3 * n {
        log.scratch.resize(3 * n, 0.);
    }
    let (r, rest) = log.scratch[..3 * n].split_at_mut(n);
    let (delta, trial) = rest.split_at_mut(n);
    // Compare the initial iterate and all trials with the same arithmetic.
    let eta_comp = if all_finite(x) {
        let (failed, eta) = matrix.interior_residual(
            ii,
            x,
            b,
            r,
            log.combined.then_some(RESIDUAL_TAU),
            log.row_workers,
        );
        if log.combined && !failed {
            return Ok(());
        }
        eta
    } else {
        f64::INFINITY
    };
    if eta_comp <= RESIDUAL_TAU {
        return finite_solution(x);
    }
    log.attempts += 1;
    let mut best = eta_comp;
    if eta_comp.is_finite() {
        for _ in 0..MAX_INTERIOR_REFINE {
            solve(r, delta).inspect_err(|_| {
                log.rejected.get_or_insert((eta_comp, best));
            })?;
            for ((t, &x), &d) in trial.iter_mut().zip(&*x).zip(&*delta) {
                *t = x + d;
            }
            // best is still above the limit, so a certified finite trial
            // strictly improves it. No further correction needs its RHS.
            if !matrix.interior_screen_failed::<true>(ii, trial, b, RESIDUAL_TAU, log.row_workers) {
                x.copy_from_slice(trial);
                log.recovered += 1;
                return Ok(());
            }
            // Retain the exact error for the progress check and diagnostics,
            // and the full residual for the next correction.
            let next = matrix
                .interior_residual(ii, trial, b, r, None, log.row_workers)
                .1;
            if !next.is_finite() || next >= best || !all_finite(trial) {
                break;
            }
            best = next;
            x.copy_from_slice(trial);
            if best <= RESIDUAL_TAU {
                log.recovered += 1;
                return Ok(());
            }
        }
    }
    log.rejected.get_or_insert((eta_comp, best));
    Err(error("passive interior solve failed residual check"))
}

enum InteriorFactor {
    Modal,
    Scalar,
    Pair(Rook),
    Sparse(Arc<PackedPlan>),
    Spd(Arc<ldl_railless::Plan>),
}

// The inverse norm of a grounded ladder grows quadratically with length.
// A Schur cancellation warning alone need not mean the original interior
// lost rank. Certify the symmetric part after multiplying each row by the
// sign of its diagonal. For split AC [G -wC; -wC -G] the cross terms cancel,
// leaving two copies of G. Each strongly connected resistive component
// must be diagonally dominant with a resolved path to a strict row.
fn grounded_interior(a: &Matrix) -> bool {
    let n = a.dim();
    let diagonal: Vec<_> = (0..n).map(|i| a.get(i, i)).collect();
    check_grounding(a, None, |i| diagonal[i], &mut Components::new(n + 1))
}

fn check_grounding(
    a: &Matrix,
    symmetric: Option<&[f64]>,
    diagonal: impl Fn(usize) -> f64,
    sets: &mut Components,
) -> bool {
    let n = a.dim();
    let limit = crate::linear::schur_warning_threshold(n);
    for i in 0..n {
        let d = diagonal(i);
        let mut branches = 0.;
        let packed = symmetric.map(|ii| &ii[a.row_slots(i)]);
        for (p, &(j, stored)) in a.row(i).iter().enumerate() {
            if i == j {
                continue;
            }
            let v = if let Some(row) = packed {
                row[p]
            } else if stored == a.get(j, i) {
                stored
            } else {
                return false;
            };
            let other = diagonal(j);
            if d.is_sign_positive() == other.is_sign_positive() {
                branches += v.abs();
                if j < i && v.abs() > limit * d.abs().max(other.abs()) {
                    sets.join(j, i);
                }
            }
        }
        if d.abs() < branches || d == 0. {
            return false;
        }
        if d.abs() - branches > limit * d.abs() {
            sets.join(n, i);
        }
    }
    let ground = sets.root(n);
    (0..n).all(|i| sets.root(i) == ground)
}

impl InteriorFactor {
    fn new(block: &mut Block, values: &mut Vec<f64>, grounded: bool) -> Result<Self> {
        let n = block.range.len();
        let ii = &values[..block.ii.len()];
        match n {
            1 => {
                if ii.first().is_none_or(|&pivot| pivot == 0.) {
                    return Err(error("singular scalar passive interior"));
                }
                Ok(Self::Scalar)
            }
            2 => {
                let mut rook = Rook::default();
                let mut lu = [[0.; 2]; 2];
                for (stamp, &a) in block.ii.iter().zip(ii) {
                    lu[stamp.i][stamp.j] = a;
                }
                rook.factor(&mut lu, 2)
                    .map_err(|_| error("unresolved passive interior pivot"))?;
                values.extend_from_slice(lu.as_flattened());
                Ok(Self::Pair(rook))
            }
            _ => {
                let compiled = block.sparse.as_mut().unwrap();
                // Retain the grounding certificate even if roundoff would
                // give a floating island a tiny positive final pivot.
                if let Some(spd) = &mut compiled.spd {
                    // The SPD plan was bound only after checking both G and C
                    // against their transposes, including every off-diagonal.
                    if spd.plan.factor_into(ii, &mut spd.ws).is_ok()
                        && (grounded || spd.grounded(&compiled.matrix, ii))
                    {
                        spd.ws.pack(values);
                        if let Some(origins) = &compiled.origins {
                            origins.pack_sums(&compiled.matrix, values);
                        }
                        return Ok(Self::Spd(spd.plan.clone()));
                    }
                }
                let mut subset;
                let (matrix, slot) = if ii.contains(&0.) {
                    subset = Matrix::new(n);
                    for (s, &v) in block.ii.iter().zip(ii) {
                        subset.add(s.i, s.j, v);
                    }
                    (&subset, &mut compiled.subset)
                } else {
                    // Only the full LU fallback needs a materialized stamp.
                    for (entry, &v) in compiled.matrix.entries_mut().iter_mut().zip(ii) {
                        entry.1 = v;
                    }
                    (&compiled.matrix, &mut compiled.plan)
                };
                let mut lu = SparseFactor::analyze_with(matrix, slot)?;
                lu.factor(matrix)?;
                // Check before any RHS solve. Even zero sources and zero
                // coupling columns can hide a floating interior island.
                let warning = if grounded_interior(matrix) {
                    // The grounding proof replaces only the inverse norm
                    // estimate. Keep the LU pivot and solve residual guards.
                    lu.pivot_warning(n)
                } else {
                    let scales: Vec<f64> = (0..n)
                        .map(|i| matrix.row(i).iter().map(|&(_, a)| a.abs()).sum())
                        .collect();
                    lu.schur_rank_warning(&scales, n)
                };
                if warning {
                    return Err(error("unresolved passive interior rank"));
                }
                Ok(Self::Sparse(lu.pack(values)))
            }
        }
    }

    fn solve_transpose(
        &self,
        block: &Block,
        values: &[f64],
        (b, boundary): (&[f64], Option<&[f64]>),
        x: &mut [f64],
        work: &mut [f64],
        log: &mut RefineLog,
    ) -> Result<()> {
        let lu = &values[block.ib_slots.end..];
        match self {
            Self::Scalar => x[0] = b[0] / values[0],
            Self::Pair(rook) => {
                let first = b[rook.q[0] as usize] / lu[0];
                let second = (b[rook.q[1] as usize] - lu[1] * first) / lu[3];
                x[rook.p[1] as usize] = second;
                x[rook.p[0] as usize] = first - lu[2] * second;
            }
            Self::Spd(_) | Self::Modal => {
                return self.solve(block, values, (b, boundary), x, work, log)
            }
            Self::Sparse(plan) => {
                plan.solve_transpose(lu, b, x, work);
                let compiled = block.sparse.as_ref().unwrap();
                let ii = &values[..block.ii.len()];
                let gathered: Vec<f64>;
                let (matrix, ii) = match &compiled.transpose {
                    Some((matrix, slots)) => {
                        gathered = slots.iter().map(|&p| ii[p]).collect();
                        (matrix, &gathered[..])
                    }
                    None => (&compiled.matrix, ii),
                };
                return certify_interior(matrix, ii, x, b, log, |r, d| {
                    plan.solve_transpose(lu, r, d, work);
                    Ok(())
                });
            }
        }
        finite_solution(x)
    }

    fn solve(
        &self,
        block: &Block,
        values: &[f64],
        (b, boundary): (&[f64], Option<&[f64]>),
        x: &mut [f64],
        work: &mut [f64],
        log: &mut RefineLog,
    ) -> Result<()> {
        let lu = &values[block.ib_slots.end..];
        match self {
            Self::Scalar => x[0] = b[0] / values[0],
            Self::Modal => {
                for ((v, &rhs), &d) in x.iter_mut().zip(b).zip(values) {
                    *v = rhs / d;
                }
            }
            Self::Pair(rook) => x.copy_from_slice(&rook.solve(lu, 2, &[b[0], b[1]])),
            Self::Sparse(plan) => {
                plan.solve(lu, b, x, work);
                let ii = &block.sparse.as_ref().unwrap().matrix;
                return certify_interior(ii, &values[..block.ii.len()], x, b, log, |r, d| {
                    plan.solve(lu, r, d, work);
                    Ok(())
                });
            }
            Self::Spd(plan) => {
                let compiled = block.sparse.as_ref().unwrap();
                let ii = &values[..block.ii.len()];
                let (lu, sums) = lu.split_at(plan.factor_nnz() + x.len());
                let solve = |x: &mut [f64]| match &compiled.updates {
                    Some(updates) => updates.solve(lu, x),
                    None => plan.solve_packed(lu, x),
                };
                if let (Some(origins), Some(xb)) = (&compiled.origins, boundary) {
                    origins.center(ii, sums, xb, b, x, work);
                    solve(x);
                    for (v, &origin) in x.iter_mut().zip(&*work) {
                        *v += origin;
                    }
                    // Extreme origins can overflow even with a finite b.
                    // Give the original system its ordinary solve in that case.
                    if !all_finite(x) {
                        x.copy_from_slice(b);
                        solve(x);
                    }
                } else {
                    x.copy_from_slice(b);
                    solve(x);
                }
                return certify_spd(
                    &compiled.matrix,
                    compiled.short_rows.as_ref(),
                    ii,
                    x,
                    b,
                    log,
                    |r, d| {
                        d.copy_from_slice(r);
                        plan.solve_packed(lu, d);
                        Ok(())
                    },
                );
            }
        }
        finite_solution(x)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circuit::schur::{Block as CondenseBlock, Refresh, State};
    use crate::circuit::{CircuitBuilder, GROUND};
    use crate::linear::{solve, Backend, NewtonPlan, RankPolicy};
    use std::sync::Arc;

    const M: usize = 4;

    fn branch(a: &mut Matrix, i: usize, j: usize, v: f64) {
        a.add(i, i, v);
        a.add(j, j, v);
        a.add(i, j, -v);
        a.add(j, i, -v);
    }

    #[test]
    fn scheduled_updates_preserve_packed_ldl_order() -> Result<()> {
        let n = 2_113;
        let mut a = Matrix::new(n);
        for i in 1..n {
            branch(&mut a, i - 1, i, 1.);
            if i >= 19 && i % 3 != 0 {
                branch(&mut a, i - 19, i, 0.125);
            }
            a.add(i, i, 0.25);
        }
        a.freeze();
        let pattern = CscPattern::from_matrix(&a)?.pattern;
        let plan =
            ldl_railless::Plan::build_interior(n, &pattern.col_ptr, &pattern.row_idx).unwrap();
        let updates = TriangularUpdates::bind(&pattern, &plan).unwrap();
        let mut workspace = LdlWorkspace::new(&plan);
        let values: Vec<_> = (0..n)
            .flat_map(|i| a.row(i).iter().map(|&(_, v)| v))
            .collect();
        plan.factor_into(&values, &mut workspace).unwrap();
        let mut packed = Vec::new();
        workspace.pack(&mut packed);
        for mut rhs in [
            vec![-0.; n],
            (0..n).map(|i| ((i * 199) % 317) as f64 - 157.).collect(),
        ] {
            let mut reference = rhs.clone();
            plan.solve_packed(&packed, &mut reference);
            updates.solve(&packed, &mut rhs);
            assert!(crate::sparse_lu::same_stamp(&rhs, &reference));
        }
        Ok(())
    }

    #[test]
    fn short_row_screen_reads_the_selected_coefficients() {
        let n = 512;
        let mut a = Matrix::new(n);
        for i in 1..n {
            branch(&mut a, i - 1, i, 1.);
        }
        for i in (0..n - 3).step_by(4) {
            branch(&mut a, i, i + 2, 1.);
        }
        a.freeze();
        let rows = ShortRows::bind(&a).unwrap();
        let values: Vec<_> = (0..n)
            .flat_map(|i| a.row(i).iter().map(|&(_, v)| v))
            .collect();
        let mut x = vec![1.; n];
        let mut b = vec![0.; n];
        let agrees = |x: &[f64], b: &[f64]| {
            let passed = rows.passes(&a, &values, x, b);
            assert_eq!(
                passed,
                !a.interior_screen_failed::<false>(&values, x, b, RESIDUAL_TAU, 1)
            );
            passed
        };
        assert!(agrees(&x, &b));
        for i in [3, 4, n - 1] {
            b[i] = 1.;
            assert!(!agrees(&x, &b));
            b[i] = 0.;
        }
        x[7] = f64::NAN;
        assert!(!agrees(&x, &b));
        x[7] = 1.;
        let mut different = values;
        different[a.slot(4, 4)] += 1.;
        assert!(!rows.passes(&a, &different, &x, &b));
    }

    #[test]
    fn mapped_histories_replay_tied_edges_in_packed_order() -> Result<()> {
        // Two interleaved components, two boundary terms on one row,
        // and a private row deliberately outside the passive history.
        for workers in [1, 4, 8] {
            let mut g = Matrix::new(6);
            for (i, j) in [(0, 2), (1, 2), (0, 3), (2, 4), (3, 5)] {
                branch(&mut g, i, j, 1.);
            }
            let mut oracle = PassiveSchur::new(g.clone(), Matrix::new(6), 2, 1)?;
            let mut s = PassiveSchur::new(g, Matrix::new(6), 2, workers)?;
            let indices = [5, 0, 6, 2];
            let rows: Vec<_> = s.order.iter().map(|&i| indices[i]).collect();
            let mut history = [1., f64::NAN, 3., 0., 0., -2., 4.];
            let packed = indices.map(|i| history[i]);
            let expected = s.reduce_passive_rhs(1., &[0.; 2], &packed)?;
            let mut rhs = [0.; 2];
            s.reduce(1., &history, &mut rhs, true, Some(&rows))?;
            assert_eq!(rhs.as_slice(), expected.as_slice());
            for v in [0.25, 0.5, -1.] {
                let mut x = [0.; 4];
                s.expand(1., &[v, 2. * v], &history, true, Some(&rows), |s| {
                    s.write_interior(&mut x)
                })?;
                let expected = oracle.expand_passive_endpoint(1., &[v, 2. * v], &packed)?;
                assert!(x
                    .iter()
                    .zip(expected)
                    .all(|(&x, y)| x.to_bits() == y.to_bits()));
            }
            history[6] = f64::NAN;
            assert!(s.reduce(1., &history, &mut rhs, true, Some(&rows)).is_err());
        }
        Ok(())
    }

    #[test]
    fn spd_block_boundary_columns_are_zero_ulp_at_eight_workers() -> Result<()> {
        // Uneven lane ranges and a scalar tail after four serial batches.
        const PORTS: usize = 17;
        const N: usize = 1024;
        let mut g = Matrix::new(PORTS + N);
        let mut c = Matrix::new(g.dim());
        for i in PORTS..g.dim() {
            if i > PORTS {
                branch(&mut g, i - 1, i, 1. + (i % 7) as f64 * 0.03);
            }
            c.add(i, i, 0.001);
        }
        for j in 0..PORTS {
            branch(&mut g, j, PORTS + j * N / PORTS, 0.7 + j as f64 * 0.02);
            branch(&mut c, j, PORTS + N - 1 - j * N / PORTS, 0.13);
        }
        let mut schur = PassiveSchur::new(g, c, PORTS, 8)?;
        let block = &mut schur.blocks[0];
        let mut build = |workers| -> Result<_> {
            let built = block.build(0.375, workers, &mut RefineLog::default(), &mut Vec::new())?;
            assert!(matches!(built.numeric.factor, InteriorFactor::Spd(_)));
            assert_eq!(built.corrections.len(), PORTS * PORTS);
            Ok(built
                .corrections
                .into_iter()
                .map(|(i, j, v)| (i, j, v.to_bits()))
                .collect::<Vec<_>>())
        };
        assert_eq!(build(1)?, build(8)?);
        Ok(())
    }

    #[test]
    fn boundary_merges_match_ordered_additions_at_all_worker_counts() -> Result<()> {
        // Enough scalar blocks to dispatch every lane. The small term
        // between opposite large terms must round away before cancellation.
        let big = 2_f64.powi(54);
        for m in [8, 256, 257, 1025] {
            let n = m + PAR_MIN_INTERIOR_ROWS;
            let mut g = Matrix::new(n);
            let mut c = Matrix::new(n);
            g.add(0, m - 1, big);
            c.add(0, 0, 0.125);
            g.add(1, 1, 1.);
            c.add(1, 1, -1.);
            for t in 0..n - m {
                let b = m + t;
                let j = m - 1 - (t / 4) % (m - 1);
                g.add(b, b, 1.);
                g.add(b, j, 1.);
                g.add(b, 0, -0.5);
                g.add(0, b, [big, 1., -big, 0.25][t % 4]);
                g.add(m - 1, b, [1., -1.][t % 2]);
            }
            for workers in [1, 4, 8] {
                let mut schur = PassiveSchur::new(g.clone(), c.clone(), m, workers)?;
                assert_eq!(schur.partitions.len(), workers);
                // Modal taps can be appended out of order before the first build.
                for v in [1., -big, 0.5] {
                    schur.bb.push(Stamp {
                        i: 0,
                        j: m - 1,
                        g: v,
                        c: 0.,
                    });
                }
                for k in [1., 0.] {
                    let mut expected = Matrix::new(m);
                    for s in &schur.bb {
                        expected.add(s.i, s.j, s.value(k)?);
                    }
                    // Replay A_bi A_ib for unit scalar interiors directly.
                    for b in m..n {
                        for &(j, x) in g.row(b) {
                            if j < m {
                                for i in [0, m - 1] {
                                    expected.add(i, j, -(g.get(i, b) * x));
                                }
                            }
                        }
                    }
                    let h = schur.prepare_for_k(k)?;
                    let bits = |a: &Matrix, i| {
                        a.row(i)
                            .iter()
                            .map(|&(j, v)| (j, v.to_bits()))
                            .collect::<Vec<_>>()
                    };
                    for i in 0..m {
                        assert_eq!(
                            bits(h, i),
                            bits(&expected, i),
                            "m={m} workers={workers} row={i}"
                        );
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn wide_boundary_rejects_overflow_during_accumulation() -> Result<()> {
        let m = 257;
        let mut g = Matrix::new(m + 1);
        g.add(0, 0, f64::MAX);
        g.add(0, m, -f64::MAX);
        g.add(m, 0, 1.);
        g.add(m, m, 1.);
        let mut schur = PassiveSchur::new(g, Matrix::new(m + 1), m, 1)?;
        assert!(schur.prepare_for_k(0.).is_err());
        assert_eq!(schur.cache_len(), 0);
        assert_eq!(schur.stats().fallbacks, 1);
        Ok(())
    }

    #[test]
    fn dominant_block_with_full_partitions_is_zero_ulp() -> Result<()> {
        // Half the rows but most of the solves. The other eight blocks
        // share boundary entries with the wide block and with each other.
        const PORTS: usize = 9;
        const N: usize = 2048;
        let mut g = Matrix::new(PORTS + 2 * N);
        let mut c = Matrix::new(g.dim());
        for i in 0..2 * N {
            let row = PORTS + i;
            g.add(row, row, 0.01);
            if i == 0 || (i >= N && i % 256 == 0) {
                branch(&mut g, 0, row, 0.7);
            } else {
                branch(&mut g, row - 1, row, 1. + (i % 7) as f64 * 0.03);
            }
            if (7..N).contains(&i) && i % 3 == 0 {
                branch(&mut g, row - 7, row, 0.125);
            }
        }
        for j in 1..PORTS {
            branch(&mut c, j, PORTS + j * N / PORTS, 0.13);
        }
        let trace = |workers| -> Result<_> {
            let mut schur = PassiveSchur::new(g.clone(), c.clone(), PORTS, workers)?;
            assert_eq!(schur.partitions.len(), workers);
            let mut bits = Vec::new();
            for k in [0., 0.375] {
                let h = schur.prepare_for_k(k)?;
                for i in 0..PORTS {
                    bits.extend((0..PORTS).map(|j| h.get(i, j).to_bits()));
                }
                // Only one column is live at DC. The next build must
                // actually split columns even with no spare partitions.
                let count = if k == 0. { 1 } else { workers };
                assert_eq!(schur.partitions[0].columns.len(), count);
                for part in &schur.partitions {
                    assert_eq!(part.log.row_workers, 1);
                }
            }
            Ok((bits, schur.refinement_stats()))
        };
        let serial = trace(1)?;
        for workers in [4, 8] {
            assert_eq!(serial, trace(workers)?);
        }
        Ok(())
    }

    #[test]
    fn dense_and_sparse_boundary_merges_preserve_cancelled_slots() -> Result<()> {
        // Four corrections cover a 2x2 table. Padding the boundary with
        // an unused row selects the sparse merge for the same stamps.
        for boundary in [2, 3] {
            let n = boundary + 4;
            let mut g = Matrix::new(n);
            for i in boundary..n {
                branch(&mut g, 0, i, 1.);
            }
            let mut schur = PassiveSchur::new(g, Matrix::new(n), boundary, 1)?;
            let h = schur.prepare_for_k(1.)?;
            assert_eq!(h.row(0).len(), 1);
            assert_eq!(h.row(0)[0].0, 0);
            assert_eq!(h.row(0)[0].1.to_bits(), 0f64.to_bits());
            assert!(h.row(1).is_empty());
        }
        Ok(())
    }

    fn rc(n: usize) -> (Matrix, Matrix) {
        let mut g = Matrix::new(M + n);
        let mut c = Matrix::new(M + n);
        for i in 0..M + n {
            g.add(i, i, 0.25 + (i % 5) as f64 * 0.07);
            c.add(i, i, 0.1 + (i % 3) as f64 * 0.03);
        }
        for i in M + 1..M + n {
            branch(&mut g, i - 1, i, 1.3);
            branch(&mut c, i - 1, i, 0.22);
        }
        for j in 0..M {
            branch(&mut g, j, M + j * n / M, 0.9 + j as f64 * 0.12);
            branch(&mut c, j, M + n - 1 - j * n / M, 0.35);
        }
        branch(&mut g, 0, 2, 0.45);
        branch(&mut c, 1, 3, 0.17);
        (g, c)
    }

    fn close(actual: f64, expected: f64) {
        assert!(
            actual == expected || (actual - expected).abs() < 1e-13 * expected.abs(),
            "{actual:e} vs {expected:e}"
        );
    }

    #[test]
    fn reduced_rshunt_is_passive_but_identical_vccs_is_not() -> Result<()> {
        for extra in ["", "G1 b 0 b 0 1e-12"] {
            let mut c = crate::parse_netlist(&format!(
                ".options rshunt=1e12\nI1 0 in 1m\nR0 in 0 1k\nR1 in a 1k\nR2 a b 2k\nR3 b out 3k\nC1 out 0 1p\n{extra}"
            ))?;
            c.reduced_newton = true;
            let zero = c.initial();
            c.stage(1e-10, &zero, 1e10, &zero, &Backend::Sparse)?;
            let w = c.workspace.lock().unwrap();
            if extra.is_empty() {
                let reduced = w.reduced.as_ref().unwrap();
                assert_eq!(reduced.interior.len(), 3);
                let passive = &reduced.assembler.as_ref().unwrap().passive;
                assert!(matches!(
                    passive.cache.last().unwrap().1.blocks[0].factor,
                    InteriorFactor::Spd(_)
                ));
            } else {
                assert!(w.reduced.is_none());
                assert_eq!(w.reduced_ineligible, Some("non_passive_interior"));
            }
        }
        Ok(())
    }

    #[test]
    fn reduced_rshunt_alone_generates_zero_thermal_noise() -> Result<()> {
        let c = crate::parse_netlist(".options rshunt=1e12\nI1 0 out AC 1\nC1 out 0 1p")?;
        let out = c.node("out").unwrap();
        let noise = c.noise_sweep(&[1e3], (out, GROUND), "i1", &Backend::Sparse)?;
        assert_eq!(noise[0].output_psd, 0.);
        assert_eq!(noise[0].input_psd, 0.);
        Ok(())
    }

    #[test]
    fn large_mesh_border_is_bounded_before_symbolic_analysis() {
        assert!(!border_fits(8192, 192, 192));
        assert!(!border_fits(32_767, 64, 64));
        assert!(border_fits(35_600, 68, 68));
        assert!(border_fits(60_000, 90, 90));
        assert!(border_fits(35_600, 256, 256));
        assert!(!border_fits(35_600, 257, 1));
        assert!(!border_fits(60_000, 192, 192));
        assert!(!border_fits(usize::MAX, 1, 1));
        assert!(!border_fits(1, usize::MAX, usize::MAX));
    }

    #[test]
    fn large_mesh_schur_matches_full_rc_cc_kcl() -> Result<()> {
        for (width, height, ports) in [(89, 40, 68), (100, 60, 90)] {
            let plane = width * height;
            let n = 10 * plane;
            let mut g = Matrix::new(ports + n);
            let mut c = Matrix::new(g.dim());
            for i in 0..n {
                let row = ports + i;
                c.add(row, row, 0.125);
                for (stride, connected) in [
                    (1, i % width != 0),
                    (width, i % plane >= width),
                    (plane, i >= plane),
                ] {
                    if connected {
                        branch(&mut g, row, row - stride, 1.);
                        branch(&mut c, row, row - stride, 0.0625);
                    }
                }
            }
            for j in 0..ports {
                branch(&mut g, j, ports + j * plane / ports, 0.5);
            }
            let start = std::time::Instant::now();
            let mut schur = PassiveSchur::new(g.clone(), c.clone(), ports, 8)?;
            let xb: Vec<_> = (0..ports).map(|p| p as f64 / ports as f64).collect();
            let hxb = schur.h_red(2.)?.product(&xb);
            assert_eq!(schur.blocks.len(), 1);
            assert!(matches!(
                schur.cache[0].1.blocks[0].factor,
                InteriorFactor::Spd(_)
            ));
            let xi = schur.expand_passive_endpoint(2., &xb, &vec![0.; n])?;
            eprintln!(
                "{n} interiors, {ports} ports, 8 workers, {:?}, {} cached bytes",
                start.elapsed(),
                schur.cached_bytes
            );
            let x = [xb, xi].concat();
            for (i, (gx, cx)) in g.product_rows(&x).zip(c.product_rows(&x)).enumerate() {
                let expected = hxb.get(i).copied().unwrap_or_default();
                assert!((gx + 2. * cx - expected).abs() < 1e-12);
            }
        }
        Ok(())
    }

    #[test]
    fn oversized_border_keeps_independent_rc_reduction() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let ports: Vec<_> = (0..192).map(|_| b.private_node()).collect();
        for &p in &ports {
            b.current(GROUND, p, crate::Source::Dc(1e-4));
            b.resistor(p, GROUND, 1000.);
        }
        let small = b.private_node();
        b.resistor(ports[0], small, 100.);
        b.capacitor(small, GROUND, 2e-13);
        let mut prev = GROUND;
        for i in 0..8192 {
            let node = b.private_node();
            b.resistor(node, ports[i * ports.len() / 8192], 100.);
            b.capacitor(node, prev, 1e-13);
            prev = node;
        }
        let mut c = b.build()?;
        let zero = c.initial();
        let (full, _) = c.stage(1e-10, &zero, 1e10, &zero, &Backend::Sparse)?;
        c.reduced_newton = true;
        let (x, _) = c.stage(1e-10, &zero, 1e10, &zero, &Backend::Sparse)?;
        let w = c.workspace.lock().unwrap();
        assert_eq!(w.reduced.as_ref().unwrap().interior, [small.0]);
        assert!(x.iter().zip(full).all(|(a, b)| (a - b).abs() <= 1e-13));
        Ok(())
    }

    #[test]
    fn coupled_giant_interior_declines_dense_border() -> Result<()> {
        // Every interior DC net is independent. Coupling C joins all of
        // them into a single component just inside the old 256-port cap.
        const PORTS: usize = 192;
        const N: usize = 8192;
        assert!(border_fits(N, 2, 2));
        assert!(!border_fits(N, PORTS, PORTS));
        let mut b = CircuitBuilder::new();
        let ports: Vec<_> = (0..PORTS).map(|_| b.private_node()).collect();
        for &p in &ports {
            b.current(GROUND, p, crate::Source::Dc(1e-4));
            b.resistor(p, GROUND, 1000.);
        }
        let mut prev = GROUND;
        for i in 0..N {
            let node = b.private_node();
            b.resistor(node, ports[i * PORTS / N], 100.);
            b.capacitor(node, prev, 1e-13);
            b.capacitor(node, GROUND, 2e-13);
            prev = node;
        }
        let circuit = b.build()?;
        let run = |workers, reduced| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            c.reduced_newton = reduced;
            let zero = vec![0.; N + PORTS];
            let (x, metrics) = c.stage(1e-10, &zero, 1e10, &zero, &Backend::Sparse)?;
            assert!(metrics.structural_nnz < 7 * zero.len());
            assert_eq!(c.sparse_calls().0, 1);
            if reduced {
                let w = c.workspace.lock().unwrap();
                assert_eq!(w.reduced_ineligible, Some("passive_border_budget"));
                assert!(w.reduced.is_none());
            }
            Ok(x)
        };
        let full = run(1, false)?;
        let one = run(1, true)?;
        for (&x, y) in one.iter().zip(full) {
            assert!((x - y).abs() <= 1e-13);
        }
        for workers in [12, 20] {
            for (&x, y) in one.iter().zip(run(workers, true)?) {
                assert_eq!(x.to_bits(), y.to_bits());
            }
        }
        Ok(())
    }

    #[test]
    fn passive_schur_rhs_and_endpoint_match_full_gaussian_elimination() -> Result<()> {
        for n in [1, 2, 4, 16] {
            let (g, c) = rc(n);
            let mut block = PassiveSchur::new(g.clone(), c.clone(), M, 4)?;
            for (step, k) in [0., 0.375, 3.5, 0.375].into_iter().enumerate() {
                let d = M + n;
                let b: Vec<_> = (0..d)
                    .map(|i| 0.3 + i as f64 * 0.17 + step as f64)
                    .collect();
                let mut a = Matrix::new(d);
                let mut rows = vec![vec![0.; d + 1]; d];
                for (i, row) in rows.iter_mut().enumerate() {
                    for (j, entry) in row[..d].iter_mut().enumerate() {
                        *entry = g.get(i, j) + k * c.get(i, j);
                        a.add(i, j, *entry);
                    }
                    row[d] = b[i];
                }
                // Eliminate the interior directly on the full augmented
                // matrix, leaving H and the reduced RHS in the first M rows.
                for p in M..d {
                    let pivot = rows[p].clone();
                    for (i, row) in rows.iter_mut().enumerate() {
                        if i < M || i > p {
                            let multiplier = row[p] / pivot[p];
                            for (v, &u) in row.iter_mut().zip(&pivot) {
                                *v -= multiplier * u;
                            }
                        }
                    }
                }

                let (bb, bi) = b.split_at(M);
                let rhs = block.reduce_passive_rhs(k, bb, bi)?;
                let h = block.h_red(k)?;
                for i in 0..M {
                    for (j, &expected) in rows[i][..M].iter().enumerate() {
                        close(h.get(i, j), expected);
                    }
                    close(rhs[i], rows[i][d]);
                }
                let (xb, _) = solve(h, &rhs, &Backend::Auto)?;
                let xi = block.expand_passive_endpoint(k, &xb, bi)?;
                let (full, _) = solve(&a, &b, &Backend::Auto)?;
                for (&x, expected) in xb.iter().chain(&xi).zip(full) {
                    close(x, expected);
                }
            }
            assert_eq!(
                block.stats(),
                ReducePhaseStats {
                    cache_hits: 9,
                    cache_misses: 3,
                    fallbacks: 0,
                    rhs_reductions: 4,
                    endpoint_expansions: 4,
                    ..Default::default()
                }
            );
        }
        Ok(())
    }

    #[test]
    fn grounding_requires_a_strong_anchor_in_each_signed_component() {
        let mut a = Matrix::new(4);
        branch(&mut a, 0, 1, 1.);
        branch(&mut a, 2, 3, -1.);
        // The symmetric cross term drops out of the signed quadratic form.
        a.add(1, 3, -0.5);
        a.add(3, 1, -0.5);
        a.add(0, 0, 1.);
        assert!(!grounded_interior(&a));
        a.add(2, 2, -1e-12);
        assert!(!grounded_interior(&a));
        a.add(2, 2, -1.);
        assert!(grounded_interior(&a));
        a.add(3, 1, 0.1);
        assert!(!grounded_interior(&a));
    }

    #[test]
    fn packed_grounding_rechecks_signed_islands_in_caller_order() -> Result<()> {
        let mut g = Matrix::new(5);
        branch(&mut g, 1, 2, 1.);
        branch(&mut g, 3, 4, -1.);
        g.add(2, 4, -0.5);
        g.add(4, 2, -0.5);
        g.add(1, 1, 0.25);
        let mut c = Matrix::new(5);
        c.add(3, 3, -1.);
        let mut schur = PassiveSchur::new(g, c, 1, 1)?;
        let block = &mut schur.blocks[0];
        let compiled = block.sparse.as_mut().unwrap();
        let spd = compiled.spd.as_mut().unwrap();
        for (k, expected) in [(1., true), (0., false), (1e-12, false), (0.25, true)] {
            let ii = block
                .ii
                .iter()
                .map(|s| s.value(k))
                .collect::<Result<Vec<_>>>()?;
            let mut reference = compiled.matrix.clone();
            for (entry, &v) in reference.entries_mut().iter_mut().zip(&ii) {
                entry.1 = v;
            }
            assert_eq!(grounded_interior(&reference), expected);
            assert_eq!(spd.grounded(&compiled.matrix, &ii), expected);
        }
        Ok(())
    }

    #[test]
    fn packed_grounding_preserves_worker_bits_without_restamping() -> Result<()> {
        let (g, c) = partition(MIN_CENTER_ROWS, 8);
        let b = vec![0.125; g.dim() - M];
        let mut reference = None;
        for workers in [1, 4, 8] {
            let mut schur = PassiveSchur::new(g.clone(), c.clone(), M, workers)?;
            schur.prepare_endpoint_origins();
            assert_eq!(schur.partitions.len(), workers);
            let mut bits = Vec::new();
            for k in [1., 0., 0.375, 1.] {
                let h = schur.prepare_for_k(k)?;
                for i in 0..M {
                    bits.extend((0..M).map(|j| h.get(i, j).to_bits()));
                }
                let x = schur.expand_passive_endpoint(k, &[0.3, -0., 1., -0.1], &b)?;
                bits.extend(x.iter().map(|v| v.to_bits()));
                let system = &schur.cache.last().unwrap().1;
                for (block, numeric) in schur.blocks.iter().zip(&system.blocks) {
                    let compiled = block.sparse.as_ref().unwrap();
                    assert!(compiled.origins.is_some());
                    assert!(matches!(numeric.factor, InteriorFactor::Spd(_)));
                    assert!(compiled.matrix.value_bits().all(|v| v == 1_f64.to_bits()));
                    bits.extend(numeric.values.iter().map(|v| v.to_bits()));
                }
            }
            assert_eq!(&bits, reference.get_or_insert_with(|| bits.clone()));
        }
        Ok(())
    }

    #[test]
    fn passive_lu_binding_waits_for_fallback_and_is_reused() -> Result<()> {
        use crate::linear::SPARSE_ANALYSES;

        let (g, mut c) = rc(4);
        c.add(M, M, -16.);
        let before = SPARSE_ANALYSES.get();
        let mut schur = PassiveSchur::new(g, c, M, 1)?;
        schur.prepare_for_k(0.)?;
        assert_eq!(SPARSE_ANALYSES.get(), before);
        for k in [1., 2., 0.] {
            schur.prepare_for_k(k)?;
            assert_eq!(SPARSE_ANALYSES.get(), before + 1);
        }
        Ok(())
    }

    #[test]
    fn passive_ldl_falls_back_to_lu_without_poisoning_cached_solves() -> Result<()> {
        for asymmetric in [false, true] {
            let (mut g, mut c) = rc(4);
            if asymmetric {
                g.add(M, M + 1, 0.125);
            } else {
                // Invertible but indefinite at k=1.
                c.add(M, M, -16.);
            }
            let mut schur = PassiveSchur::new(g.clone(), c.clone(), M, 4)?;
            let b = [1., 2., 3., 4.];
            let first = schur.expand_passive_endpoint(0., &[0.; M], &b)?;
            assert_eq!(
                matches!(schur.cache[0].1.blocks[0].factor, InteriorFactor::Spd(_)),
                !asymmetric
            );
            let mut a = Matrix::new(4);
            for i in 0..4 {
                for j in 0..4 {
                    a.add(i, j, g.get(M + i, M + j) + c.get(M + i, M + j));
                }
            }
            let (expected, _) = solve(&a, &b, &Backend::Sparse)?;
            let actual = schur.expand_passive_endpoint(1., &[0.; M], &b)?;
            assert!(matches!(
                schur.cache[1].1.blocks[0].factor,
                InteriorFactor::Sparse(_)
            ));
            for (x, y) in actual.into_iter().zip(expected) {
                close(x, y);
            }
            assert_eq!(first, schur.expand_passive_endpoint(0., &[0.; M], &b)?);
        }
        Ok(())
    }

    #[test]
    fn floating_interiors_fail_closed_even_with_zero_rhs_and_preserve_cache() -> Result<()> {
        for n in [1, 2, 4, 16] {
            let mut g = Matrix::new(n + 1);
            let mut c = Matrix::new(n + 1);
            g.add(0, 0, 1.);
            for i in 1..n {
                branch(&mut g, i, i + 1, 0.3);
            }
            // At DC the whole interior floats. The capacitor anchors it
            // to the boundary for every positive integration coefficient.
            branch(&mut c, 0, 1, 0.75);
            let mut block = PassiveSchur::new(g, c, 1, 4)?;
            let saved = block.h_red(1.)?.get(0, 0).to_bits();
            for k in 2..=512 {
                block.h_red(k as f64)?;
            }
            let budget = block.cached_bytes;
            let zero = vec![0.; n];
            assert!(block.h_red(0.).is_err());
            assert!(block.reduce_passive_rhs(0., &[0.], &zero).is_err());
            assert!(block.expand_passive_endpoint(0., &[0.], &zero).is_err());
            assert_eq!(block.stats().fallbacks, 3);
            assert_eq!(block.h_red(1.)?.get(0, 0).to_bits(), saved);
            assert_eq!(block.stats().cache_hits, 1);
            block.h_red(1_f64.next_up())?;
            block.evict_to(budget);
            // The hit refreshed 1.0, so 2.0 is the least recently used.
            block.h_red(2.)?;
            assert_eq!(block.stats().cache_hits, 1);
            block.h_red(1.)?;
            assert_eq!(block.stats().cache_hits, 2);
            block.evict_to(0);
            assert_eq!(block.cache.len(), 1);
            assert_eq!(block.cached_bytes, block.cache[0].1.bytes());
            assert_eq!(block.h_red(1.)?.get(0, 0).to_bits(), saved);
        }
        Ok(())
    }

    fn trace(n: usize, workers: usize) -> Result<Vec<u64>> {
        let (g, c) = rc(n);
        let mut block = PassiveSchur::new(g, c, M, workers)?;
        let mut bits = Vec::new();
        for (step, k) in [1., 4., 1.].into_iter().enumerate() {
            let h = block.h_red(k)?;
            for i in 0..M {
                bits.extend((0..M).map(|j| h.get(i, j).to_bits()));
            }
            let sources = vec![0.25 + step as f64; n];
            let boundary = [0.3, -0.4, 0.8, -0.0];
            let rhs = block.reduce_passive_rhs(k, &boundary, &sources)?;
            let x = block.expand_passive_endpoint(k, &boundary, &sources)?;
            bits.extend(rhs.iter().chain(&x).map(|v| v.to_bits()));
        }
        Ok(bits)
    }

    #[test]
    fn passive_one_and_four_workers_are_zero_ulp() -> Result<()> {
        for n in [1, 2, 4, 16, 1024] {
            assert_eq!(trace(n, 1)?, trace(n, 4)?);
        }
        Ok(())
    }

    // Interleave the interiors and share boundary rows. The first internal
    // edge is capacitive only, so G alone would split every nontrivial block.
    fn partition(n: usize, count: usize) -> (Matrix, Matrix) {
        let mut g = Matrix::new(M + n * count);
        let mut c = Matrix::new(g.dim());
        for i in 0..g.dim() {
            g.add(i, i, 0.5 + (i % 7) as f64 * 0.04);
            c.add(i, i, 0.1);
        }
        for id in 0..count {
            let first = M + id;
            let last = first + (n - 1) * count;
            branch(&mut g, id % M, first, 0.75);
            branch(&mut c, (id + 1) % M, last, 0.25);
            for row in 1..n {
                let i = first + row * count;
                branch(&mut c, i - count, i, 0.3);
                if row > 1 {
                    branch(&mut g, i - count, i, 0.9);
                }
            }
        }
        branch(&mut g, 1, 3, 0.375);
        (g, c)
    }

    #[test]
    fn interleaved_passive_blocks_match_full_lu() -> Result<()> {
        for n in [1, 2, 4, 8] {
            let (g, c) = partition(n, 11);
            let mut schur = PassiveSchur::new(g.clone(), c.clone(), M, 4)?;
            assert_eq!(schur.blocks.len(), 11);
            let mut red = [f64::NAN; M];
            let mut xi = vec![f64::NAN; g.dim() - M];
            for (step, k) in [0., 0.125, 3., 0.125].into_iter().enumerate() {
                let mut a = g.clone();
                a.add_scaled(&c, k);
                let b: Vec<_> = (0..g.dim())
                    .map(|i| 0.25 + ((i + step) % 11) as f64 * 0.1)
                    .collect();
                let (full, _) = solve(&a, &b, &Backend::Sparse)?;
                let (bb, bi) = b.split_at(M);
                schur.reduce_passive_rhs_into(k, bi, &mut red)?;
                for (dst, &v) in red.iter_mut().zip(bb) {
                    *dst += v;
                }
                let (xb, _) = solve(schur.prepare_for_k(k)?, &red, &Backend::Sparse)?;
                schur.expand_passive_internal_into(k, &xb, bi, &mut xi)?;
                for (&actual, expected) in xb.iter().chain(&xi).zip(full) {
                    assert!((actual - expected).abs() < 1e-13);
                    close(actual, expected);
                }
            }
            assert_eq!(schur.stats().cache_misses, 3);
            assert_eq!(schur.stats().cache_hits, 9);
        }
        Ok(())
    }

    #[test]
    fn passive_ladder_uses_exact_keys_and_times_only_opted_in_phases() -> Result<()> {
        let (g, c) = partition(2, 64);
        let mut schur = PassiveSchur::new_timed(g, c, M, 1)?;
        let keys = [0., -0., 1., 1_f64.next_up()]
            .into_iter()
            .chain((2..62).map(f64::from));
        for k in keys.clone() {
            schur.prepare_for_k(k)?;
        }
        let built = schur.stats();
        assert_eq!(built.cache_misses, 64);
        assert!(built.schur_solve_ns > 0 && built.assemble_red_ns > 0);
        let mut out = [0.; M];
        for k in keys.rev() {
            schur.reduce_passive_rhs_into(k, &[0.4; 128], &mut out)?;
            schur.expand_passive_internal_into(k, &out, &[0.5; 128], &mut [0.; 128])?;
        }
        let hits = schur.stats();
        assert_eq!(hits.cache_hits, 128);
        assert_eq!(hits.cache_misses, 64);
        assert_eq!(hits.schur_solve_ns, built.schur_solve_ns);
        assert!(hits.gather_b_ns > 0 && hits.rhs_solve_ns > 0 && hits.expand_ns > 0);
        assert!(hits.assemble_red_ns > built.assemble_red_ns);
        Ok(())
    }

    #[test]
    fn passive_cache_charges_numeric_storage_and_shared_plans_deterministically() -> Result<()> {
        assert_eq!(CACHE_BYTES, 256 << 20);
        assert_eq!(FACTOR_CACHE_BYTES, 1 << 30);
        let mut reference = None;
        for workers in [1, 4, 8] {
            let (g, c) = partition(8, 2048);
            let mut schur = PassiveSchur::new(g, c, M, workers)?;
            for k in [0., 1., 2., 1., 3.] {
                schur.prepare_for_k(k)?;
            }
            let budget = schur.cache[2..].iter().map(|(_, v)| v.bytes()).sum();
            schur.evict_to(budget);
            assert_eq!(schur.cached_bytes, budget);
            assert_eq!(budget, *reference.get_or_insert(budget));
            assert_eq!(
                schur.cache.iter().map(|e| e.0).collect::<Vec<_>>(),
                [1f64.to_bits(), 3f64.to_bits()]
            );
            let [(_, a), (_, b)] = schur.cache.as_slice() else {
                unreachable!()
            };
            for (a, b) in a.blocks.iter().zip(&b.blocks) {
                let (InteriorFactor::Spd(x), InteriorFactor::Spd(y)) = (&a.factor, &b.factor)
                else {
                    unreachable!()
                };
                assert!(Arc::ptr_eq(x, y));
            }
        }
        Ok(())
    }

    #[test]
    fn distributed_rc_arena_fits_per_coefficient_target() -> Result<()> {
        let (g, c) = partition(64, 3200);
        let mut schur = PassiveSchur::new(g, c, M, 4)?;
        schur.prepare_for_k(1.)?;
        let system = &schur.cache[0].1;
        let numeric = system
            .blocks
            .iter()
            .map(|b| size_of_val(&*b.values))
            .sum::<usize>()
            + system.blocks.capacity() * size_of::<Numeric>();
        eprintln!(
            "204800 interiors numeric={numeric} charged={}",
            schur.cached_bytes
        );
        assert!(numeric <= 25 << 20);
        assert_eq!(
            schur.cached_bytes,
            size_of::<(u64, System)>() + system.h.frozen_bytes() + numeric
        );
        Ok(())
    }

    #[test]
    fn lanczos_one_port_preserves_ground_and_tap_capacitance() -> Result<()> {
        const N: usize = 96;
        let mut g = Matrix::new(N + 1);
        let mut c = Matrix::new(N + 1);
        let mut shunts = vec![Some(0.); N + 1];
        for (i, cap) in shunts.iter_mut().enumerate().skip(1) {
            branch(&mut g, i - 1, i, 1.);
            branch(&mut c, i - 1, i, 0.3e-15);
            *cap = Some(1e-15);
            c.add(i, i, 1e-15);
        }
        let mut exact = PassiveSchur::new(g.clone(), c.clone(), 1, 1)?;
        let mut pattern = Matrix::new(1);
        pattern.add(0, 0, 1.);
        let mut a = ReducedDomainAssembler::new(
            PassiveSchur::new(g, c, 1, 4)?,
            &ReducedPlan::analyze(&pattern)?,
        )?;
        let mut dc = vec![1.8; N + 1];
        let mut observed = vec![false; N + 1];
        observed[N] = true;
        assert!(a
            .certify_evolution(5e-11, &dc, &observed, &shunts)
            .is_empty());
        observed[N] = false;
        dc[N] -= 1e-5;
        assert!(a
            .certify_evolution(5e-11, &dc, &observed, &shunts)
            .is_empty());
        dc[N] = dc[0];
        let pencils = a.certify_evolution(5e-11, &dc, &observed, &shunts);
        assert_eq!(pencils.len(), 1);
        assert_eq!(pencils[0].s0, [vec![0.]]);
        let rows = a.bind_evolution(&pencils)?;
        assert!((1..N).contains(&rows.len()));
        for k in [4e9, 4e10, 4e11, 1.6e12] {
            let y = exact.h_red(k)?.get(0, 0);
            let projected = a.passive.h_red(k)?.get(0, 0);
            assert!((projected - y).abs() <= 1e-4 * y);
        }
        Ok(())
    }

    #[test]
    fn lanczos_isolated_block_requires_ground_and_zero_history() -> Result<()> {
        const N: usize = MIN_MODAL_ROWS;
        let mut g = Matrix::new(N + 1);
        let mut c = Matrix::new(N + 1);
        g.add(0, 0, 0.25);
        for i in 1..=N {
            if i > 1 {
                branch(&mut g, i - 1, i, 1.);
            }
            c.add(i, i, 1e-15);
        }
        let mut pattern = Matrix::new(1);
        pattern.add(0, 0, 1.);
        let plan = ReducedPlan::analyze(&pattern)?;
        let build = |g| ReducedDomainAssembler::new(PassiveSchur::new(g, c.clone(), 1, 4)?, &plan);
        let select = |a: &mut ReducedDomainAssembler, dc: &[f64]| {
            a.certify_evolution(5e-11, dc, &[false; N + 1], &[None; N + 1])
        };
        let mut dc = [0.; N + 1];
        assert!(select(&mut build(g.clone())?, &dc).is_empty());
        g.add(1, 1, 1.);
        let mut a = build(g)?;
        dc[N] = f64::MIN_POSITIVE;
        assert!(select(&mut a, &dc).is_empty());
        dc[N] = 0.;
        let pencils = select(&mut a, &dc);
        assert_eq!(pencils.len(), 1);
        assert!(a.bind_evolution(&pencils)?.is_empty());
        assert_eq!(a.passive.h_red(4e10)?.get(0, 0), 0.25);
        let mut output = [1.];
        a.passive.reduce_passive_rhs_into(4e10, &[], &mut output)?;
        assert_eq!(output, [0.]);
        assert!(a
            .passive
            .expand_passive_endpoint(4e10, &[1.], &[])?
            .is_empty());
        Ok(())
    }

    #[test]
    fn lanczos_net_lift_certifies_one_component_and_declines_bad_neighbors() -> Result<()> {
        // Three independent, interleaved interiors share two ports.
        // Each resistive net has one driver and cross-net coupling is
        // purely capacitive. The second component has a negative shunt,
        // the third has no DC path, even though G + k C is invertible.
        const N: usize = MIN_CENTER_ROWS;
        let mut g = Matrix::new(2 + 3 * N);
        let mut c = Matrix::new(g.dim());
        for bank in 0..3 {
            for j in 0..N {
                let i = 2 + 3 * j + bank;
                let port = j % 2;
                if bank != 2 {
                    branch(&mut g, port, i, 0.01);
                    g.add(i, i, 1e-12);
                }
                branch(&mut c, port, i, 0.5e-15);
                c.add(i, i, if bank == 1 { -1e-15 } else { 1e-15 });
                branch(&mut c, i, 2 + 3 * ((j + 1) % N) + bank, 0.2e-15);
            }
        }
        let mut exact = PassiveSchur::new(g.clone(), c.clone(), 2, 1)?;
        let mut test = PassiveSchur::new(g, c, 2, 4)?;
        test.prepare_endpoint_origins();
        let band = Band {
            k: 1e9..=2e11,
            f_knee: 1e10,
        };
        for (i, block) in test.blocks.iter_mut().enumerate() {
            block.lanczos = block.project(band.clone(), 4, None).map(Box::new);
            assert_eq!(block.lanczos.is_some(), i == 0);
        }
        for k in [5e8, 1e9, 1e10, 2e11, 3e11] {
            let a = exact.h_red(k)?;
            let b = test.h_red(k)?;
            for i in 0..2 {
                for j in 0..2 {
                    if band.k.contains(&k) {
                        assert!((a.get(i, j) - b.get(i, j)).abs() <= 1e-8 * a.get(i, j).abs());
                    } else {
                        assert_eq!(a.get(i, j).to_bits(), b.get(i, j).to_bits());
                    }
                }
            }
        }
        assert_eq!(test.blocks[0].lanczos.as_ref().unwrap().builds, 3);
        Ok(())
    }

    #[test]
    fn large_passive_block_build_is_zero_ulp() -> Result<()> {
        for (n, count) in [(1, 16_001), (2, 2_048), (4, 2_049), (8, 2_048), (75, 187)] {
            let (g, c) = partition(n, count);
            let trace = |workers| -> Result<Vec<u64>> {
                let mut schur = PassiveSchur::new(g.clone(), c.clone(), M, workers)?;
                assert_eq!(schur.blocks.len(), count);
                assert_eq!(schur.partitions.len(), workers);
                let h = schur.prepare_for_k(1.25)?;
                let mut bits = Vec::new();
                for i in 0..M {
                    bits.extend((0..M).map(|j| h.get(i, j).to_bits()));
                }
                let sources: Vec<_> = (0..n * count).map(|i| (i % 13) as f64 - 3.).collect();
                let mut red = [0.; M];
                let mut xi = vec![0.; n * count];
                schur.reduce_passive_rhs_into(1.25, &sources, &mut red)?;
                schur.expand_passive_internal_into(1.25, &red, &sources, &mut xi)?;
                bits.extend(red.iter().chain(&xi).map(|v| v.to_bits()));
                assert_eq!(schur.stats().cache_misses, 1);
                Ok(bits)
            };
            let reference = trace(1)?;
            for workers in [2, 4, 6, 8, 20] {
                assert_eq!(reference, trace(workers)?);
            }
        }
        Ok(())
    }

    #[test]
    fn ordered_expansion_borrows_unchanged_rows_and_publishes_only_on_success() -> Result<()> {
        const N: usize = PAR_MIN_INTERIOR_ROWS;
        let mut g = Matrix::new(N + 2);
        let mut c = Matrix::new(g.dim());
        for i in 2..g.dim() {
            g.add(i, i, 1.);
        }
        // The first edge cancels at k=1. The next edge still updates row 0.
        g.add(2, 0, -1.);
        c.add(2, 0, 1.);
        g.add(2, 1, -1.);
        g.add(N + 1, 1, 2.);
        let history = vec![-0.; N];
        for workers in [1, 4, 8, 20] {
            let mut schur = PassiveSchur::new(g.clone(), c.clone(), 2, workers)?;
            let mut out = vec![7.; N];
            assert!(schur
                .expand_passive_internal_into(1., &[1., f64::MAX], &history, &mut out)
                .is_err());
            assert!(out.iter().all(|&v| v == 7.));
            for k in [0., 1., 0.] {
                schur.rhs.fill(f64::NAN);
                schur.expand_passive_internal_into(k, &[1., 2.], &history, &mut out)?;
                assert_eq!((out[0], out[N - 1]), (3. - k, -4.));
                assert!(out[1..N - 1]
                    .iter()
                    .all(|v| v.to_bits() == (-0_f64).to_bits()));
            }
        }
        Ok(())
    }

    #[test]
    fn parallel_rhs_preserves_shared_rows_and_skips_cancelled_transfers() -> Result<()> {
        // Interleaved pairs all feed the same three rows. One row opens
        // at DC and a different row cancels at k=1, including on cache hits.
        const PAIRS: usize = 1025;
        let mut g = Matrix::new(3 + 2 * PAIRS);
        let mut c = Matrix::new(g.dim());
        for i in 0..g.dim() {
            g.add(i, i, 1.);
        }
        for i in 3..3 + PAIRS {
            let j = i + PAIRS;
            g.add(i, j, -0.5);
            g.add(0, i, -1.);
            g.add(0, j, 0.125);
            c.add(1, i, 0.5);
            g.add(2, j, 0.375);
            c.add(2, j, -0.375);
        }
        let trace = |workers| -> Result<Vec<u64>> {
            let mut schur = PassiveSchur::new(g.clone(), c.clone(), 3, workers)?;
            // A nonfinite source fails before preparation. Overflow in the
            // last pair fails after earlier transfers have been staged.
            let mut bad = vec![1.; 2 * PAIRS];
            let mut out = [7.; 3];
            bad[2 * PAIRS - 1] = f64::NAN;
            assert!(schur.reduce_passive_rhs_into(0., &bad, &mut out).is_err());
            assert_eq!(schur.cache_len(), 0);
            bad[PAIRS - 1] = f64::MAX;
            bad[2 * PAIRS - 1] = f64::MAX;
            assert!(schur.reduce_passive_rhs_into(0., &bad, &mut out).is_err());
            assert_eq!(out, [7.; 3]);

            let mut bits = Vec::new();
            for (step, k) in [0., 1., 0.25, 1., 0.].into_iter().enumerate() {
                let mut b = vec![0.3, -0., -0.];
                b.extend((0..2 * PAIRS).map(|i| ((i + step) % 37) as f64 / 7. - 2.5));
                let red = schur.reduce_passive_rhs(k, &b[..3], &b[3..])?;
                if k == 0. || k == 1. {
                    // Even subtracting an empty dot product can flip -0.
                    assert_eq!(red[1 + k as usize].to_bits(), (-0_f64).to_bits());
                }
                bits.extend(red.into_iter().map(f64::to_bits));
                bits.extend(schur.solve_transpose(k, &b)?.into_iter().map(f64::to_bits));
            }
            Ok(bits)
        };
        let serial = trace(1)?;
        for workers in [4, 8, 20] {
            assert_eq!(trace(workers)?, serial);
        }
        Ok(())
    }

    fn parity(actual: &[f64], expected: &[f64]) {
        assert_eq!(actual.len(), expected.len());
        for (&a, &b) in actual.iter().zip(expected) {
            assert!((a - b).abs() < 1e-13, "{a:e} vs {b:e}");
        }
    }

    fn nonlinear_trace(n: usize, workers: usize) -> Result<Vec<u64>> {
        // Interleave the RC chains in circuit order. Each has a capacitive
        // terminal whose Schur fill disappears at DC.
        let mut builder = CircuitBuilder::new();
        let left = builder.private_node();
        let chains: Vec<_> = (0..n)
            .map(|_| [(); 7].map(|_| builder.private_node()))
            .collect();
        let private = builder.private_node();
        let ports = [left, builder.private_node(), builder.private_node()];
        for port in ports {
            builder.resistor(port, GROUND, 2.);
        }
        for id in 0..7 {
            let mut prev = ports[id % 2];
            for layer in &chains {
                builder.resistor(prev, layer[id], 1.25);
                builder.capacitor(layer[id], GROUND, 0.5);
                prev = layer[id];
            }
            builder.capacitor(prev, ports[id % 2 + 1], 0.75);
        }
        builder.diode(left, ports[2], 0.01, 0.1);
        builder.diode(ports[1], GROUND, 0.01, 0.1);
        builder.diode(left, private, 0.01, 0.1);
        builder.resistor(private, GROUND, 1.);
        let circuit = builder.build()?;
        let workspace = circuit.workspace.lock().unwrap();
        let a = &workspace.matrix;
        let full = NewtonPlan::analyze(a)?;
        let slots = full.slots().1;
        let slot = |i, j| slots[a.slot(i, j)];
        let mut blocks = Plan::blocks(&circuit, a, &full);
        assert_eq!(blocks.len(), 7);
        assert!(blocks.iter().all(|b| b.interior.len() == n));
        // Model a Class B device with one private diode row. The reference
        // path must eliminate its raw Jacobian along with the passive blocks.
        let p = left.0;
        let d = private.0;
        blocks.push(CondenseBlock {
            kind: Kind::Dense,
            interior: vec![d],
            boundary: vec![p],
            branches: vec![],
            order: vec![],
            entries: CondenseBlock::dense_slots(
                1,
                1,
                [(0, 0, slot(d, d)), (0, 1, slot(d, p)), (1, 0, slot(p, d))],
            ),
        });
        let plan = Arc::new(Plan::from_blocks(a, &full, blocks, 1).unwrap());
        assert_eq!(plan.kept, ports.map(|v| v.0));
        let mut reference = State::new(plan.clone(), workers)?;
        let interior: Vec<_> = chains.iter().flatten().map(|v| v.0).collect();
        let order: Vec<_> = plan.kept.iter().chain(&interior).copied().collect();
        let pack = |matrix: &Matrix| {
            let mut packed = Matrix::new(order.len());
            for (i, &r) in order.iter().enumerate() {
                for (j, &c) in order.iter().enumerate() {
                    packed.add(i, j, matrix.get(r, c));
                }
            }
            packed
        };
        let g = &circuit.core.g;
        let c = &circuit.core.q.lin;
        let passive = PassiveSchur::new(pack(g), pack(c), ports.len(), workers)?;
        let mut direct = ReducedDomainAssembler::from_plan(passive, &plan)?;
        let mut reduced = plan.matrix.clone();
        let mut trace = Vec::new();
        for (step, k) in [0., 1.25, 1.25, 4., 0.].into_iter().enumerate() {
            let mut matrix = Matrix::clone(g);
            matrix.add_scaled(c, k);
            let mut rhs: Vec<_> = (0..a.dim()).map(|i| (i % 5) as f64 * 0.03).collect();
            let mut diode = |i, j: Option<usize>, v: f64| {
                let slope = 0.1 * (v / 0.1).exp();
                let source = slope * v - (0.1 * slope - 0.01);
                rhs[i] += source;
                if let Some(j) = j {
                    branch(&mut matrix, i, j, slope);
                    rhs[j] -= source;
                } else {
                    matrix.add(i, i, slope);
                }
                slope
            };
            let v = 0.04 * step as f64;
            let u = diode(p, Some(ports[2].0), v);
            let w = diode(ports[1].0, None, -v);
            let t = diode(p, Some(d), v * 0.5);
            let class_a = [(0, 0, u), (2, 0, -u), (0, 2, -u), (2, 2, u), (1, 1, w)];
            let class_b = [(0, 0, t - t * t / (1. + t))];
            let mut values = vec![0.; a.nnz()];
            for i in 0..a.dim() {
                for &(j, _) in a.row(i) {
                    values[slot(i, j)] = matrix.get(i, j);
                }
            }
            for chord in [false, true] {
                if chord {
                    for (i, b) in rhs.iter_mut().enumerate() {
                        *b -= 0.01 * (i % 7 + 1) as f64;
                    }
                }
                reference.reduce(
                    &values,
                    &rhs,
                    (!chord).then_some((k, Refresh::Full)),
                    false,
                    workers,
                    RankPolicy::Strict,
                )?;
                let mut bb = ports.map(|port| rhs[port.0]);
                bb[0] += t * rhs[d] / (1. + t);
                let bi: Vec<_> = interior.iter().map(|&i| rhs[i]).collect();
                let red = if chord {
                    direct.assemble_reduced_rhs_only(k, &bb, &bi)?
                } else {
                    let (jac, red) = direct.assemble_reduced(k, &class_a, &class_b, &bb, &bi)?;
                    parity(jac, &reference.red);
                    for ((_, v), &s) in reduced
                        .entries_mut()
                        .iter_mut()
                        .zip(plan.symbolic.slots().1)
                    {
                        *v = jac[s];
                    }
                    trace.extend(jac.iter().map(|v| v.to_bits()));
                    red
                };
                parity(red, &reference.rhs_red);
                trace.extend(red.iter().map(|v| v.to_bits()));
                let (full_x, _) = solve(&matrix, &rhs, &Backend::Sparse)?;
                let (xb, _) = solve(&reduced, red, &Backend::Sparse)?;
                let mut endpoint = vec![f64::NAN; a.dim()];
                endpoint[d] = (rhs[d] + t * xb[0]) / (1. + t);
                direct.expand_accepted_endpoint(k, &xb, &bi, &mut endpoint)?;
                parity(&endpoint, &full_x);
                trace.extend(endpoint.iter().map(|v| v.to_bits()));
            }
        }
        assert_eq!(direct.stats().cache_misses, 3);
        assert_eq!(direct.stats().cache_hits, 17);
        assert_eq!(direct.stats().rhs_reductions, 10);
        assert_eq!(direct.stats().endpoint_expansions, 10);
        Ok(trace)
    }

    #[test]
    fn direct_reduced_csc_matches_full_condense_on_nonlinear_rc_blocks() -> Result<()> {
        for n in [1, 2, 4, 8] {
            assert_eq!(nonlinear_trace(n, 1)?, nonlinear_trace(n, 4)?);
        }
        Ok(())
    }

    #[test]
    fn direct_reduced_parallel_slots_and_chords_are_zero_ulp() -> Result<()> {
        const DIM: usize = 16_673;
        const RED: usize = 4 * VALUE_JOB + 1;
        let mut g = Matrix::new(DIM);
        let mut c = Matrix::new(DIM);
        let mut pattern = Matrix::new(RED);
        let mut a = Vec::new();
        let mut b = Vec::new();
        for i in 0..RED {
            pattern.add(i, i, 1.);
            pattern.add(i, (i + 1) % RED, 1.);
            a.push((i, i, 0.25));
            a.push((i, (i + 1) % RED, 1e16));
            a.push((i, (i + 1) % RED, -1e16));
            b.push((i, (i + 1) % RED, 0.125));
        }
        for i in RED..DIM {
            branch(&mut g, i % RED, i, 0.5);
            c.add(i, i, 0.25);
        }
        let plan = ReducedPlan::analyze(&pattern)?;
        let run = |workers| -> Result<Vec<u64>> {
            let schur = PassiveSchur::new(g.clone(), c.clone(), RED, workers)?;
            let mut direct = ReducedDomainAssembler::new(schur, &plan)?;
            let bb = vec![0.25; RED];
            let mut bi: Vec<_> = (RED..DIM).map(|i| (i % 13) as f64 * 0.125).collect();
            let mut trace = Vec::new();
            let mut full = vec![f64::NAN; DIM];
            for k in [0., 2., 0.] {
                let (jac, rhs) = direct.assemble_reduced(k, &a, &b, &bb, &bi)?;
                assert_eq!(jac.iter().filter(|&&v| v == 0.125).count(), RED);
                let saved: Vec<_> = jac.iter().map(|v| v.to_bits()).collect();
                trace.extend(&saved);
                trace.extend(rhs.iter().map(|v| v.to_bits()));
                bi.rotate_left(1);
                let chord = direct.assemble_reduced_rhs_only(k, &bb, &bi)?;
                trace.extend(chord.iter().map(|v| v.to_bits()));
                assert!(direct.values.iter().map(|v| v.to_bits()).eq(saved));
                direct.expand_accepted_endpoint(k, &bb, &bi, &mut full)?;
                assert!(full.iter().all(|x| x.is_finite()));
                trace.extend(full.iter().map(|v| v.to_bits()));
            }
            Ok(trace)
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    #[test]
    fn sparse_overlay_preserves_pin_order_and_untouched_slots() -> Result<()> {
        const N: usize = 64;
        let mut pattern = Matrix::new(N);
        for i in 0..N {
            pattern.add(i, i, 1.);
        }
        let plan = ReducedPlan::analyze(&pattern)?;
        let mut slots = ActiveSlots {
            head: vec![usize::MAX; N],
            links: Vec::new(),
            dirty: DirtySlots::new(N),
        };
        let a = [(0, 0, 1e20), (1, 1, 0.), (0, 0, -1e20)];
        let b = [(0, 0, 0.125)];
        let refresh = slots.refresh(plan.slots().0, &a, &b, false)?;
        let mut base = [-0.; N];
        base[0] = 1.;
        let mut out = [f64::NAN; N];
        slots.overlay(&base, &mut out, refresh, 8)?;
        assert_eq!(out[0], 0.125);
        assert_eq!(out[1].to_bits(), 0_f64.to_bits());
        assert_eq!(out[2].to_bits(), (-0_f64).to_bits());
        base[N - 1] = f64::INFINITY;
        assert!(slots.overlay(&base, &mut out, Refresh::Full, 8).is_err());
        Ok(())
    }

    #[test]
    fn dirty_overlay_replays_tied_pins_and_recovers_after_errors() -> Result<()> {
        const N: usize = 2 * VALUE_JOB + 1;
        let mut pattern = Matrix::new(N);
        for i in 0..N {
            pattern.add(i, i, 1.);
        }
        let plan = ReducedPlan::analyze(&pattern)?;
        let mut g = Matrix::new(N + 1);
        let mut c = Matrix::new(N + 1);
        g.add(N, N, 1.);
        g.add(0, 0, 0.25);
        c.add(1, 1, 1.);
        let make = |workers| {
            ReducedDomainAssembler::new(PassiveSchur::new(g.clone(), c.clone(), N, workers)?, &plan)
        };
        let rhs = vec![-0.; N];
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        for workers in [1, 20] {
            let mut warm = make(workers)?;
            let mut a = [(0, 0, 1e16), (0, 0, -1e16), (N - 1, N - 1, 0.)];
            let mut b = [(0, 0, 0.125)];
            warm.assemble_reduced(1., &a, &b, &rhs, &[0.])?;
            warm.assemble_reduced_rhs_only(2., &rhs, &[1.])?;
            a[0].2 = 1e16_f64.next_up();
            a[2].2 = -0.;
            b[0].2 = 0.125_f64.next_up();
            for (step, k) in [1., 1., 1_f64.next_up(), 1.].into_iter().enumerate() {
                let (jac, red) = warm.assemble_reduced(k, &a, &b, &rhs, &[0.])?;
                let mut cold = make(1)?;
                let (expected, sources) = cold.assemble_reduced(k, &a, &b, &rhs, &[0.])?;
                assert_eq!(bits(jac), bits(expected));
                assert_eq!(bits(red), bits(sources));
                if step == 0 {
                    assert_eq!(warm.active.dirty.count(), 2);
                    assert!(warm.active.dirty.contains(N - 1));
                } else {
                    assert_eq!(warm.active.dirty.count(), 0);
                }
            }
            // The failed gather has already saved the new coefficient bits.
            // A serial gather fails before reaching the last dirty slot.
            b[0].2 = f64::NAN;
            a[2].2 = 1.;
            assert!(warm.assemble_reduced(1., &a, &b, &rhs, &[0.]).is_err());
            b[0].2 = 0.5;
            let (jac, _) = warm.assemble_reduced(1., &a, &b, &rhs, &[0.])?;
            assert_eq!(jac[0].to_bits(), 2.5_f64.to_bits());
            assert_eq!(jac[N - 1], 1.);
        }
        Ok(())
    }

    // Exercise a single large interior on both an RC line and a mesh with
    // shunt capacitance, nonlinear ports, changing history and k cache hits.
    #[test]
    fn large_rc_reduced_newton_stages_are_bitwise_deterministic() -> Result<()> {
        const N: usize = 6132;
        const PORTS: usize = 11;
        for mesh in [false, true] {
            let mut builder = CircuitBuilder::new();
            let ports: Vec<_> = (0..PORTS).map(|_| builder.private_node()).collect();
            let nodes: Vec<_> = (0..N).map(|_| builder.private_node()).collect();
            for (j, &p) in ports.iter().enumerate() {
                builder.current(GROUND, p, crate::Source::Dc(1e-4));
                builder.diode(p, GROUND, 1e-12, 0.026);
                builder.resistor(p, GROUND, 1000.);
                builder.resistor(p, nodes[j * N / PORTS], 50.);
            }
            for (i, &v) in nodes.iter().enumerate() {
                builder.capacitor(v, GROUND, 1e-15);
                if i > 0 {
                    builder.resistor(v, nodes[i - 1], 40. + (i % 7) as f64);
                }
                if mesh && i >= 12 {
                    builder.resistor(v, nodes[i - 12], 70.);
                }
            }
            let circuit = builder.build()?;
            for stress in [false, true] {
                let mut reference = None;
                for workers in [1, 4, 8, 20] {
                    let mut c = circuit.worker_clone()?;
                    c.set_osdi_workers(workers);
                    c.set_reduced_preset(Some(crate::ReducedPreset::Ax));
                    c.reduced_newton = true;
                    let mut x = c.initial();
                    let mut history = x.clone();
                    let mut trace = Vec::new();
                    let mut iterations = Vec::new();
                    let steps = if stress {
                        &[1e10, 1e10, 1e10, 2e10, 1e10][..]
                    } else {
                        &[1e10, 1e10, 2e10, 1e10][..]
                    };
                    for (step, &k) in steps.iter().enumerate() {
                        for (i, v) in nodes.iter().enumerate() {
                            history[v.0] = k * 1e-17 * ((step + i) % 7) as f64;
                        }
                        if stress && step == 1 {
                            // Perturb only the first coefficient, including on its later cache hit.
                            let mut w = c.workspace.lock().unwrap();
                            let reduced = w.reduced.as_mut().unwrap();
                            let passive = &mut reduced.assembler.as_mut().unwrap().passive;
                            detune(&mut passive.cache[0].1, &passive.blocks, 1. + 1e-9);
                        }
                        let (next, report) = c
                            .reduced_stage(step as f64 * 1e-10, &x, k, &history)?
                            .unwrap();
                        trace.extend(next.iter().map(|v| v.to_bits()));
                        iterations.push(report.iterations);
                        x = next;
                    }
                    let w = c.workspace.lock().unwrap();
                    let reduced = w.reduced.as_ref().unwrap();
                    let passive = &reduced.assembler.as_ref().unwrap().passive;
                    assert_eq!(passive.blocks.len(), 1);
                    assert_eq!(passive.order.len(), N);
                    let stats = passive.stats();
                    assert_eq!(iterations, vec![2; steps.len()]);
                    let count = if stress { 3 } else { 0 };
                    assert_eq!(stats.interior_refine_attempts, 2 * count);
                    assert_eq!(stats.interior_refine_recovered, 2 * count);
                    assert_eq!(
                        passive.refinement_stats(),
                        InteriorRefineStats {
                            interior_refine_attempts_reduce: count,
                            interior_refine_recovered_reduce: count,
                            interior_refine_attempts_expand: count,
                            interior_refine_recovered_expand: count,
                            ..Default::default()
                        }
                    );
                    assert_eq!(&trace, reference.get_or_insert_with(|| trace.clone()));
                }
            }
        }
        Ok(())
    }

    #[test]
    fn reduced_checkpoint_matches_warm_continuation_at_one_and_twenty_workers() -> Result<()> {
        use crate::{Config, Method, Simulator, Source};

        let h = 2_f64.powi(-36);
        let mut builder = CircuitBuilder::new();
        let input = builder.node("input");
        builder.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (12. * h, 0.5)]));
        for i in 0..8 {
            let mid = builder.node(&format!("mid{i}"));
            let out = builder.node(&format!("out{i}"));
            builder.resistor(input, mid, 100. + i as f64);
            builder.resistor(mid, out, 100.);
            builder.capacitor(mid, GROUND, 1e-12);
            builder.diode(out, GROUND, 1e-12, 0.026);
        }
        let circuit = builder.build()?;
        let make = |osdi_workers| {
            Simulator::new(
                circuit.worker_clone()?,
                Config {
                    reduced_newton: true,
                    osdi_workers,
                    backend: Backend::Sparse,
                    method: Method::TrBdf2,
                    adaptive: false,
                    initial_step: h,
                    max_step: h,
                    ..Default::default()
                },
                vec![],
                true,
            )
        };
        let mut warm = make(1)?;
        warm.advance(4. * h)?;
        let mut cold = make(20)?;
        cold.resume(&warm.checkpoint(&[])?)?;
        let step = |sim: &mut Simulator| -> Result<_> {
            let s = sim.step(10. * h)?.0;
            let bits = s
                .stage
                .iter()
                .chain(s.last.iter())
                .chain(sim.accepted_charge())
                .map(|v| v.to_bits())
                .collect::<Vec<_>>();
            Ok((s.end.to_bits(), bits, sim.trajectory_hash))
        };
        while warm.time < 10. * h {
            assert_eq!(step(&mut warm)?, step(&mut cold)?);
        }
        for sim in [&warm, &cold] {
            let timing = sim.circuit.newton_timing();
            assert_eq!(timing.condensed_rows, 8);
            assert_eq!(timing.condense_fallbacks, 0);
        }
        Ok(())
    }

    #[test]
    fn direct_reduced_validates_pattern_and_rebinds_changed_stamps() -> Result<()> {
        let mut g = Matrix::new(3);
        let mut c = Matrix::new(3);
        branch(&mut g, 0, 2, 1.);
        branch(&mut c, 1, 2, 1.);
        let mut pattern = Matrix::new(2);
        pattern.add(0, 0, 1.);
        pattern.add(1, 1, 1.);
        let plan = ReducedPlan::analyze(&pattern)?;
        let mut direct = ReducedDomainAssembler::new(PassiveSchur::new(g, c, 2, 1)?, &plan)?;
        let bb = [1., -0.];
        let bi = [2.];
        assert_eq!(direct.assemble_reduced_rhs_only(1., &bb, &bi)?, [2., 1.]);
        assert!(direct.passive.cache.last().unwrap().1.csc.is_none());
        // A nonzero k requires off-diagonal fill, which this plan lacks.
        assert!(direct.assemble_reduced(1., &[], &[], &bb, &bi).is_err());
        for stamp in [(0, 1, 1.), (2, 0, 1.), (0, 2, 1.), (0, 0, f64::NAN)] {
            assert!(direct
                .assemble_reduced(0., &[], &[stamp], &bb, &bi)
                .is_err());
        }
        for i in [0, 1, 0] {
            let (jac, _) = direct.assemble_reduced(0., &[(i, i, 1.)], &[], &bb, &bi)?;
            assert_eq!(jac[i], 1.);
            assert_eq!(jac[1 - i], 0.);
        }
        assert_eq!(direct.assemble_reduced(0., &[], &[], &bb, &bi)?.0, [0., 0.]);
        assert!(direct.assemble_reduced_rhs_only(0., &[], &bi).is_err());
        assert!(direct.assemble_reduced_rhs_only(0., &bb, &[]).is_err());
        assert!(direct
            .expand_accepted_endpoint(0., &bb, &bi, &mut [0.; 2])
            .is_err());
        Ok(())
    }

    #[test]
    fn centered_expansion_certifies_quiet_rows_against_the_original_rhs() -> Result<()> {
        const HALF: usize = 512;
        let n = 2 * HALF;
        let mut g = Matrix::new(n + 2);
        let mut c = Matrix::new(n + 2);
        for i in 0..n {
            let row = i + 2;
            if i % HALF == 0 {
                branch(&mut g, i / HALF, row, 1.);
            } else {
                branch(&mut g, row - 1, row, 0.1);
            }
            c.add(row, row, 1e-16);
        }
        for i in (0..HALF).step_by(5) {
            branch(&mut c, 2 + i, 2 + HALF + (131 * i + 17) % HALF, 1e-14);
        }
        let mut reference = None;
        for workers in [1, 4, 8, 20] {
            let mut schur = PassiveSchur::new(g.clone(), c.clone(), 2, workers)?;
            schur.prepare_endpoint_origins();
            let mut bits = Vec::new();
            for (k, xb) in [
                (1e11, [3e-9, 1.8]),
                (2e11, [1.2, 1e-9]),
                (1e11, [1e-9, 0.9]),
            ] {
                let history: Vec<_> = (2..n + 2)
                    .map(|i| {
                        k * c
                            .row(i)
                            .iter()
                            .map(|&(j, a)| a * xb[(j - 2) / HALF])
                            .sum::<f64>()
                    })
                    .collect();
                let x = schur.expand_passive_endpoint(k, &xb, &history)?;
                let block = &schur.blocks[0];
                let matrix = &block.sparse.as_ref().unwrap().matrix;
                let values = &schur.cache.last().unwrap().1.blocks[0].values;
                let ii = &values[..block.ii.len()];
                let mut b = history;
                b[0] += xb[0];
                b[HALF] += xb[1];
                let mut r = vec![0.; n];
                let eta = matrix.compensated_residual_values(ii, &x, &b, &mut r);
                assert!(eta <= RESIDUAL_TAU, "{eta:e}");
                for (i, &v) in x.iter().enumerate() {
                    assert!((v - xb[i / HALF]).abs() < 2e-11);
                    bits.push(v.to_bits());
                }
            }
            assert_eq!(schur.refinement_stats().interior_refine_attempts_expand, 0);
            assert_eq!(&bits, reference.get_or_insert_with(|| bits.clone()));
        }
        Ok(())
    }

    #[test]
    fn isolated_interior_uses_only_the_current_stage_reduction() -> Result<()> {
        let mut g = Matrix::new(5);
        branch(&mut g, 0, 2, 1.);
        branch(&mut g, 1, 3, 1.);
        branch(&mut g, 3, 4, 1.);
        g.add(1, 1, 1.);
        let mut s = PassiveSchur::new(g, Matrix::new(5), 1, 1)?;
        s.prepare_for_k(1.)?;
        // A second solve on the isolated three-row block would count
        // another refinement. The interleaved scalar must follow xb.
        detune(&mut s.cache[0].1, &s.blocks, 1. + 1e-9);
        for source in [1., -2.] {
            let history = [source, 0., 0., 0.];
            s.reduce_passive_rhs(1., &[0.], &history)?;
            for v in [0.25, 0.5] {
                let mut x = [0.; 4];
                s.expand(1., &[v], &history, true, None, |s| s.write_interior(&mut x))?;
                assert_eq!(x, [source, v, source, source]);
            }
        }
        let stats = s.refinement_stats();
        assert_eq!(stats.interior_refine_attempts_reduce, 2);
        assert_eq!(stats.interior_refine_attempts_expand, 0);
        let x = s.expand_passive_endpoint(1., &[1.], &[3., 0., 0., 0.])?;
        assert_eq!(x, [3., 1., 3., 3.]);
        assert_eq!(s.refinement_stats().interior_refine_attempts_expand, 1);
        Ok(())
    }

    // A quiet RC ladder beside a switching one, joined only by small
    // capacitors. The quiet net settles near 0 V, so its row scales shrink to
    // the roundoff that LDL fill carries over from the 1.8 V net.
    #[test]
    fn grounded_rc_ladder_refines_to_the_residual_limit_at_any_worker_count() -> Result<()> {
        const NETS: usize = 3;
        const HALF: usize = 750;
        const N: usize = 2 * HALF;
        let k = 1e10;
        let ports = 2 * NETS;
        let mut g = Matrix::new(ports + NETS * N);
        let mut c = Matrix::new(g.dim());
        for net in 0..NETS {
            let first = ports + net * N;
            for i in 0..N {
                if i % HALF != 0 {
                    // Six decades of conductance along each ladder.
                    let decade = ((i * 7919 + net) % 1009) as f64 / 1009. * 6. - 5.;
                    branch(&mut g, first + i - 1, first + i, 10_f64.powf(decade));
                }
                c.add(first + i, first + i, 1e-16);
            }
            // Most quiet rows see only their own net.
            for i in (0..HALF).step_by(5) {
                branch(
                    &mut c,
                    first + i,
                    first + HALF + (i * 131 + 17) % HALF,
                    1e-17,
                );
            }
            branch(&mut g, 2 * net, first, 1.);
            branch(&mut g, 2 * net + 1, first + HALF, 1.);
        }
        let xb: Vec<_> = (0..ports)
            .map(|i| if i % 2 == 0 { 0. } else { 1.8 })
            .collect();
        let settled = |i: usize| match i.checked_sub(ports) {
            None => xb[i],
            Some(i) => 1.8 * f64::from(i % N >= HALF),
        };
        let history: Vec<f64> = (ports..g.dim())
            .map(|i| k * c.row(i).iter().map(|&(j, v)| v * settled(j)).sum::<f64>())
            .collect();

        let mut reference = None;
        for workers in [1, 4, 8, 20] {
            let mut schur = PassiveSchur::new(g.clone(), c.clone(), ports, workers)?;
            assert_eq!(schur.blocks.len(), NETS);
            assert_eq!(schur.partitions.len(), workers.min(NETS));
            let x = schur.expand_passive_endpoint(k, &xb, &history)?;
            let stats = schur.stats();
            assert!(stats.interior_refine_attempts > 0);
            assert_eq!(
                stats.interior_refine_recovered,
                stats.interior_refine_attempts
            );
            assert_eq!(schur.rejected, None);

            let mut unrefined = 0_f64;
            for (plan, block) in schur.blocks.iter().zip(&schur.cache[0].1.blocks) {
                let mut b: Vec<_> = schur.order[plan.range.clone()]
                    .iter()
                    .map(|&i| history[i])
                    .collect();
                for (edge, a) in plan.ib.iter().zip(&block.values[plan.ib_slots.clone()]) {
                    b[edge.j] -= a * xb[edge.i];
                }
                let InteriorFactor::Spd(ldl) = &block.factor else {
                    unreachable!()
                };
                let matrix = &plan.sparse.as_ref().unwrap().matrix;
                let ii = &block.values[..plan.ii.len()];
                let mut raw = b.clone();
                ldl.solve_packed(&block.values[plan.ib_slots.end..], &mut raw);
                unrefined = unrefined.max(matrix.backward_error_values(ii, &raw, &b));
                let eta = matrix.backward_error_values(ii, &schur.x[plan.range.clone()], &b);
                assert!(eta <= RESIDUAL_TAU, "{eta:e}");
            }
            assert!(unrefined > RESIDUAL_TAU, "{unrefined:e}");

            let mut trace: Vec<_> = x.iter().map(|v| v.to_bits()).collect();
            let red = schur.reduce_passive_rhs(k, &vec![0.; ports], &history)?;
            trace.extend(red.iter().map(|v| v.to_bits()));
            trace.extend(schur.h_red(k)?.value_bits());
            assert_eq!(
                &(trace.clone(), stats),
                reference.get_or_insert((trace, stats))
            );
        }
        Ok(())
    }

    #[test]
    fn linked_star_expansions_pass_the_whole_block_compensated_limit() -> Result<()> {
        const LEAVES: usize = 6_000;
        let hub = |h: usize| 1 + h * (LEAVES + 1);
        let n = 2 * (LEAVES + 1);
        let mut g = Matrix::new(n + 1);
        for h in 0..2 {
            for leaf in hub(h) + 1..hub(h + 1) {
                branch(&mut g, hub(h), leaf, 0.1);
            }
        }
        branch(&mut g, hub(0), hub(1), 10.);
        g.add(0, 0, 1.);
        branch(&mut g, 0, hub(0), 0.1);
        let mut schur = PassiveSchur::new(g, Matrix::new(n + 1), 1, 1)?;
        let history = vec![0.; n];
        let mut b = history.clone();
        let mut r = vec![0.; n];
        // At 1 V only the second hub fails the ordinary screen. At 1.8 V
        // both pass it. The first hub needs correction in both cases.
        for v in [1., 1.8] {
            let x = schur.expand_passive_endpoint(0., &[v], &history)?;
            let block = &schur.blocks[0];
            let matrix = &block.sparse.as_ref().unwrap().matrix;
            let ii = &schur.cache[0].1.blocks[0].values[..block.ii.len()];
            b[0] = 0.1 * v;
            let eta = matrix.compensated_residual_values(ii, &x, &b, &mut r);
            assert!(eta <= RESIDUAL_TAU, "v={v}, eta={eta:e}");
        }
        Ok(())
    }

    #[test]
    fn flat_star_refines_past_hub_roundoff_but_rejects_a_floating_interior() -> Result<()> {
        const LEAVES: usize = 6_000;
        const V: f64 = 0.4433;
        let n = LEAVES + 1;
        let mut g = Matrix::new(n + 1);
        let mut c = Matrix::new(n + 1);
        for leaf in 2..g.dim() {
            branch(&mut g, 1, leaf, 1.);
        }
        // The only reference is a boundary capacitor. At k=1 the exact
        // solution is flat, yet the ordinary hub sum loses about 256.5 eps.
        branch(&mut c, 0, 1, 1.);
        let mut schur = PassiveSchur::new(g, c, 1, 1)?;
        let history = vec![0.; n];
        let x = schur.expand_passive_endpoint(1., &[V], &history)?;
        assert!(x.iter().all(|&v| v.to_bits() == V.to_bits()));
        let stats = schur.stats();
        assert_eq!(stats.interior_refine_attempts, 0);
        assert_eq!(stats.interior_refine_recovered, 0);
        assert!(schur.partitions[0].log.scratch.is_empty());
        let block = &schur.blocks[0];
        let matrix = &block.sparse.as_ref().unwrap().matrix;
        let ii = &schur.cache[0].1.blocks[0].values[..block.ii.len()];
        let mut b = history.clone();
        b[0] = V;
        let eta = matrix.backward_error_values(ii, &x, &b);
        assert!(eta > RESIDUAL_TAU, "{eta:e}");
        let mut r = vec![0.; n];
        let refined = matrix.compensated_residual_values(ii, &x, &b, &mut r);
        assert!(refined <= RESIDUAL_TAU, "{refined:e}");
        assert!(!matrix.backward_error_exceeds(ii, &x, &b, RESIDUAL_TAU));

        // Even a direct call to the cold path must leave this solution alone.
        let mut trial = x.clone();
        let mut log = RefineLog::default();
        refine_interior(matrix, ii, &mut trial, &b, &mut log, |_, _| unreachable!())?;
        assert_eq!(trial, x);
        assert_eq!((log.attempts, log.recovered, log.rejected), (0, 0, None));

        // At DC even a zero RHS must fail before any refinement. The
        // failed factorization must leave the cached k=1 solution usable.
        assert!(schur.expand_passive_endpoint(0., &[V], &history).is_err());
        assert_eq!(schur.stats().interior_refine_attempts, 0);
        assert_eq!(schur.expand_passive_endpoint(1., &[V], &history)?, x);
        Ok(())
    }

    #[test]
    fn boundary_column_refinement_is_zero_ulp_across_batch_tail_and_parallel_solves() -> Result<()>
    {
        // One worker takes a batch of four and a tail of two. With eight
        // or more workers, each of the six columns has its own lane.
        const PORTS: usize = 6;
        // The smaller star passes without refinement. At DC, open one
        // capacitive link so the first column in the batch stays exact.
        for (n, k, expected) in [(4096, 1., 0), (16384, 0., 5)] {
            let mut g = Matrix::new(PORTS + n);
            let mut c = Matrix::new(g.dim());
            let last = g.dim() - 1;
            for i in PORTS + 1..=last {
                if k == 0. && i == last {
                    branch(&mut c, PORTS, i, 1.);
                } else {
                    branch(&mut g, PORTS, i, 0.1);
                }
            }
            // Keep the DC pivot above the compensated LDL replay threshold
            // so its accumulated roundoff still forces column refinement.
            g.add(PORTS, PORTS, if k == 0. { 1e-2 } else { 1e-9 });
            for j in 0..PORTS {
                let i = if k == 0. && j == 0 {
                    last
                } else {
                    PORTS + 7 * j
                };
                branch(&mut g, j, i, 1e-3 * (j + 1) as f64);
            }
            let mut schur = PassiveSchur::new(g, c, PORTS, 8)?;
            let mut build = |workers| -> Result<_> {
                let mut log = RefineLog::default();
                let built = schur.blocks[0].build(k, workers, &mut log, &mut Vec::new())?;
                assert!(matches!(built.numeric.factor, InteriorFactor::Spd(_)));
                assert_eq!(log.attempts, expected);
                assert_eq!((log.recovered, log.rejected), (log.attempts, None));
                let bits = |(i, j, v): (usize, usize, f64)| (i, j, v.to_bits());
                Ok(built.corrections.into_iter().map(bits).collect::<Vec<_>>())
            };
            let serial = build(1)?;
            for workers in [4, 8, 20] {
                assert_eq!(serial, build(workers)?);
            }
            schur.prepare_for_k(k)?;
            assert_eq!(
                schur.refinement_stats(),
                InteriorRefineStats {
                    interior_refine_attempts_build: expected,
                    interior_refine_recovered_build: expected,
                    ..Default::default()
                }
            );
            assert_eq!(schur.stats().interior_refine_attempts, expected);
            assert_eq!(schur.stats().interior_refine_recovered, expected);
        }
        Ok(())
    }

    // Scale the packed factor in place of an inaccurate factorization.
    fn detune(system: &mut System, plans: &[Block], factor: f64) {
        for (block, plan) in system.blocks.iter_mut().zip(plans) {
            for v in &mut block.values[plan.ib_slots.end..] {
                *v *= factor;
            }
        }
    }

    #[test]
    fn partition_refinement_reuses_scratch_and_preserves_every_bit() -> Result<()> {
        const N: usize = 128;
        const BLOCKS: usize = 20;
        let (g, c) = partition(N, BLOCKS);
        let history = vec![0.5; N * BLOCKS];
        let xb = [0.25, -0.5, 1., 1.8];
        let mut reference = None;
        for workers in [1, 4, 8, 20] {
            let mut schur = PassiveSchur::new(g.clone(), c.clone(), M, workers)?;
            schur.prepare_for_k(1.)?;
            assert_eq!(schur.partitions.len(), workers);
            assert!(schur.partitions.iter().all(|p| p.log.scratch.is_empty()));
            detune(&mut schur.cache[0].1, &schur.blocks, 1. + 1e-9);
            let mut buffers = Vec::new();
            for pass in 1..=2 {
                let x = schur.expand_passive_endpoint(1., &xb, &history)?;
                let bits: Vec<_> = x.iter().map(|v| v.to_bits()).collect();
                assert_eq!(&bits, reference.get_or_insert_with(|| bits.clone()));
                let stats = schur.stats();
                assert_eq!(stats.interior_refine_attempts, pass * BLOCKS as u64);
                assert_eq!(
                    stats.interior_refine_recovered,
                    stats.interior_refine_attempts
                );
                assert_eq!(schur.rejected, None);
                for (i, part) in schur.partitions.iter_mut().enumerate() {
                    let scratch = &mut part.log.scratch;
                    assert_eq!(scratch.len(), 3 * N);
                    if pass == 1 {
                        buffers.push(scratch.as_ptr());
                        scratch.fill(f64::NAN);
                    } else {
                        assert_eq!(buffers[i], scratch.as_ptr());
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn a_bad_correction_solve_records_the_compensated_error() {
        let mut a = Matrix::new(1);
        a.add(0, 0, 1.);
        let ii = [2.];
        let b = [2.];
        let mut x = [1. + 1e-6];
        let eta = a.compensated_residual_values(&ii, &x, &b, &mut [0.]);
        assert!(eta > RESIDUAL_TAU);
        assert!(a.backward_error_exceeds(&ii, &x, &b, RESIDUAL_TAU));
        let mut log = RefineLog::default();
        let failed = certify_interior(&a, &ii, &mut x, &b, &mut log, |_, _| {
            Err(error("failed correction solve"))
        });
        assert!(failed.is_err());
        assert_eq!((log.attempts, log.recovered), (1, 0));
        assert_eq!(log.rejected, Some((eta, eta)));
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut log = RefineLog::default();
            let result = certify_interior(&a, &ii, &mut [bad], &b, &mut log, |_, _| unreachable!());
            assert!(result.is_err());
            assert_eq!(log.rejected, Some((f64::INFINITY, f64::INFINITY)));
        }
    }

    #[test]
    fn refinement_covers_both_factors_and_directions_and_stops_when_bounded() -> Result<()> {
        const N: usize = 12;
        for asymmetric in [false, true] {
            let (mut g, mut c) = rc(N);
            let k = 0.375;
            if asymmetric {
                // One directed edge survives, another cancels only at k.
                // The transposed residual must keep the original union slots.
                g.add(M, M + 3, 0.125);
                g.add(M + 1, M + 5, -k);
                c.add(M + 1, M + 5, 1.);
            }
            let mut schur = PassiveSchur::new(g, c, M, 1)?;
            // The compiled pattern holds a later coefficient. Refinement must
            // read the entries packed for k.
            schur.prepare_for_k(k)?;
            schur.prepare_for_k(7.)?;
            schur.prepare_for_k(k)?;
            assert_eq!(
                matches!(schur.cache[1].1.blocks[0].factor, InteriorFactor::Spd(_)),
                !asymmetric
            );
            let b: Vec<_> = (0..N).map(|i| (i % 5) as f64 - 1.7).collect();
            let run = |schur: &mut PassiveSchur, transpose| {
                let before = schur.stats();
                let input = if transpose {
                    InteriorRhs::Transpose(Some(&b))
                } else {
                    InteriorRhs::Reduce(&b)
                };
                let ok = schur.solve(input, None).is_ok();
                let after = schur.stats();
                let attempts = after.interior_refine_attempts - before.interior_refine_attempts;
                let recovered = after.interior_refine_recovered - before.interior_refine_recovered;
                (ok, attempts, recovered, schur.x.clone())
            };
            let exact = [false, true].map(|transpose| run(&mut schur, transpose));
            for (ok, attempts, ..) in &exact {
                assert_eq!((*ok, *attempts), (true, 0));
            }
            let clean = schur.cache[1].1.blocks[0].values.clone();
            for factor in [1. + 1e-9, 1.5] {
                schur.cache[1].1.blocks[0].values.copy_from_slice(&clean);
                detune(&mut schur.cache[1].1, &schur.blocks, factor);
                for (transpose, (.., expected)) in [false, true].into_iter().zip(&exact) {
                    let (ok, attempts, recovered, x) = run(&mut schur, transpose);
                    assert_eq!(attempts, 1);
                    if factor < 1.1 {
                        assert_eq!((ok, recovered, schur.rejected), (true, 1, None));
                        for (&a, &b) in x.iter().zip(expected) {
                            close(a, b);
                        }
                    } else {
                        // Two steps cannot repair this factor.
                        assert_eq!((ok, recovered), (false, 0));
                        let (before, after) = schur.rejected.unwrap();
                        assert!(before >= after && after > RESIDUAL_TAU);
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn trial_that_only_passes_the_plain_sum_keeps_the_compensated_rejection() {
        let mut a = Matrix::new(3);
        for j in 0..3 {
            a.add(0, j, 1.);
        }
        a.freeze();
        // The middle term rounds away in the dot product. The missing
        // quarter epsilon puts the compensated error just over the limit.
        let ii = [1., -f64::EPSILON / 4., -1.];
        let b = [2. * RESIDUAL_TAU, 0., 0.];
        let mut x = [0., 1., 1.];
        let trial = [1.; 3];
        let mut r = [0.; 3];
        let before = a.compensated_residual_values(&ii, &x, &b, &mut r);
        let after = a.compensated_residual_values(&ii, &trial, &b, &mut r);
        assert!(before > after && after > RESIDUAL_TAU);
        assert!(!a.backward_error_exceeds(&ii, &trial, &b, RESIDUAL_TAU));
        let mut log = RefineLog::default();
        let mut calls = 0;
        let result = refine_interior(&a, &ii, &mut x, &b, &mut log, |rhs, d| {
            d.fill(0.);
            if calls == 0 {
                d[0] = 1.;
            } else {
                assert_eq!(rhs, r);
            }
            calls += 1;
            Ok(())
        });
        assert!(result.is_err());
        assert_eq!((calls, x), (2, trial));
        assert_eq!((log.attempts, log.recovered), (1, 0));
        assert_eq!(log.rejected, Some((before, after)));
    }

    #[test]
    fn refinement_keeps_passing_bits_and_rejects_useless_corrections() {
        let mut a = Matrix::new(3);
        for i in 0..3 {
            a.add(i, i, 2.);
        }
        a.freeze();
        let ii = [2.; 3];
        let b = [2., 4., 6.];
        let mut log = RefineLog::default();
        let mut x = [1., 2., 3.];
        let unused = |_: &[f64], _: &mut [f64]| -> Result<()> { unreachable!() };
        assert!(certify_interior(&a, &ii, &mut x, &b, &mut log, unused).is_ok());
        assert_eq!((x, &log), ([1., 2., 3.], &RefineLog::default()));

        // A slightly inaccurate inverse needs both corrections. The second
        // RHS must be the compensated residual of the first trial.
        let mut trial = [1., 2., 2.];
        let mut rhs = Vec::new();
        let mut two_steps = RefineLog::default();
        let inverse = 0.5 - 2_f64.powi(-24);
        certify_interior(&a, &ii, &mut trial, &b, &mut two_steps, |r, d| {
            rhs.push(r[2]);
            for (dst, &value) in d.iter_mut().zip(r) {
                *dst = value * inverse;
            }
            Ok(())
        })
        .unwrap();
        assert_eq!(rhs, [2., 2_f64.powi(-22)]);
        assert_eq!((two_steps.attempts, two_steps.recovered), (1, 1));

        // A correction that makes no progress stops after one step.
        for bad in [0., -1., f64::NAN, f64::INFINITY] {
            let mut log = RefineLog::default();
            let mut calls = 0;
            let mut x = [1., 2., 2.];
            let result = certify_interior(&a, &ii, &mut x, &b, &mut log, |_, d| {
                calls += 1;
                d.fill(bad);
                Ok(())
            });
            assert!(result.is_err());
            assert_eq!((calls, x), (1, [1., 2., 2.]));
            let (before, after) = log.rejected.unwrap();
            assert_eq!((log.attempts, log.recovered, before), (1, 0, after));
        }
        let mut x = [f64::NAN; 3];
        assert!(certify_interior(&a, &ii, &mut x, &b, &mut log, unused).is_err());
        assert_eq!((log.attempts, log.recovered), (1, 0));
    }

    #[test]
    fn latch_diagnostic_reports_the_rejected_interior_solve() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let nodes: Vec<_> = (0..6).map(|i| b.node(&format!("n{i}"))).collect();
        b.current(GROUND, nodes[0], crate::Source::Dc(1e-3));
        b.capacitor(nodes[0], GROUND, 1.);
        for pair in nodes.windows(2) {
            b.resistor(pair[0], pair[1], 1.);
            b.capacitor(pair[1], GROUND, 1.);
        }
        let mut c = b.build()?;
        c.reduced_newton = true;
        let zero = [0.; 6];
        let history = [0.1, 0.2, 0.3, 0.1, 0.2, 0.3];
        for failures in 1..=2 {
            c.workspace.lock().unwrap().drop_reduced();
            assert!(c.reduced_stage(0., &zero, 2., &history)?.is_some());
            // Success clears the streak. Restore the one built up so far.
            c.set_reduced_failures(failures - 1);
            {
                let mut w = c.workspace.lock().unwrap();
                assert_eq!(w.reduced_recovery.first_latch, None);
                let passive = &mut w
                    .reduced
                    .as_mut()
                    .unwrap()
                    .assembler
                    .as_mut()
                    .unwrap()
                    .passive;
                detune(&mut passive.cache[0].1, &passive.blocks, 1.5);
            }
            assert!(c.reduced_stage(0., &zero, 2., &history)?.is_none());
            assert_eq!(c.reduced_failures(), failures);
        }
        let w = c.workspace.lock().unwrap();
        assert_eq!(w.reduced_ineligible, Some("reduced_fallback_latched"));
        let latch = w.reduced_recovery.first_latch.unwrap();
        assert_eq!((latch.cause, latch.k), ("expand_assemble", 2.));
        let (before, after) = latch.eta.unwrap();
        assert!(before >= after && after > RESIDUAL_TAU);
        assert_eq!(
            w.reduced_recovery.latch_line().unwrap(),
            format!("profile reduced_fallback_latched cause=expand_assemble k=2e0 eta_before={before:e} eta_after={after:e}")
        );
        Ok(())
    }
}
