//! Left-looking numeric LU on matched BTF diagonal blocks. For a fixed
//! pivot order a column reads exactly the earlier lower factors named by its
//! upper pattern. The level sets of this elimination DAG include independent
//! tree branches, even when the input has a single irreducible block.
use super::{
    check_offsets, inverse, ordering, CscPattern, GpLu, LuStats, RefactorStatus, SparseLuBackend,
    NONE,
};
use crate::{
    error,
    linear::{parallel_batches, workers_for},
    Result,
};
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::sync::{Arc, OnceLock};

use super::compact::{Compact, CompactPattern, U16_SLOTS};
use super::ordering::SymbolicCostModel;
use super::panel::{Column, FlatSolvePlan, Panel, PanelPattern, Scatter, SolveRow, WIDTH};
use super::solve_plan::{serial, SPARSE_MIN};
use super::LuPlanMetadata;

// A caller can alternate ordinary and jump projections, or two different
// matchings of the same stamp. Bound retention and keep lookup off the
// worker threads and the numeric refactor path.
thread_local! {
    // Keep the two Schur levels independent of ordinary (possibly
    // numerically matched) schedules. A rebuilt deck can reuse both.
    static REDUCED_PLANS: std::cell::RefCell<Vec<Arc<Symbolic>>> = const { std::cell::RefCell::new(Vec::new()) };
    #[cfg(test)]
    static PLAN_HITS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    static PLANS: std::cell::RefCell<Vec<Arc<Symbolic>>> = const { std::cell::RefCell::new(Vec::new()) };
}

// A fixed matching determines the elimination DAG, including fill, input
// slots and the order of every update. No values or pivot decisions live here.
pub(crate) struct Symbolic {
    pattern: CscPattern,
    reduced: bool,
    // Exclusive cutoff for both CSC change detection and sparse reloads.
    partial_limit: usize,
    pub(super) perm: Vec<usize>,
    pub(super) row_perm: Vec<usize>,
    position: Vec<(usize, usize)>,
    successors: Vec<Vec<usize>>,
    solve_plan: super::solve_plan::SolvePlan,
    branches: Option<Branches>,
    level_work: Vec<usize>,
    pub(super) flat: Option<FlatSolvePlan>,
    block_ends: Vec<usize>,
    pub(super) off_block: Vec<Vec<(usize, usize)>>,
    col_order: Vec<usize>,
    pub(super) off_count: usize,
    static_sizes: (usize, usize),
    cost: SymbolicCostModel,
    levels: Vec<Vec<Arc<PanelPattern>>>,
    compact: Option<Arc<CompactPattern>>,
    // Widest run of pivots at the end of a BTF block whose lower factor is
    // completely dense. Telemetry only.
    root: std::ops::Range<usize>,
    root_flops_pct: f64,
    leaf: usize,
    // Only build the fallback ordering if a numeric pivot requires it.
    gp: OnceLock<Arc<super::GpSymbolic>>,
    // Original CSC slots of GP's structural diagonal, indexed by input column.
    gp_diagonal: OnceLock<Vec<usize>>,
    packed: OnceLock<Arc<PackedPlan>>,
}

// Owned by one SparseFactor, never by a symbolic plan or by a trial bank.
// Only record_stage commits a baseline. Coverage is granted for the duration
// of one immutable assembled CSC borrow, including passive and builtin slots.
#[derive(Default)]
pub(crate) struct JacobianChanges {
    symbolic: Option<Arc<Symbolic>>,
    generation: Option<u64>,
    k_bits: Option<u64>,
    complete: bool,
    columns: Vec<usize>,
}

impl JacobianChanges {
    pub(crate) fn commit(&mut self, lu: &HelixLu, k: f64) {
        self.symbolic = Some(Arc::clone(&lu.symbolic));
        self.generation = lu.factor_gen();
        self.k_bits = Some(k.to_bits());
        self.complete = false;
    }

    pub(crate) fn invalidate(&mut self) {
        self.k_bits = None;
        self.generation = None;
        self.complete = false;
    }

    pub(crate) fn same_k(&self, k: f64) -> bool {
        self.k_bits == Some(k.to_bits())
    }

    fn matches(&self, lu: &HelixLu, k: f64, iter: usize) -> bool {
        !lu.force_factor(iter)
            && self.same_k(k)
            && self.generation.is_some()
            && self.generation == lu.factor_gen()
            && self
                .symbolic
                .as_ref()
                .is_some_and(|s| Arc::ptr_eq(s, &lu.symbolic))
    }
}

// One bit per pivot and one summary bit per nonempty word. The initial
// CSC changes can arrive in any order. Taking the lowest set bit at each
// level visits pivots in ascending order as later successors are marked.
struct DirtyColumns {
    words: Vec<u64>,
    groups: Vec<u64>,
    first: usize,
    end: usize,
}

impl DirtyColumns {
    fn new(n: usize) -> Self {
        Self {
            words: vec![0; n.div_ceil(64)],
            groups: vec![0; n.div_ceil(4096)],
            first: usize::MAX,
            end: 0,
        }
    }

    fn clear(&mut self) {
        // A successful pass drains both levels. Only an early exit, e.g.
        // a rejected pivot, can leave marks for the next static attempt.
        if self.first < self.end {
            self.words.fill(0);
            self.groups.fill(0);
        }
        self.first = usize::MAX;
        self.end = 0;
    }

    fn mark(&mut self, k: usize) {
        let word = k / 64;
        let bits = &mut self.words[word];
        if *bits == 0 {
            let group = word / 64;
            self.groups[group] |= 1 << (word % 64);
            self.first = self.first.min(group);
            self.end = self.end.max(group + 1);
        }
        *bits |= 1 << (k % 64);
    }

    fn contains(&self, k: usize) -> bool {
        self.words[k / 64] & (1 << (k % 64)) != 0
    }

    fn pop(&mut self) -> Option<usize> {
        while self.first < self.end {
            let mask = &mut self.groups[self.first];
            if *mask == 0 {
                self.first += 1;
                continue;
            }
            let word = self.first * 64 + mask.trailing_zeros() as usize;
            let bits = &mut self.words[word];
            let k = word * 64 + bits.trailing_zeros() as usize;
            *bits &= *bits - 1;
            if *bits == 0 {
                *mask &= *mask - 1;
            }
            return Some(k);
        }
        None
    }
}

/// Stage only contiguous narrow levels with work on completed predecessors.
/// Each lane owns one panel. Publication still follows the ordinary pivot order.
struct Narrow<'a> {
    position: &'a [(usize, usize)],
    input: &'a [f64],
    workers: usize,
    batch_len: usize,
}

impl Narrow<'_> {
    fn stage(
        &self,
        levels: &[Vec<Panel>],
        first: usize,
        sparse: Option<(&DirtyColumns, usize)>,
        changed: Option<&[bool]>,
        batch: &mut Vec<Scatter>,
    ) -> Result<std::ops::Range<usize>> {
        let (prev, next) = levels.split_at(first);
        let mut run_len = 0;
        let mut flops = 0usize;
        for level in next.iter().take(self.batch_len) {
            let [panel] = level.as_slice() else { break };
            if let Some((dirty, start)) = sparse {
                // The first pivot was just popped. A clean gap must be
                // revisited after propagation from the preceding commits.
                let k = start + run_len;
                if panel.pattern.len() != 1
                    || self.position.get(k) != Some(&(first + run_len, 0))
                    || (run_len != 0 && !dirty.contains(k))
                {
                    break;
                }
            }
            let work = panel.pattern.staging_flops(prev, self.position, changed);
            if work == 0 {
                break;
            }
            flops = flops.saturating_add(work);
            run_len += 1;
        }
        // Charge at least 4096 multiply/subtract pairs per active worker.
        let lanes = workers_for(self.workers.min(run_len), flops, 8192);
        if lanes <= 1 {
            return Ok(0..0);
        }
        // Retain scratch across shorter runs, bounded by the worker budget.
        batch.resize_with(batch.len().clamp(run_len, self.batch_len), Scatter::default);
        let jobs = batch[..run_len].iter_mut().zip(&next[..run_len]);
        crate::linear::parallel_jobs(jobs, lanes, |(work, level)| {
            work.prepare(&level[0], prev, self.position, self.input, changed);
            Ok(())
        })?;
        Ok(0..run_len)
    }
}

pub struct HelixLu {
    pub(super) symbolic: Arc<Symbolic>,
    selection: ordering::OrderingSelection,
    fill_limit: usize,
    pub(super) row_scale: Vec<f64>,
    pub(super) col_scale: Vec<f64>,
    pub(super) levels: Vec<Vec<Panel>>,
    dirty: DirtyColumns,
    // Keep serial updates independent of partially evaluated columns.
    scatter: Scatter,
    batch: Vec<Scatter>,
    compact: Option<Box<Compact>>,
    // Only segmented BTF levels need this buffer. Public solves can share
    // a read-only factor, so protect it independently of the symbolic plan.
    pub(super) segment_sums: std::sync::Mutex<Vec<f64>>,
    pub(super) input: Vec<f64>,
    scale: Vec<f64>,
    pub(super) unit_scaling: bool,
    retry_reduced: bool,
    // A rematched compact Schur factor needs the original bits too.
    // Equality after scaling cannot certify a stage or a dirty list.
    raw_input: Option<Vec<f64>>,
    same_static_input: bool,
    // Shared solves can request the diagnostic concurrently. This cell
    // belongs to the numeric factor, never the shared symbolic schedule.
    factor_gen: u64,
    inverse_norm: OnceLock<f64>,
    // Linear refreshes share candidate column scales with weighted matching.
    matching: Option<Box<ordering::MatchingScratch>>,
    // Every matched row was certified by match_column_maxima. Only then
    // are the column scales independent of changes to other columns.
    column_maxima: bool,
    bad_input: std::sync::atomic::AtomicBool,
    ratios: Vec<f64>,
    pivoted: Option<(GpLu, Vec<usize>)>,
    pivoted_cost: SymbolicCostModel,
    dc_pivots: Option<Vec<usize>>,
    weak_blocks: Vec<usize>,
    // The static storage is released during GP solves. Remember which
    // representation to rebuild, including exceptional combined scales.
    static_compact: bool,
    scaled_input_changed: Vec<bool>,
    workers: usize,
    valid: bool,
    fallback: bool,
    // Pivot order, not the original CSC column or the count of dirty columns.
    last_failed_col: Option<usize>,
    // Keep a small, private history across successful static DC retries.
    // These are candidates for a proof on the new stamp, never a blacklist.
    dc_rejections: [usize; 8],
    stats: LuStats,
    // Successful static updates by number of recomputed root columns,
    // since the last take_root_hist.
    root_m_hist: [u64; 4],
}

/// Storage class of the current numeric factor.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum LuKind {
    Compact,
    Panel,
    /// Pivoted Gilbert-Peierls fallback.
    Gp,
}

impl LuKind {
    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::Compact => "compact",
            Self::Panel => "panel",
            Self::Gp => "gp",
        }
    }
}

/// Size of the factor and of the dense root that ends its elimination.
/// The root belongs to the static schedule, so a pivoted factor reports zero.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct FactorShape {
    pub(crate) kind: LuKind,
    pub(crate) cost: SymbolicCostModel,
    pub(crate) factor_nnz: usize,
    pub(crate) root_width: usize,
    /// Share of the exact update operations (one multiply and one subtract
    /// per product) that write root columns. Zero without any updates.
    pub(crate) root_flops_pct: f64,
}

/// Bucket of a recomputed root width: 0, 1..8, 8..64, and 64 or more.
fn root_bucket(m: usize) -> usize {
    match m {
        0 => 0,
        1..8 => 1,
        8..64 => 2,
        _ => 3,
    }
}

// A prefix of the largest diagonal block is a forest of complete, independent
// subtrees. Store each group's panels in consecutive levels so a single
// exclusive slice covers its whole elimination, including deep narrow levels.
struct Branches {
    levels: Vec<usize>,
    local_position: Vec<(usize, usize)>,
}

impl Branches {
    fn partition(
        a: &CscPattern,
        perm: &[usize],
        row_order: &[usize],
        ends: &[usize],
        position: &mut [(usize, usize)],
    ) -> Option<(Self, super::solve_plan::Subtrees)> {
        let (first, end) = std::iter::once(0)
            .chain(ends.iter().copied())
            .zip(ends.iter().copied())
            .max_by_key(|&(lo, hi)| hi - lo)?;
        let n = end - first;
        if n < 4096 {
            return None;
        }
        // Elimination tree of the symmetrized matched block. Including both
        // triangles certifies independence for L and U even on asymmetric
        // stamps. Every fill edge also joins a descendant to an ancestor.
        let mut earlier = vec![Vec::new(); n];
        for (j, &col) in perm[first..end].iter().enumerate() {
            for s in a.column(col) {
                let row = row_order[a.row_idx[s]];
                if row >= first && row < end {
                    let i = row - first;
                    if i != j {
                        earlier[i.max(j)].push(i.min(j));
                    }
                }
            }
        }
        // Link each previously separate component to its next pivot.
        // Stop before a large component would serialize the other branches.
        let grain = (n / 16).max(128);
        let mut ancestor = vec![NONE; n];
        let mut parent = vec![NONE; n];
        let mut size = vec![1; n];
        let mut height = vec![0; n];
        let mut cut = n;
        for (k, neighbors) in earlier.iter().enumerate() {
            for &i in neighbors {
                let mut p = i;
                while p < k {
                    let next = std::mem::replace(&mut ancestor[p], k);
                    if next == NONE {
                        parent[p] = k;
                        size[k] += size[p];
                        height[k] = height[k].max(height[p] + 1);
                    }
                    p = next;
                }
            }
            if size[k] > grain {
                cut = k;
                break;
            }
        }
        if cut < n / 3 {
            return None;
        }
        // Pack small roots together. Reverse traversal assigns every child
        // its parent's group. Within a group retain ascending pivot order.
        let mut group = vec![0; cut];
        let mut groups = Vec::new();
        let mut count = grain;
        for k in (0..cut).rev() {
            if parent[k] >= cut {
                if count >= grain {
                    groups.push(Vec::new());
                    count = 0;
                }
                count += size[k];
                group[k] = groups.len() - 1;
            } else {
                group[k] = group[parent[k]];
            }
        }
        for (k, &id) in group.iter().enumerate() {
            groups[id].push(first + k);
        }
        let mut levels = Vec::with_capacity(groups.len());
        let mut local_position = vec![(0, 0); a.n];
        let mut start = 0;
        for cols in &groups {
            let mut depth = 0;
            for &k in cols {
                let h = height[k - first];
                depth = depth.max(h + 1);
                position[k].0 = start + h;
                local_position[k].0 = h;
            }
            levels.push(depth);
            start += depth;
        }
        // Other blocks and the shared suffix use ordinary elimination
        // levels after the forest, with global predecessor coordinates.
        position[..first].fill((start, 0));
        position[first + cut..].fill((start, 0));
        Some((
            Self {
                levels,
                local_position,
            },
            super::solve_plan::Subtrees::new(first, groups),
        ))
    }
}

// Shared across all blocks of a symbolic factor. Four million u16 offsets
// hold 8 MB of data, excluding spare Vec capacity.
const MAX_SCATTER_CACHE_ENTRIES: usize = 4_000_000;
const OFFSETS_PER_BUDGET_SLOT: usize = 16;

// Conservative simultaneous storage estimate on 64-bit hosts. Reserve space
// for permutations, panels, solve schedules and scratch per column, plus CSC,
// scatter maps, scales and input copies per structural slot. Each additional
// factor slot budgets 32 bytes for the shared offset cache plus row/source
// indices, successor and triangular schedules, numeric values and pivoted
// fallback storage. Count the diagonal once, as in static_sizes and GpLu.
pub(crate) const LU_BYTES: u64 = 16 << 30;
pub(crate) fn storage_slots(bytes: u64, n: usize, nnz: usize) -> usize {
    let fixed = (n as u64)
        .saturating_mul(1024)
        .saturating_add((nnz as u64).saturating_mul(128));
    (bytes.saturating_sub(fixed) / 128) as usize
}

fn hard_limit(a: &CscPattern) -> usize {
    storage_slots(LU_BYTES, a.n, a.row_idx.len())
}

impl Symbolic {
    fn matches_rows(&self, matched: &[usize]) -> bool {
        self.perm
            .iter()
            .zip(&self.row_perm)
            .all(|(&j, &i)| matched[j] == i)
    }

    fn new_panels(&self) -> Vec<Vec<Panel>> {
        self.levels
            .iter()
            .map(|level| level.iter().map(Panel::new).collect())
            .collect()
    }

    fn matches_pattern(&self, a: &CscPattern) -> bool {
        self.pattern.n == a.n
            && self.pattern.col_ptr == a.col_ptr
            && self.pattern.row_idx == a.row_idx
    }

    fn cached(a: &CscPattern, matched: &[usize], limit: usize) -> Result<Arc<Self>> {
        PLANS.with_borrow_mut(|plans| {
            // Compare the entire ordered CSC representation. Even a row
            // reorder within one column changes the source slot mapping.
            if let Some(i) = plans
                .iter()
                .position(|p| p.matches_pattern(a) && p.matches_rows(matched))
            {
                plans.swap(0, i);
                let (l, u) = plans[0].static_sizes;
                if l + u - a.n > limit {
                    return Err(error("sparse LU fill exceeds storage budget"));
                }
                #[cfg(test)]
                PLAN_HITS.set(PLAN_HITS.get() + 1);
                return Ok(Arc::clone(&plans[0]));
            }
            plans.truncate(1);
            let plan = Arc::new(Self::build_limited(a, matched, limit)?);
            plans.insert(0, Arc::clone(&plan));
            Ok(plan)
        })
    }

    fn build_reduced(a: &CscPattern, matched: &[usize]) -> Result<Arc<Self>> {
        let mut plan = Self::build_limited(a, matched, hard_limit(a))?;
        plan.reduced = true;
        // Only serial compact factors benefit from a wider dirty set.
        // Leave broad panel updates to the parallel refactor.
        if plan.compact.is_some() {
            plan.partial_limit = a.n / 2;
        }
        Ok(Arc::new(plan))
    }

    #[cfg(test)]
    fn build(a: &CscPattern, matched: &[usize]) -> Self {
        Self::build_limited(a, matched, usize::MAX).expect("unlimited symbolic fill")
    }

    fn build_limited(a: &CscPattern, matched: &[usize], limit: usize) -> Result<Self> {
        Self::build_ordered(a, matched, limit, ordering::btf_amd(a, matched))
    }

    fn build_ordered(
        a: &CscPattern,
        matched: &[usize],
        limit: usize,
        order: (Vec<usize>, Vec<usize>),
    ) -> Result<Self> {
        // Small startup factors use the serial solve and usually the
        // compact numeric schedule. Keep the ordinary scatter there.
        Self::build_panels(a, matched, limit, order, a.n >= SPARSE_MIN)
    }

    fn build_panels(
        a: &CscPattern,
        matched: &[usize],
        limit: usize,
        (perm, block_ends): (Vec<usize>, Vec<usize>),
        runs: bool,
    ) -> Result<Self> {
        let n = a.n;
        let row_perm: Vec<_> = perm.iter().map(|&j| matched[j]).collect();
        let row_order = inverse(&row_perm);
        let mut position = vec![(0, 0); n];
        let (mut branches, tree) =
            Branches::partition(a, &perm, &row_order, &block_ends, &mut position).unzip();
        let trunk = branches.as_ref().map_or(0, |b| b.levels.iter().sum());
        let mut levels: Vec<Vec<PanelPattern>> = (0..trunk).map(|_| Vec::new()).collect();
        let mut level_work = vec![0; trunk];
        let mut off_block = vec![Vec::new(); n];
        let mut successors = vec![Vec::new(); n];
        let mut queue = BinaryHeap::new();
        let mut rows = Vec::new();
        let zero_slot = a.row_idx.len();
        let mut sources = vec![zero_slot; n];
        let mut local_slot = vec![0u16; n];
        let mut products = Vec::new();
        let cache_limit =
            MAX_SCATTER_CACHE_ENTRIES.min(limit.saturating_mul(OFFSETS_PER_BUDGET_SLOT));
        let mut total_cached = 0usize;
        let mut panels = 0usize;
        let mut seen = vec![NONE; n];
        let mut reach_end = vec![0; n];
        let mut sizes = (n, n);
        let mut first = 0;
        for &end in &block_ends {
            for k in first..end {
                rows.clear();
                for s in a.column(perm[k]) {
                    let i = row_order[a.row_idx[s]];
                    if i < first {
                        off_block[k].push((i, s));
                    } else {
                        debug_assert!(i < end);
                        rows.push(i);
                        sources[i] = s;
                        seen[i] = k;
                        if i < k {
                            queue.push(Reverse(i));
                        }
                    }
                }
                let mut level = position[k].0;
                while let Some(Reverse(p)) = queue.pop() {
                    successors[p].push(k);
                    let (l, j) = position[p];
                    level = level.max(l + 1);
                    let pred = levels[l][j / WIDTH].column(j % WIDTH);
                    let start = pred.diagonal + 1;
                    for (offset, &i) in pred.rows[start..reach_end[p]].iter().enumerate() {
                        // We have U(p,k). If L(k,p) also exists, this scan
                        // puts the entire tail below k into L(:,k). Future
                        // visits can stop at k and reach the tail through k.
                        if i == k {
                            reach_end[p] = start + offset + 1;
                        }
                        if seen[i] != k {
                            rows.push(i);
                            sources[i] = zero_slot;
                            seen[i] = k;
                            if i < k {
                                queue.push(Reverse(i));
                            }
                        }
                    }
                }
                reach_end[k] = rows.len();
                rows.sort_unstable();
                let diagonal = rows.binary_search(&k).unwrap();
                // Every predecessor's lower pattern is a subset of this
                // column by construction. Index only the touched rows.
                // Local offsets fit even when the whole factor exceeds 64K.
                products.clear();
                let mut scatter_work = 0;
                let column_limit = rows
                    .len()
                    .saturating_mul(256)
                    .min(cache_limit.saturating_sub(total_cached));
                let mut cache_offsets = column_limit != 0 && rows.len() <= u16::MAX as usize + 1;
                // Pack longer U columns by supernode. Oversized hubs
                // use the row map, reserving cache space for later columns.
                let use_runs = runs && diagonal >= 16;
                if cache_offsets
                    && diagonal != 0
                    && (!use_runs || rows.len() <= PanelPattern::RUN_ROWS)
                {
                    for (slot, &row) in rows.iter().enumerate() {
                        local_slot[row] = slot as u16;
                    }
                }
                if cache_offsets && !use_runs {
                    for &u in &rows[..diagonal] {
                        let (l, p) = position[u];
                        let panel = &levels[l][p / WIDTH];
                        let pred = panel.column(p % WIDTH);
                        let start = panel.lower_start(p % WIDTH);
                        let lower = &pred.rows[pred.diagonal + 1..];
                        // Relative levels work for both the local subtree
                        // sweep and a sparse update using global levels.
                        let address = [level - l, p / WIDTH, start, lower.len()];
                        if products.len() + address.len() + lower.len() > column_limit
                            || address.iter().any(|&v| v > u16::MAX as usize)
                        {
                            cache_offsets = false;
                            break;
                        }
                        scatter_work += lower.len();
                        products.extend(address.map(|v| v as u16));
                        products.extend(lower.iter().map(|&i| local_slot[i]));
                    }
                    if cache_offsets {
                        total_cached += products.len();
                    }
                }
                sizes.0 += rows.len() - diagonal - 1;
                sizes.1 += diagonal;
                // Check before publishing this column. The rest of the
                // pattern can be dense even when the input is sparse.
                if sizes.0 + sizes.1 - n > limit {
                    return Err(error("sparse LU fill exceeds storage budget"));
                }
                if level == levels.len() {
                    levels.push(Vec::new());
                    level_work.push(0);
                }
                let chain = if k > first {
                    let (l, p) = position[k - 1];
                    levels[l][p / WIDTH].extend_chain(p % WIDTH, &rows[diagonal..])
                } else {
                    1
                };
                let (previous, current) = levels.split_at_mut(level);
                let group = &mut current[0];
                if group.last().is_none_or(|p| p.len() == WIDTH) {
                    group.push(PanelPattern::default());
                    panels += 1;
                }
                position[k] = (
                    level,
                    (group.len() - 1) * WIDTH + group.last().unwrap().len(),
                );
                let panel = group.last_mut().unwrap();
                panel.push(
                    &rows,
                    diagonal,
                    perm[k],
                    &sources,
                    zero_slot,
                    (cache_offsets && !use_runs).then_some(products.as_slice()),
                    chain,
                );
                if cache_offsets && use_runs {
                    if let Some((entries, work)) =
                        panel.cache_runs(previous, &position, &local_slot, column_limit)
                    {
                        total_cached += entries;
                        scatter_work = work;
                    }
                }
                level_work[level] += rows.len() + scatter_work;
            }
            first = end;
        }
        PanelPattern::verify_supernode_chains(&mut levels, &position);
        let leaf = panels.max(1).next_power_of_two();
        for (i, p) in levels.iter_mut().flatten().enumerate() {
            p.tree_index = leaf + i;
        }
        if let Some(b) = &mut branches {
            for (local, global) in b.local_position.iter_mut().zip(&position) {
                local.1 = global.1;
            }
        }
        let solve_plan =
            super::solve_plan::SolvePlan::new(&block_ends, &off_block, &perm, tree, |k| {
                let (l, p) = position[k];
                levels[l][p / WIDTH].column(p % WIDTH)
            });
        let mut root = 0..0;
        let mut first = 0;
        for &end in &block_ends {
            let dense = (first..end)
                .rev()
                .take_while(|&k| {
                    let (l, p) = position[k];
                    let c = levels[l][p / WIDTH].column(p % WIDTH);
                    c.rows.len() - c.diagonal == end - k
                })
                .count();
            if dense >= root.len() {
                root = end - dense..end;
            }
            first = end;
        }
        let off_count = off_block.iter().map(Vec::len).sum();
        // successors[k] is the strict U row, even when the scatter cache
        // was truncated. The storage budget bounds both counts below 2^27.
        let column = |k: usize| {
            let (l, p) = position[k];
            levels[l][p / WIDTH].column(p % WIDTH)
        };
        let below = |k| {
            let c = column(k);
            (c.rows.len() - c.diagonal - 1) as u64
        };
        let products = successors
            .iter()
            .enumerate()
            .map(|(k, row)| below(k) * row.len() as u64)
            .sum();
        let cost = SymbolicCostModel::new(
            n,
            sizes.0.saturating_sub(n),
            sizes.1.saturating_sub(n) + off_count,
            products,
        );
        // The root share counts only products that write root columns.
        let root_products: u64 = root
            .clone()
            .map(|k| {
                let c = column(k);
                c.rows[..c.diagonal].iter().map(|&p| below(p)).sum::<u64>()
            })
            .sum();
        let root_flops_pct = 100. * root_products as f64 / products.max(1) as f64;
        let fill = sizes.1.checked_sub(n).and_then(|u| sizes.0.checked_add(u));
        // Flatten in pivot order, independent of the panel partition.
        // Off-block entries use CSC slots and never consume a factor slot.
        let compact = fill
            .filter(|&size| {
                if size <= U16_SLOTS {
                    n <= 4096
                } else {
                    n <= 8192
                }
            })
            .and_then(|size| {
                CompactPattern::new(&perm, size, |k| {
                    let (l, p) = position[k];
                    let panel = &levels[l][p / WIDTH];
                    (panel.column(p % WIDTH), panel.sources(p % WIDTH))
                })
            })
            .and_then(|p| {
                if solve_plan.segment_count() == 0 {
                    p.with_dependencies(&successors, &off_block, off_count)
                } else {
                    Some(p)
                }
            })
            .map(Arc::new);

        // Compact factors already have a contiguous solve schedule.
        let flat = fill
            .filter(|_| compact.is_none() && n >= SPARSE_MIN)
            .and_then(|size| {
                FlatSolvePlan::new(
                    &position,
                    &levels,
                    size,
                    &block_ends,
                    solve_plan.subtree_cut(),
                    off_count,
                )
            });

        Ok(Self {
            flat,
            pattern: a.clone(),
            reduced: false,
            partial_limit: n / 4,
            col_order: inverse(&perm),
            perm,
            row_perm,
            position,
            successors,
            solve_plan,
            branches,
            level_work,
            block_ends,
            off_block,
            off_count,
            static_sizes: sizes,
            cost,
            levels: levels
                .into_iter()
                .map(|level| level.into_iter().map(Arc::new).collect())
                .collect(),
            compact,
            root,
            root_flops_pct,
            leaf,
            gp: OnceLock::new(),
            gp_diagonal: OnceLock::new(),
            packed: OnceLock::new(),
        })
    }
}

// Match the row threshold and fixed reduction boundaries in SolvePlan.
const SEGMENT_MIN: usize = 2048;
const SEGMENT_TERMS: usize = 256;

// Read-only triangular solve layout. Keep it separate from Symbolic so a
// changed matching doesn't pin the entire old analysis through the LRU.
pub(crate) struct PackedPlan {
    columns: Box<[PackedColumn]>,
    rows: Box<[usize]>,
    ends: Box<[usize]>,
    // Destination pivot, source pivot, scaled CSC slot, in incoming order.
    incoming: Box<[(usize, usize, usize)]>,
    gp: bool,
}

struct PackedColumn {
    rhs: usize,
    out: usize,
    start: usize,
    diag: usize,
}

impl PackedPlan {
    fn new(lu: &HelixLu) -> Self {
        let n = lu.symbolic.perm.len();
        let mut columns = Vec::with_capacity(n);
        let mut rows = Vec::new();
        let mut incoming = Vec::new();
        let ends = if let Some((gp, _)) = &lu.pivoted {
            for k in 0..n {
                let start = rows.len();
                rows.extend(gp.u.column(k).iter().map(|e| e.0));
                columns.push(PackedColumn {
                    rhs: gp.symbolic.original_row[gp.row_perm[k]],
                    out: gp.symbolic.col_perm[k],
                    start,
                    diag: rows.len(),
                });
                rows.push(k);
                rows.extend(gp.l.column(k).iter().map(|e| gp.inv_row_perm[e.0]));
            }
            vec![n]
        } else {
            let plan = &lu.symbolic;
            for k in 0..n {
                let col = lu.column(k);
                columns.push(PackedColumn {
                    rhs: plan.row_perm[k],
                    out: plan.perm[k],
                    start: rows.len(),
                    diag: rows.len() + col.diagonal,
                });
                rows.extend_from_slice(col.rows);
            }
            for k in (0..n).rev() {
                incoming.extend(plan.off_block[k].iter().map(|&(i, s)| (i, k, s)));
            }
            incoming.sort_by_key(|e| e.0);
            plan.block_ends.clone()
        };
        Self {
            columns: columns.into_boxed_slice(),
            rows: rows.into_boxed_slice(),
            ends: ends.into_boxed_slice(),
            incoming: incoming.into_boxed_slice(),
            gp: lu.fallback,
        }
    }

    pub(crate) fn bytes(&self) -> usize {
        use std::mem::size_of_val;
        size_of_val(self)
            + 2 * size_of::<usize>()
            + size_of_val(&*self.columns)
            + size_of_val(&*self.rows)
            + size_of_val(&*self.ends)
            + size_of_val(&*self.incoming)
    }

    pub(crate) fn solve_transpose(&self, data: &[f64], b: &[f64], x: &mut [f64], work: &mut [f64]) {
        let n = b.len();
        let (values, rest) = data.split_at(self.rows.len());
        let (scales, off) = rest.split_at(if self.gp { 0 } else { 2 * n });
        for (c, v) in self.columns.iter().zip(work.iter_mut()) {
            *v = if self.gp {
                b[c.out]
            } else {
                b[c.out] * scales[n + c.out]
            };
        }
        // Incoming is grouped by destination row in the forward system.
        // Scatter its transpose once that BTF block has finished Lᵀ.
        let mut slot = 0;
        let mut first = 0;
        for &end in &self.ends {
            for k in first..end {
                let c = &self.columns[k];
                let mut v = work[k];
                for s in c.start..c.diag {
                    v -= values[s] * work[self.rows[s]];
                }
                work[k] = v / values[c.diag];
            }
            for k in (first..end).rev() {
                let c = &self.columns[k];
                let limit = self
                    .columns
                    .get(k + 1)
                    .map_or(values.len(), |next| next.start);
                let mut v = work[k];
                for s in c.diag + 1..limit {
                    v -= values[s] * work[self.rows[s]];
                }
                work[k] = v;
                x[c.rhs] = if self.gp { v } else { v * scales[c.rhs] };
            }
            while slot < self.incoming.len() && self.incoming[slot].0 < end {
                let (i, j, _) = self.incoming[slot];
                work[j] -= off[slot] * work[i];
                slot += 1;
            }
            first = end;
        }
    }

    pub(crate) fn solve(&self, data: &[f64], b: &[f64], x: &mut [f64], work: &mut [f64]) {
        let n = b.len();
        let (values, rest) = data.split_at(self.rows.len());
        let (scales, off) = rest.split_at(if self.gp { 0 } else { 2 * n });
        for (c, v) in self.columns.iter().zip(work.iter_mut()) {
            *v = if self.gp {
                b[c.rhs]
            } else {
                b[c.rhs] * scales[c.rhs]
            };
        }

        // Match HELIX serial's descending BTF order. Large fan-in rows
        // use the same fixed segments as SolvePlan::dense, including zeros.
        let mut limit = self.incoming.len();
        for (id, &end) in self.ends.iter().enumerate().rev() {
            let first = if id == 0 { 0 } else { self.ends[id - 1] };
            let start = self.incoming[..limit].partition_point(|e| e.0 < first);
            let mut slot = start;
            for row in self.incoming[start..limit].chunk_by(|a, b| a.0 == b.0) {
                let i = row[0].0;
                if row.len() >= SEGMENT_MIN {
                    for part in row.chunks(SEGMENT_TERMS) {
                        let mut sum = 0.;
                        for &(_, j, _) in part {
                            sum += work[j] * off[slot];
                            slot += 1;
                        }
                        work[i] -= sum;
                    }
                } else {
                    for &(_, j, _) in row {
                        if work[j] != 0. {
                            work[i] -= off[slot] * work[j];
                        }
                        slot += 1;
                    }
                }
            }
            limit = start;
            for k in first..end - 1 {
                let v = work[k];
                if self.gp || v != 0. {
                    for s in self.columns[k].diag + 1..self.columns[k + 1].start {
                        work[self.rows[s]] -= values[s] * v;
                    }
                }
            }
            for k in (first..end).rev() {
                let c = &self.columns[k];
                let v = work[k] / values[c.diag];
                work[k] = v;
                if self.gp || v != 0. {
                    for s in c.start..c.diag {
                        work[self.rows[s]] -= values[s] * v;
                    }
                }
                x[c.out] = if self.gp { v } else { v * scales[n + c.out] };
            }
        }
    }
}

impl HelixLu {
    fn static_packed(&self) -> &Arc<PackedPlan> {
        self.symbolic
            .packed
            .get_or_init(|| Arc::new(PackedPlan::new(self)))
    }

    pub(crate) fn pack(&self, data: &mut Vec<f64>) -> Arc<PackedPlan> {
        assert!(self.valid);
        let n = self.symbolic.perm.len();
        if let Some((gp, _)) = &self.pivoted {
            let plan = Arc::new(PackedPlan::new(self));
            data.reserve(plan.rows.len());
            for k in 0..n {
                data.extend(gp.u.column(k).iter().map(|e| e.1));
                data.push(gp.u_diag[k]);
                data.extend(gp.l.column(k).iter().map(|e| e.1));
            }
            return plan;
        }
        let plan = self.static_packed();
        data.reserve(plan.rows.len() + 2 * n + plan.incoming.len());
        for k in 0..n {
            data.extend_from_slice(self.column(k).values);
        }
        data.extend_from_slice(&self.row_scale);
        data.extend_from_slice(&self.col_scale);
        data.extend(plan.incoming.iter().map(|&(_, _, s)| self.input[s]));
        plan.clone()
    }
}

impl HelixLu {
    /// Analyze and factor the original CSC slots using the numerically matched
    /// ordering. Use [`Self::ordering_selection`] for the symbolic comparison.
    pub fn factor_with_policy(
        a: &CscPattern,
        values: &[f64],
        workers: usize,
        policy: ordering::OrderingPolicy,
    ) -> Result<Self> {
        if workers == 0 {
            return Err(error("empty LU worker set"));
        }
        let (mut lu, selection) = Self::analyze_with_ordering(a, values, workers, policy)?;
        lu.factor(values)?;
        // A rounded pivot can survive elimination on a floating island.
        // Confirm suspect factors before exposing them, even for a zero RHS.
        if lu.rank_warning(a.n)
            || a.weak_reference_warning(values, &mut vec![0.; a.n], &mut vec![0.; a.n])
        {
            let mut live = crate::linear::Matrix::new(a.n);
            for j in 0..a.n {
                for s in a.column(j) {
                    live.add(a.row_idx[s], j, values[s]);
                }
            }
            crate::linear::check_live_rank(&live)?;
        }
        lu.selection = selection;
        Ok(lu)
    }

    /// Initial symbolic choice recorded by [`Self::factor_with_policy`].
    /// Separate analyses leave this at the default and return their own report.
    /// [`Self::stats`] reflects the numeric factors after any pivoted fallback.
    pub fn ordering_selection(&self) -> ordering::OrderingSelection {
        self.selection
    }

    /// Analyze a representative numeric matrix in its original CSC order.
    pub fn analyze(a: &CscPattern, values: &[f64], workers: usize) -> Result<Self> {
        Self::analyze_pattern(a, Some(values), workers)
    }

    pub(crate) fn analyze_pattern(
        a: &CscPattern,
        values: Option<&[f64]>,
        workers: usize,
    ) -> Result<Self> {
        Self::analyze_with(a, values, workers, None)
    }

    pub(crate) fn analyze_with(
        a: &CscPattern,
        values: Option<&[f64]>,
        workers: usize,
        slot: Option<&mut Option<Arc<Symbolic>>>,
    ) -> Result<Self> {
        Self::analyze_limited(a, values, workers, slot, usize::MAX)
    }

    pub(crate) fn analyze_limited(
        a: &CscPattern,
        values: Option<&[f64]>,
        workers: usize,
        slot: Option<&mut Option<Arc<Symbolic>>>,
        limit: usize,
    ) -> Result<Self> {
        check_offsets(a.n, &a.col_ptr, a.row_idx.len())?;
        let limit = limit.min(hard_limit(a));
        if limit < a.n {
            return Err(error("sparse LU exceeds storage budget"));
        }
        let n = a.n;
        if values.is_some_and(|v| v.len() != a.row_idx.len() || !v.iter().all(|x| x.is_finite())) {
            return Err(error("invalid HELIX-LU input values"));
        }
        let mut seen = vec![NONE; n];
        for j in 0..n {
            for &i in &a.row_idx[a.column(j)] {
                if i >= n || seen[i] == j {
                    return Err(error("invalid HELIX-LU row"));
                }
                seen[i] = j;
            }
        }
        let assignment = if let Some(m) = values.and_then(|v| ordering::weighted(a, v)) {
            m
        } else {
            ordering::Assignment {
                rows: a.sorted_matching()?.1,
                row_scale: vec![1.; n],
                col_scale: vec![1.; n],
            }
        };
        let symbolic = if let Some(slot) = slot {
            if !slot
                .as_ref()
                .is_some_and(|plan| plan.matches_pattern(a) && plan.matches_rows(&assignment.rows))
            {
                *slot = Some(Arc::new(Symbolic::build_limited(
                    a,
                    &assignment.rows,
                    limit,
                )?));
            }
            slot.as_ref().unwrap().clone()
        } else {
            Symbolic::cached(a, &assignment.rows, limit)?
        };
        let mut lu = Self::from_plan(
            symbolic,
            assignment.row_scale,
            assignment.col_scale,
            values.is_none(),
            workers,
        );
        lu.fill_limit = limit;
        Ok(lu)
    }

    // CscPattern::from_matrix has already validated the coordinates and
    // emits each column in ascending row order, as matching requires.
    pub(crate) fn newton_plan(a: &CscPattern) -> Result<Arc<Symbolic>> {
        Symbolic::cached(a, &super::matching(a)?, hard_limit(a))
    }

    // Keep the BTF/AMD permutation, but eliminate the couplings into U
    // as in a full Gilbert–Peierls factor. Applying the raw couplings to
    // solved blocks instead changes the rounding of both x and lambda.
    pub(crate) fn adjoint_plan(a: &CscPattern) -> Result<Arc<Symbolic>> {
        let matched = super::matching(a)?;
        let (perm, mut ends) = ordering::btf_amd(a, &matched);
        ends.retain(|&end| end == a.n);
        Symbolic::build_ordered(a, &matched, hard_limit(a), (perm, ends)).map(Arc::new)
    }

    // A grounded voltage source has a singleton branch column. Pair it
    // with its terminal before considering alternating paths through a
    // retained RC rail. Such a path can displace good diagonal pivots and
    // force a weighted retry whose scales depend on the first Jacobian.
    fn reduced_matching(a: &CscPattern) -> Result<Vec<usize>> {
        let mut rows: Vec<_> = (0..a.n).collect();
        for j in 0..a.n {
            let [i] = a.row_idx[a.column(j)] else {
                continue;
            };
            if rows[j] == j && rows[i] == i {
                rows.swap(i, j);
            }
        }
        // Swaps preserve the permutation. Check every reverse edge and
        // remaining diagonal before accepting it as a complete matching.
        if rows
            .iter()
            .enumerate()
            .all(|(j, i)| a.row_idx[a.column(j)].binary_search(i).is_ok())
        {
            Ok(rows)
        } else {
            super::matching(a)
        }
    }

    // Initial reduced matching is structural, so an ordered CSC hit
    // also skips the matching pass. The circuit OnceLock still shares
    // the resulting schedule across workers without any lookup here.
    pub(crate) fn reduced_plan(a: &CscPattern) -> Result<Arc<Symbolic>> {
        REDUCED_PLANS.with_borrow_mut(|plans| {
            if let Some(i) = plans.iter().position(|p| p.matches_pattern(a)) {
                plans.swap(0, i);
                return Ok(Arc::clone(&plans[0]));
            }
            let plan = Symbolic::build_reduced(a, &Self::reduced_matching(a)?)?;
            plans.truncate(1);
            plans.insert(0, Arc::clone(&plan));
            Ok(plan)
        })
    }

    pub(crate) fn from_newton_plan(plan: Arc<Symbolic>, workers: usize) -> Self {
        let n = plan.pattern.n;
        Self::from_plan(plan, vec![1.; n], vec![1.; n], true, workers)
    }

    fn from_plan(
        symbolic: Arc<Symbolic>,
        row_scale: Vec<f64>,
        col_scale: Vec<f64>,
        unit_scaling: bool,
        workers: usize,
    ) -> Self {
        let a = &symbolic.pattern;
        let n = a.n;
        let nnz = a.row_idx.len();
        let mut scale = Vec::with_capacity(nnz);
        for j in 0..n {
            scale.extend(
                a.row_idx[a.column(j)]
                    .iter()
                    .map(|&i| row_scale[i] * col_scale[j]),
            );
        }
        // Compact arithmetic requires normal combined scales. Recheck on
        // every stamp even if its matching and schedule are unchanged.
        let compact = symbolic
            .compact
            .as_ref()
            .filter(|_| scale.iter().all(|v| v.is_normal()))
            .map(Compact::new)
            .map(Box::new);
        let levels = if compact.is_some() {
            Vec::new()
        } else {
            symbolic.new_panels()
        };
        Self {
            selection: Default::default(),
            fill_limit: hard_limit(a),
            static_compact: compact.is_some(),
            compact,
            segment_sums: std::sync::Mutex::new(vec![0.; symbolic.solve_plan.segment_count()]),
            scale,
            unit_scaling,
            retry_reduced: symbolic.reduced && unit_scaling,
            raw_input: None,
            same_static_input: false,
            factor_gen: 0,
            inverse_norm: OnceLock::new(),
            matching: None,
            column_maxima: false,
            bad_input: Default::default(),
            ratios: vec![1.; 2 * symbolic.leaf],
            symbolic,
            scaled_input_changed: vec![false; n],
            row_scale,
            col_scale,
            levels,
            dirty: DirtyColumns::new(n),
            scatter: Scatter::default(),
            batch: Vec::new(),
            input: vec![0.; nnz + 1],
            pivoted: None,
            pivoted_cost: SymbolicCostModel::default(),
            dc_pivots: None,
            weak_blocks: Vec::new(),
            workers: workers.max(1),
            valid: false,
            fallback: false,
            last_failed_col: None,
            dc_rejections: [NONE; 8],
            stats: LuStats::default(),
            root_m_hist: [0; 4],
        }
    }

    // On many RC stamps the cached permutation still picks a column
    // maximum in every row. Then all initial assignment costs on the
    // match are zero and weighted() needs no augmenting path. Respect
    // its diagonal preference and defer ambiguous off-diagonal log ties.
    fn match_column_maxima(
        &mut self,
        values: &[f64],
        columns: impl ExactSizeIterator<Item = usize> + Clone,
    ) -> bool {
        let maximum = |j| Self::maximum_scale(&self.symbolic, values, j);
        let mut commit = |j, col| {
            self.col_scale[j] = col;
            // All row duals are zero, so no row-index gather is needed.
            self.scale[self.symbolic.pattern.column(j)].fill(col);
        };
        // A single column can commit immediately after certification.
        if columns.len() <= 1 {
            for j in columns {
                let Some(col) = maximum(j) else { return false };
                commit(j, col);
            }
            return true;
        }

        // A declined rematch must leave both scale arrays intact for factor().
        // Stage each maximum once in the reusable assignment workspace.
        let scratch = self.matching.get_or_insert_with(Box::default);
        let pending = &mut scratch.assignment.col_scale;
        pending.resize(columns.len(), 0.);
        for (j, dst) in columns.clone().zip(pending.iter_mut()) {
            let Some(col) = maximum(j) else { return false };
            *dst = col;
        }
        for (j, &col) in columns.zip(pending.iter()) {
            commit(j, col);
        }
        true
    }

    fn maximum_scale(plan: &Symbolic, values: &[f64], j: usize) -> Option<f64> {
        let row = plan.row_perm[plan.col_order[j]];
        let mut matched = 0.;
        let mut other = 0_f64;
        for s in plan.pattern.column(j) {
            let x = values[s].abs();
            if !x.is_finite() {
                return None;
            }
            if plan.pattern.row_idx[s] == row {
                matched = x;
            } else {
                other = other.max(x);
            }
        }
        if matched == 0. || matched < other {
            return None;
        }
        let log = matched.ln();
        if row != j && other.ln() >= log {
            return None;
        }
        let col = ordering::dual_scale(-log);
        if !col.is_normal() {
            return None;
        }
        Some(col)
    }

    // A fresh numeric match has not passed through refresh_scales yet.
    // Certify its existing scales without modifying a factored matrix.
    // Unit-scaled plans skip multiplication in try_static until a full refresh.
    pub(crate) fn certify_column_maxima(&mut self, values: &[f64]) {
        if self.valid && !self.fallback && !self.column_maxima && !self.unit_scaling {
            self.column_maxima = self.row_scale.iter().all(|&r| r == 1.)
                && self.col_scale.iter().enumerate().all(|(j, &scale)| {
                    Self::maximum_scale(&self.symbolic, values, j) == Some(scale)
                });
        }
    }

    pub(crate) fn is_compact(&self) -> bool {
        // GP releases the numeric storage but keeps the static schedule for replay.
        self.static_compact
    }

    pub(crate) fn is_valid(&self) -> bool {
        self.valid
    }

    // Local to this factor. Only a valid, fixed-order factor with the
    // original CSC bits can certify the full Newton stamp.
    pub(crate) fn factor_gen(&self) -> Option<u64> {
        (self.valid && self.has_unscaled_input()).then_some(self.factor_gen)
    }

    fn retire_generation(&mut self) -> Option<f64> {
        self.factor_gen = self
            .factor_gen
            .checked_add(1)
            .expect("numeric generation overflow");
        self.same_static_input = false;
        self.inverse_norm.take()
    }

    // A consumed retry changes future pivot choices even if the weighted
    // order failed and the current factor is using GP.
    pub(crate) fn used_reduced_retry(&self) -> bool {
        self.symbolic.reduced && !self.retry_reduced
    }

    // A reduced retry is a one-shot decision. Its matching and scaling
    // can predate the current stamp by many steps. A failed retry still
    // consumes the decision, leaving the structural unit-scaled plan.
    pub(crate) fn save_retry(&self, out: &mut crate::disk_io::Encoder) {
        out.flag(self.unit_scaling);
        if !self.unit_scaling {
            let mut rows = vec![0; self.row_scale.len()];
            for (&j, &i) in self.symbolic.perm.iter().zip(&self.symbolic.row_perm) {
                rows[j] = i;
            }
            for i in rows {
                out.word(i as u64);
            }
            out.floats(&self.row_scale);
            out.floats(&self.col_scale);
        }
    }

    pub(crate) fn load_retry(&mut self, input: &mut crate::disk_io::Decoder) -> Result<()> {
        use crate::disk_io::invalid;
        if input.flag()? {
            self.retry_reduced = false;
            return Ok(());
        }
        let a = &self.symbolic.pattern;
        let mut rows = Vec::with_capacity(a.n);
        let mut seen = vec![false; a.n];
        for j in 0..a.n {
            let i = input.size()?;
            if i >= a.n || seen[i] || a.row_idx[a.column(j)].binary_search(&i).is_err() {
                return Err(invalid());
            }
            seen[i] = true;
            rows.push(i);
        }
        let rs = input.finite_floats(a.n)?;
        let cs = input.finite_floats(a.n)?;
        if rs.iter().chain(cs.iter()).any(|&v| v <= 0.) {
            return Err(invalid());
        }
        let plan = if self.symbolic.matches_rows(&rows) {
            self.symbolic.clone()
        } else {
            Symbolic::build_reduced(a, &rows)?
        };
        *self = Self::from_plan(plan, rs.to_vec(), cs.to_vec(), false, self.workers);
        if self.is_compact() {
            self.raw_input = Some(vec![0.; self.input.len()]);
        }
        Ok(())
    }

    pub(crate) fn invalidate_numeric(&mut self) {
        self.retire_generation();
        self.valid = false;
        self.fallback = false;
        self.pivoted = None;
        self.dc_pivots = None;
        self.last_failed_col = None;
        self.dc_rejections.fill(NONE);
        self.column_maxima = false;
    }

    pub(crate) fn can_refresh_columns(&self) -> bool {
        self.valid && !self.fallback && self.column_maxima
    }

    // The elimination graph and solve plan depend on the matched rows,
    // not their weights. Recompute the same equilibration as fresh analysis
    // when G + kC changes. A mismatch requires new symbolic analysis.
    fn refresh_scales(&mut self, values: &[f64]) -> bool {
        self.unit_scaling = false;
        self.column_maxima = self.match_column_maxima(values, 0..self.symbolic.perm.len());
        if self.column_maxima {
            self.row_scale.fill(1.);
            return true;
        }
        if !values.iter().all(|v| v.is_finite()) {
            return false;
        }
        let scratch = self.matching.get_or_insert_with(Box::default);
        if ordering::weighted_into(&self.symbolic.pattern, values, scratch).is_none() {
            return false;
        }
        let m = &mut scratch.assignment;
        if !self.symbolic.matches_rows(&m.rows) {
            return false;
        }
        std::mem::swap(&mut self.row_scale, &mut m.row_scale);
        std::mem::swap(&mut self.col_scale, &mut m.col_scale);
        for (j, &col) in self.col_scale.iter().enumerate() {
            for s in self.symbolic.pattern.column(j) {
                self.scale[s] = self.row_scale[self.symbolic.pattern.row_idx[s]] * col;
            }
        }
        !self.static_compact || self.scale.iter().all(|v| v.is_normal())
    }

    pub(crate) fn update_linear(
        &mut self,
        values: &[f64],
        changed: Option<&[usize]>,
    ) -> Result<bool> {
        // A change of equilibration can leave the scaled CSC identical.
        self.retire_generation();
        // These columns come from a bitwise comparison of the entire raw
        // stamp. Unlike device activity hints they are safe at stage entry.
        let columns = changed.filter(|cols| {
            self.can_refresh_columns() && self.match_column_maxima(values, cols.iter().copied())
        });
        if columns.is_none() && !self.refresh_scales(values) {
            self.invalidate_numeric();
            return Ok(false);
        }
        let full = !self.valid;
        self.numeric_csc(values, !full, full, columns, true)?;
        Ok(true)
    }

    // A symbolic Newton plan stores the original CSC values verbatim,
    // followed by a zero fill sentinel. During fallback the static input
    // can be stale and stage entry must still check the pivot choices.
    pub(crate) fn has_unscaled_input(&self) -> bool {
        !self.fallback && (self.unit_scaling || self.raw_input.is_some())
    }

    /// The original CSC coefficients behind this factor, when retained.
    pub(crate) fn unscaled_input(&self) -> Option<&[f64]> {
        self.has_unscaled_input()
            .then(|| self.raw_input.as_ref().unwrap_or(&self.input))
            .map(|v| &v[..self.input.len() - 1])
    }

    // Only a successful fixed-order update with identical raw coefficients
    // can carry the pivot and weak-reference checks over to the next solve.
    pub(crate) fn same_static_input(&self) -> bool {
        self.valid && self.has_unscaled_input() && self.same_static_input
    }

    pub(crate) fn matches_unscaled(&self, values: &[f64], iter: usize) -> bool {
        // A numeric pivot order is locked only within the current Newton
        // stage. Even an identical stamp must enter refactor at stage entry.
        !self.force_factor(iter)
            && (iter != 0 || self.unit_scaling)
            && self.has_unscaled_input()
            && values.len() + 1 == self.input.len()
            && super::same_stamp(
                values,
                &self.raw_input.as_ref().unwrap_or(&self.input)[..values.len()],
            )
    }

    // Load a candidate list when more than 65% of columns are clean.
    // This threshold is independent of the factor propagation cutoff.
    pub(crate) fn sparse_jacobian(count: usize, n: usize) -> bool {
        count * 20 < n * 7
    }

    // Compare consecutive *slots* in the final CSC, mapping only differing
    // runs back to columns. A trial activity mask can never prove equality:
    // it may belong to a chord, to another bank or to an earlier coefficient.
    fn changed_jacobian_columns(
        &self,
        values: &[f64],
        iter: usize,
        changed: &mut Vec<usize>,
        wide_load: bool,
    ) -> bool {
        changed.clear();
        let pattern = &self.symbolic.pattern;
        let limit = self.symbolic.partial_limit;
        if self.force_factor(iter)
            || !self.has_unscaled_input()
            || values.len() + 1 != self.input.len()
            || limit <= 1
        {
            return false;
        }
        let raw = self.raw_input.as_ref().unwrap_or(&self.input);
        let mut slot = 0;
        let mut column = 0;
        while slot < values.len() {
            let end = (slot + 64).min(values.len());
            if super::same_stamp(&values[slot..end], &raw[slot..end]) {
                slot = end;
                continue;
            }
            // Find the first difference, then skip the remainder of that
            // column: numeric reloads every entry of a marked column.
            while values[slot].to_bits() == raw[slot].to_bits() {
                slot += 1;
            }
            if pattern.col_ptr[column + 1] <= slot {
                column += pattern.col_ptr[column + 1..].partition_point(|&p| p <= slot);
            }
            changed.push(column);
            if changed.len() >= limit
                && (!wide_load || !Self::sparse_jacobian(changed.len(), pattern.n))
            {
                return false;
            }
            slot = pattern.col_ptr[column + 1];
            column += 1;
        }
        true
    }

    pub fn set_workers(&mut self, workers: usize) {
        self.workers = workers.max(1);
    }

    fn factor_slots(&self) -> usize {
        let (l, u) = self.symbolic.static_sizes;
        l + (u - self.symbolic.perm.len())
    }

    fn panel_workers(&self) -> usize {
        // Avoid per-level barriers for small factors, even when their
        // dimension or product count requires the panel representation.
        if self.factor_slots() <= U16_SLOTS {
            1
        } else {
            self.workers
        }
    }

    // Both triangular sweeps together visit the factor slots and the
    // off-block couplings. Keep the configured budget for larger passes.
    pub(super) fn solve_workers(&self) -> usize {
        if self.factor_slots() + self.symbolic.off_count <= U16_SLOTS {
            1
        } else {
            self.workers
        }
    }

    fn column_sources(&self, k: usize) -> &[usize] {
        let (l, p) = self.symbolic.position[k];
        self.symbolic.levels[l][p / WIDTH].sources(p % WIDTH)
    }

    // A zero raw diagonal alone is inconclusive after column zero. If all
    // upper inputs are zero, every elimination update is zero too (or an
    // earlier pivot already failed). Bound the probe independently of nnz.
    fn pivot_still_fails(&self, k: usize, value: &impl Fn(usize) -> f64) -> bool {
        let sources = self.column_sources(k);
        let (level, p) = self.symbolic.position[k];
        let d = self.symbolic.levels[level][p / WIDTH]
            .column(p % WIDTH)
            .diagonal;
        let fill = self.symbolic.pattern.row_idx.len();
        let pivot = value(sources[d]).abs();
        if d > WIDTH || sources[..d].iter().any(|&s| s != fill && value(s) != 0.) {
            return false;
        }
        // One lower entry suffices to disprove the threshold. Linear
        // stages can refresh scales, so only use raw ratios at unit scale.
        pivot == 0.
            || (self.unit_scaling
                && sources[d + 1..]
                    .iter()
                    .take(WIDTH)
                    .any(|&s| s != fill && !super::passes_threshold(pivot, value(s).abs())))
    }

    // HELIX may use a weighted or reduced matching. GP always starts
    // from the structural matching, even when it retries a weighted plan.
    fn gp_diagonal(&self) -> Result<&[usize]> {
        let plan = &self.symbolic;
        if let Some(slots) = plan.gp_diagonal.get() {
            return Ok(slots);
        }
        let a = &plan.pattern;
        let (_, rows) = a.sorted_matching()?;
        Ok(plan.gp_diagonal.get_or_init(|| {
            rows.into_iter()
                .enumerate()
                .map(|(j, row)| a.column(j).find(|&s| a.row_idx[s] == row).unwrap())
                .collect()
        }))
    }

    // A device can reserve both directions but only stamp one (e.g.
    // insulated MOS gates at DC). Check the original in-block inputs
    // before GP symmetrizes them. Exclude both fill and BTF couplings.
    fn weak_diagonal_blocks(&self, value: &impl Fn(usize) -> f64) -> Result<Vec<usize>> {
        let plan = &self.symbolic;
        let mut weak = Vec::new();
        let mut first = 0;
        for &end in &plan.block_ends {
            let n = end - first;
            if n >= ordering::WIDE_BLOCK {
                let diagonal = self.gp_diagonal()?;
                let rejected = (first..end)
                    .filter(|&k| {
                        let pivot = value(diagonal[plan.perm[k]]).abs();
                        // Off-block slots were appended in CSC order. Scan
                        // the input column, even if its factor is dense.
                        let mut external = plan.off_block[k].iter().peekable();
                        plan.pattern.column(plan.perm[k]).any(|s| {
                            if external.next_if(|&&(_, slot)| slot == s).is_some() {
                                return false;
                            }
                            !super::passes_threshold(pivot, value(s).abs())
                        })
                    })
                    .count();
                if rejected > n / 2 {
                    weak.push(*plan.perm[first..end].iter().min().unwrap());
                }
            }
            first = end;
        }
        weak.sort_unstable();
        Ok(weak)
    }

    fn static_still_fails(&self, value: &impl Fn(usize) -> f64) -> bool {
        self.last_failed_col
            .is_some_and(|k| self.pivot_still_fails(k, value))
            || (self.last_failed_col != Some(0) && self.pivot_still_fails(0, value))
            || (self.unit_scaling
                && (0..self.symbolic.pattern.row_idx.len())
                    .all(|s| self.input[s].to_bits() == value(s).to_bits()))
    }

    // Panel minima do not expose the rejected index. A failed column
    // retains its unnormalized lower entries. A successful column may
    // also look weak after normalization, so verify the suspect row
    // with the same ordered products before caching it.
    fn rejected_column(&self, k: usize) -> bool {
        let col = self.column(k);
        let d = col.diagonal;
        let pivot = col.values[d].abs();
        if pivot == 0. || col.values.iter().any(|v| !v.is_finite()) {
            return true;
        }
        let Some((i, largest)) = col.values[d + 1..]
            .iter()
            .enumerate()
            .max_by_key(|(_, v)| v.abs().to_bits())
        else {
            return false;
        };
        if super::passes_threshold(pivot, largest.abs()) {
            return false;
        }
        let index = d + 1 + i;
        let row = col.rows[index];
        let mut raw = self.input[self.column_sources(k)[index]];
        for (j, u) in col.upper() {
            let pred = self.column(j);
            if let Ok(slot) = pred.rows.binary_search(&row) {
                raw -= pred.values[slot] * u;
            }
        }
        !super::passes_threshold(pivot, raw.abs())
    }

    // try_static has already assembled the complete unscaled CSC, including
    // clean columns on a partial update. Keep the shared structural plan
    // intact and commit the private numeric order only if it factors.
    fn retry_weighted(&mut self) -> Result<bool> {
        let a = &self.symbolic.pattern;
        let values = &self.input[..a.row_idx.len()];
        if !values.iter().all(|v| v.is_finite()) {
            return Ok(false);
        }
        self.retry_reduced = false;
        let Some(m) = ordering::weighted(a, values) else {
            return Ok(false);
        };
        let plan = if self.symbolic.matches_rows(&m.rows) {
            self.symbolic.clone()
        } else {
            Symbolic::build_reduced(a, &m.rows)?
        };
        let mut next = Self::from_plan(plan, m.row_scale, m.col_scale, false, self.workers);
        next.stats = self.stats;
        next.factor_gen = self.factor_gen;
        if !next.try_static(|s| values[s], false, true, None, Some(values))? {
            return Ok(false);
        }
        next.stats.repivots += 1;
        if next.is_compact() {
            next.raw_input = Some(std::mem::take(&mut self.input));
        }
        *self = next;
        Ok(true)
    }

    // Keep a checked CSC slice available to the static factor. The generic
    // slot reader also serves CSR gathers, rescaling and pivoted retries.
    fn numeric_csc(
        &mut self,
        values: &[f64],
        partial: bool,
        factor: bool,
        columns: Option<&[usize]>,
        stage_entry: bool,
    ) -> Result<()> {
        self.numeric::<false>(
            |s| values[s],
            partial,
            factor,
            columns,
            stage_entry,
            Some(values),
        )
    }

    fn numeric<const DC: bool>(
        &mut self,
        value: impl Fn(usize) -> f64 + Sync,
        partial: bool,
        factor: bool,
        columns: Option<&[usize]>,
        stage_entry: bool,
        csc: Option<&[f64]>,
    ) -> Result<()> {
        let _factor = factor.then(|| crate::profiling::Stage::Factor.enter());
        let had_factor = self.valid;
        let previous_factors = self.stats.factor_calls;
        let partial = partial && self.valid && !self.fallback;
        // Lock GP only within Newton. Even a small stamp change can restore
        // the static order that a replay with empty numeric caches will use.
        let remembered = DC
            && self.valid
            && !factor
            && (!self.fallback || stage_entry)
            && self
                .dc_rejections
                .iter()
                .take_while(|&&k| k != NONE)
                .any(|&k| self.pivot_still_fails(k, &value));
        let probe_static = !remembered
            && (!self.valid
                || !self.fallback
                || ((stage_entry || factor) && !self.static_still_fails(&value)));
        // Retire the old generation before any fallible work. A fixed
        // scaling also permits retaining the inverse norm when only the
        // scaled input is available, but cannot certify raw CSC warnings.
        let previous_gen = self.factor_gen;
        let inverse_norm = self.retire_generation();
        self.same_static_input = partial && (self.has_unscaled_input() || inverse_norm.is_some());
        self.valid = false;
        if probe_static
            && (self
                .try_static(&value, partial, factor, columns, csc)
                .inspect_err(|_| {
                    // A worker error can leave both factor panels and
                    // unpublished prefixes from a partial update.
                    self.batch.clear();
                    self.invalidate_numeric();
                })?
                || (self.retry_reduced && self.retry_weighted()?))
        {
            if let Some((lu, _)) = self.pivoted.take() {
                self.dc_pivots = (DC && lu.valid).then_some(lu.row_perm);
            }
            self.fallback = false;
            if self.same_static_input {
                self.factor_gen = previous_gen;
                if let Some(estimate) = inverse_norm {
                    self.inverse_norm.set(estimate).unwrap();
                }
            }
        } else {
            #[cfg(any(test, feature = "profiling-counters"))]
            if probe_static {
                crate::profiling::count(|c| &mut c.helix_gp_fallbacks);
            }
            if DC && probe_static {
                if let Some(k) = self.last_failed_col {
                    let pos = self
                        .dc_rejections
                        .iter()
                        .position(|&old| old == k)
                        .unwrap_or(self.dc_rejections.len() - 1);
                    self.dc_rejections[..=pos].rotate_right(1);
                    self.dc_rejections[0] = k;
                }
            }
            if self.compact.is_some() || !self.levels.is_empty() {
                self.static_compact = self.compact.take().is_some();
                self.levels = Vec::new();
            }
            // The shared symbolic cache cannot depend on the first worker's
            // bias. Recheck at stage boundaries and retire permutations
            // from a different column order, including saved DC pivots.
            if self.symbolic.pattern.n >= ordering::WIDE_BLOCK
                && (stage_entry || !self.fallback || factor)
            {
                let weak = self.weak_diagonal_blocks(&value)?;
                if weak != self.weak_blocks {
                    self.weak_blocks = weak;
                    self.pivoted = None;
                    self.dc_pivots = None;
                }
            }
            if self.pivoted.is_none() {
                let lu = if !self.weak_blocks.is_empty() {
                    GpLu::analyze_for_pivots(&self.symbolic.pattern, &self.weak_blocks)?
                } else if let Some(gp) = self.symbolic.gp.get() {
                    GpLu::from_symbolic(Arc::clone(gp))?
                } else {
                    let lu = GpLu::analyze(&self.symbolic.pattern)?;
                    self.symbolic.gp.get_or_init(|| Arc::clone(&lu.symbolic));
                    lu
                };
                let src = inverse(&lu.symbolic.scatter);
                self.pivoted = Some((lu, src));
            }
            let (lu, src) = self.pivoted.as_mut().unwrap();
            lu.fill_limit = self.fill_limit;
            let before = lu.stats;
            // At stage entry GP rechecks locked pivots against the fresh
            // choice and repivots only if the cached order no longer agrees.
            // After a static success, the old GP permutation is a hint only.
            // DC supplies every CSC slot. Certify the prior GP order exactly
            // as at stage entry, even for a rejection inside Newton.
            let gp_iter = if factor || (!DC && !self.fallback) {
                super::REPIVOT_ITER
            } else if stage_entry || !self.fallback {
                0
            } else {
                1
            };
            let saved = self.dc_pivots.take().filter(|_| DC && gp_iter == 0);
            if let Some(pivots) = saved {
                lu.resume_dc(pivots, |s| value(src[s]))?;
            } else {
                lu.update_stage(gp_iter, |s| value(src[s]))?;
            }
            if probe_static || !self.fallback {
                // GP has refreshed even slots omitted by Newton activity.
                // A later static retry always reloads all scaled entries.
                for (&s, &v) in src.iter().zip(&lu.values) {
                    self.input[s] = v;
                }
            }
            self.stats.nnz_off_block = 0;
            self.stats.factor_calls += lu.stats.factor_calls - before.factor_calls;
            self.stats.refactor_calls += lu.stats.refactor_calls - before.refactor_calls;
            self.stats.refactor_identity += lu.stats.refactor_identity - before.refactor_identity;
            self.stats.refactor_partial += lu.stats.refactor_partial - before.refactor_partial;
            self.stats.refactor_full += lu.stats.refactor_full - before.refactor_full;
            self.stats.updated_columns += lu.stats.updated_columns - before.updated_columns;
            let repivot = !self.fallback || lu.stats.factor_calls > before.factor_calls;
            self.stats.repivots += u64::from(repivot);
            if repivot {
                // GP installs its symbolic triangles during pivot search.
                // Sum by U entry to avoid allocating a row histogram.
                let products =
                    lu.u.entries
                        .iter()
                        .map(|&(p, _)| lu.l.column(p).len() as u64)
                        .sum();
                self.pivoted_cost = SymbolicCostModel::new(
                    lu.row_perm.len(),
                    lu.l.entries.len(),
                    lu.u.entries.len(),
                    products,
                );
            }
            self.fallback = true;
            self.stats.nnz_l = lu.stats.nnz_l;
            self.stats.nnz_u = lu.stats.nnz_u;
            self.stats.min_pivot_ratio = lu.stats.min_pivot_ratio;
        }
        // Switching back to a certified GP permutation can be a fixed
        // update. Count only actual searches outside refactor_calls.
        if had_factor && self.stats.factor_calls != previous_factors {
            self.stats.refactor_repivot += 1;
        }
        self.valid = true;
        Ok(())
    }

    // Compare the old bits, validate the new stamp and load the column
    // together. The paired slices remove one source bounds test per slot.
    #[inline]
    fn load_csc_unit(dst: &mut [f64], source: &[f64]) -> (bool, bool) {
        debug_assert_eq!(dst.len(), source.len());
        let mut diff = 0;
        let mut invalid = false;
        let (groups, tail) = dst.as_chunks_mut::<4>();
        let (src, rest) = source.as_chunks::<4>();
        for (slots, vals) in groups.iter_mut().zip(src) {
            let mut d = 0;
            for i in 0..4 {
                invalid |= !vals[i].is_finite();
                d |= slots[i].to_bits() ^ vals[i].to_bits();
            }
            if d != 0 {
                *slots = *vals;
                diff |= d;
            }
        }
        for (slot, &v) in tail.iter_mut().zip(rest) {
            invalid |= !v.is_finite();
            let d = slot.to_bits() ^ v.to_bits();
            if d != 0 {
                *slot = v;
                diff |= d;
            }
        }
        (diff != 0, invalid)
    }

    fn try_static(
        &mut self,
        value: impl Fn(usize) -> f64 + Sync,
        partial: bool,
        factor: bool,
        columns: Option<&[usize]>,
        csc: Option<&[f64]>,
    ) -> Result<bool> {
        if self.compact.is_none() && self.levels.is_empty() {
            debug_assert!(!partial || self.symbolic.perm.is_empty());
            if self.static_compact {
                self.compact = Some(Box::new(Compact::new(
                    self.symbolic.compact.as_ref().unwrap(),
                )));
            } else {
                self.levels = self.symbolic.new_panels();
            }
        }
        self.dirty.clear();
        self.last_failed_col = None;
        let n = self.symbolic.perm.len();
        let limit = self.symbolic.partial_limit;
        // An exact reduced bitmap already paid for change detection.
        // Even when the panel sweep is broad, reload only marked columns.
        let columns = columns.filter(|c| {
            partial
                && (self.symbolic.reduced || c.len() < limit || Self::sparse_jacobian(c.len(), n))
        });
        let ptr = &self.symbolic.pattern.col_ptr;
        let row = &self.symbolic.pattern.row_idx;
        let rs = &self.row_scale;
        let cs = &self.col_scale;
        self.bad_input
            .store(false, std::sync::atomic::Ordering::Relaxed);
        // Newton and reduced plans use unit scales. Avoid streaming a
        // second CSC of ones and testing for underflow on every entry.
        let load_unit = |start: usize, dst: &mut [f64]| {
            if let Some(array) = csc {
                return Self::load_csc_unit(dst, &array[start..start + dst.len()]);
            }
            let mut diff = 0;
            let mut invalid = false;
            for (i, slot) in dst.iter_mut().enumerate() {
                let x = value(start + i);
                invalid |= !x.is_finite();
                let d = slot.to_bits() ^ x.to_bits();
                if d != 0 {
                    *slot = x;
                    diff |= d;
                }
            }
            (diff != 0, invalid)
        };
        let load = |j: usize, start: usize, dst: &mut [f64]| {
            if self.unit_scaling {
                let (changed, bad) = load_unit(start, dst);
                if bad {
                    self.bad_input
                        .store(true, std::sync::atomic::Ordering::Relaxed);
                }
                return changed;
            }
            let mut changed = false;
            let scales = &self.scale[start..start + dst.len()];
            for (offset, (slot, &scale)) in dst.iter_mut().zip(scales).enumerate() {
                let s = start + offset;
                let x = value(s);
                let scaled = if scale.is_normal() {
                    x * scale
                } else {
                    x * rs[row[s]] * cs[j]
                };
                if !scaled.is_finite() || (scaled == 0. && x != 0.) {
                    self.bad_input
                        .store(true, std::sync::atomic::Ordering::Relaxed);
                }
                changed |= slot.to_bits() != scaled.to_bits();
                *slot = scaled;
            }
            changed
        };
        // When the scatter cache cannot cover the arithmetic, use the
        // level sweep for broad changes so it can also split long chains.
        let blocked = self.symbolic.cost.refactor_flops > 2 * MAX_SCATTER_CACHE_ENTRIES as u64;
        let mut sparse_update = columns.is_some();
        let mut ok = true;
        let mut updated = 0;
        let mut root_updated = 0;
        let root = &self.symbolic.root;
        let leaf = self.ratios.len() / 2;
        if let Some(plan) = &mut self.compact {
            // Compact plans require normal scales. Accumulate invalid input
            // locally, including loss of a nonzero entry to underflow.
            let mut bad = false;
            let mut refresh = |range: std::ops::Range<usize>| {
                let dst = &mut self.input[range.clone()];
                let changed = if self.unit_scaling {
                    let (diff, invalid) = load_unit(range.start, dst);
                    bad |= invalid;
                    diff
                } else {
                    let mut diff = 0;
                    let mut store = |(slot, &scale): (&mut f64, &f64), x: f64| {
                        let scaled = x * scale;
                        bad |= !scaled.is_finite() | ((scaled == 0.) & (x != 0.));
                        diff |= slot.to_bits() ^ scaled.to_bits();
                        *slot = scaled;
                    };
                    let slots = dst.iter_mut().zip(&self.scale[range.clone()]);
                    if let Some(raw) = &mut self.raw_input {
                        let start = range.start;
                        for (i, (slot, old)) in slots.zip(&mut raw[range]).enumerate() {
                            let x = value(start + i);
                            self.same_static_input &= old.to_bits() == x.to_bits();
                            *old = x;
                            store(slot, x);
                        }
                    } else if let Some(array) = csc {
                        for (slot, &x) in slots.zip(&array[range]) {
                            store(slot, x);
                        }
                    } else {
                        for (i, slot) in slots.enumerate() {
                            store(slot, value(range.start + i));
                        }
                    }
                    diff != 0
                };
                self.same_static_input &= !changed;
                changed
            };
            if !partial {
                // A complete factorization needs no per-column dirty flags.
                // Stream all CSC slots once, excluding the fill sentinel.
                refresh(0..row.len());
            } else if let Some(cols) = columns {
                for &j in cols {
                    if refresh(ptr[j]..ptr[j + 1]) {
                        plan.mark(self.symbolic.col_order[j]);
                    }
                }
            } else {
                for (bounds, &k) in ptr.windows(2).zip(&self.symbolic.col_order) {
                    if refresh(bounds[0]..bounds[1]) {
                        plan.mark(k);
                    }
                }
            }
            ok = !bad;
        } else if let Some(cols) = columns {
            // Input loading and dependency scheduling have separate costs.
            // Keep the original panel cutoff even with a sparse CSC load.
            let broad = cols.len() >= limit;
            if broad {
                self.scaled_input_changed.fill(false);
                let mut count = 0;
                for &j in cols {
                    let changed = load(j, ptr[j], &mut self.input[ptr[j]..ptr[j + 1]]);
                    self.scaled_input_changed[j] = changed;
                    count += usize::from(changed);
                }
                self.same_static_input &= count == 0;
                sparse_update = count < limit;
            }
            if sparse_update {
                for &j in cols {
                    let changed = if broad {
                        self.scaled_input_changed[j]
                    } else {
                        load(j, ptr[j], &mut self.input[ptr[j]..ptr[j + 1]])
                    };
                    if changed {
                        self.same_static_input = false;
                        self.dirty.mark(self.symbolic.col_order[j]);
                    }
                }
            }
        } else if let (false, true, None, Some(csc)) =
            (partial, self.unit_scaling, &self.raw_input, csc)
        {
            // Only unscaled panels own their stamp here. Weighted compact
            // retries retain a separate raw copy in the compact path above.
            // A full load retires the generation and recomputes every column.
            self.same_static_input = false;
            self.scaled_input_changed.fill(true);
            let nnz = row.len();
            let src = &csc[..nnz];
            if !crate::linear::all_finite(src) {
                self.bad_input
                    .store(true, std::sync::atomic::Ordering::Relaxed);
            }
            self.input[..nnz].copy_from_slice(src);
            sparse_update = false;
        } else {
            let group = |first: usize, flags: &mut [bool], data: &mut [f64]| {
                let offset = ptr[first];
                for (t, (f, bounds)) in flags.iter_mut().zip(ptr[first..].windows(2)).enumerate() {
                    let start = bounds[0];
                    *f = load(
                        first + t,
                        start,
                        &mut data[start - offset..bounds[1] - offset],
                    );
                }
            };
            let lanes = workers_for(
                crate::linear::linear_workers(self.workers, row.len()),
                row.len(),
                crate::linear::CHUNK_CSC,
            );
            if lanes > 1 && n >= 2048 {
                let mut rest = &mut self.input[..];
                let jobs =
                    self.scaled_input_changed
                        .chunks_mut(512)
                        .enumerate()
                        .map(|(id, flags)| {
                            let first = id * 512;
                            let (data, tail) = std::mem::take(&mut rest)
                                .split_at_mut(ptr[first + flags.len()] - ptr[first]);
                            rest = tail;
                            (first, flags, data)
                        });
                crate::linear::parallel_jobs(jobs, lanes, |(j, flags, data)| {
                    group(j, flags, data);
                    Ok(())
                })?;
            } else {
                group(0, &mut self.scaled_input_changed, &mut self.input);
            }
            if self.same_static_input {
                self.same_static_input = !self.scaled_input_changed.contains(&true);
            }
            let limit = if blocked { limit / 2 } else { limit };
            sparse_update = partial
                && self
                    .scaled_input_changed
                    .iter()
                    .filter(|&&d| d)
                    .take(limit)
                    .count()
                    < limit;
            if sparse_update {
                for (j, &changed) in self.scaled_input_changed.iter().enumerate() {
                    if changed {
                        self.dirty.mark(self.symbolic.col_order[j]);
                    }
                }
            }
        }
        let workers = self.panel_workers();
        let batch_len = (MAX_SCATTER_CACHE_ENTRIES / n.max(1))
            .min(workers.saturating_mul(4))
            .clamp(1, WIDTH);
        let parallel = workers > 1 && (blocked || root.len() >= 64) && batch_len > 1;
        let narrow = Narrow {
            position: &self.symbolic.position,
            input: &self.input,
            workers,
            batch_len,
        };
        let mut staged = 0..0;
        if let Some(plan) = &mut self.compact {
            (self.ratios[1], updated, self.last_failed_col) = plan.numeric(
                &self.input,
                partial,
                &self.symbolic.successors,
                &self.symbolic.perm,
                root,
                &mut root_updated,
            );
            ok &= self.last_failed_col.is_none();
        } else if sparse_update {
            // Sparse update: visit only the changed columns and their reached
            // ancestors, in the same dependency order as the level schedule.
            while let Some(k) = self.dirty.pop() {
                let (l, p) = self.symbolic.position[k];
                if parallel && staged.is_empty() {
                    staged = narrow.stage(
                        &self.levels,
                        l,
                        Some((&self.dirty, k)),
                        None,
                        &mut self.batch,
                    )?;
                }
                // Consecutive dirty pivots remain next in the bitset even
                // when an earlier commit marks additional successors.
                let work = match staged.next() {
                    Some(lane) => &mut self.batch[lane],
                    None => &mut self.scatter,
                };
                let (prev, cur) = self.levels.split_at_mut(l);
                let panel = &mut cur[0][p / WIDTH];
                panel.numeric::<true>(
                    p % WIDTH,
                    prev,
                    &self.symbolic.position,
                    &self.input,
                    true,
                    Some(work),
                );
                panel.minimum();
                if panel.ratio == 0. {
                    self.last_failed_col = Some(k);
                    ok = false;
                    break;
                }
                let mut at = panel.pattern.tree_index;
                self.ratios[at] = panel.ratio;
                while at > 1 {
                    at /= 2;
                    let m = self.ratios[2 * at].min(self.ratios[2 * at + 1]);
                    if self.ratios[at] == m {
                        break;
                    }
                    self.ratios[at] = m;
                }
                updated += 1;
                root_updated += usize::from(root.contains(&k));
                if !panel.lower_changed(p % WIDTH) {
                    continue;
                }
                for &s in &self.symbolic.successors[k] {
                    self.dirty.mark(s);
                }
            }
        } else {
            // With every column marked, no successor needs to inspect
            // an L change. Use the same panel pass as a fresh factor.
            let changed = (partial && self.scaled_input_changed.contains(&false))
                .then_some(self.scaled_input_changed.as_slice());
            let mut trunk = 0;
            if let Some(branches) = &self.symbolic.branches {
                let mut rest = &mut self.levels[..];
                let jobs = branches.levels.iter().map(|&depth| {
                    let (levels, tail) = std::mem::take(&mut rest).split_at_mut(depth);
                    rest = tail;
                    trunk += depth;
                    levels
                });
                crate::linear::parallel_jobs(jobs, workers, |levels| {
                    for l in 0..levels.len() {
                        let (prev, cur) = levels.split_at_mut(l);
                        for panel in &mut cur[0] {
                            panel.update(
                                prev,
                                &branches.local_position,
                                &self.input,
                                changed,
                                root,
                                None,
                            );
                        }
                    }
                    Ok(())
                })?;
                for panel in self.levels[..trunk].iter().flatten() {
                    self.ratios[panel.pattern.tree_index] = panel.ratio;
                    ok &= panel.ratio != 0.;
                    updated += panel.updated as u64;
                    root_updated += panel.root_updated;
                }
            }
            for l in trunk..self.levels.len() {
                if !ok {
                    break;
                }
                if parallel && staged.is_empty() {
                    staged = narrow.stage(&self.levels, l, None, changed, &mut self.batch)?;
                }
                let (prev, cur) = self.levels.split_at_mut(l);
                let update = |panel: &mut Panel, slots: Option<&mut Scatter>| {
                    panel.update(
                        prev,
                        &self.symbolic.position,
                        &self.input,
                        changed,
                        root,
                        slots,
                    );
                };
                // Share the map only on narrow levels. Parallel panels
                // retain their independent, bounded scatter storage.
                if let Some(lane) = staged.next() {
                    update(&mut cur[0][0], Some(&mut self.batch[lane]));
                } else if cur[0].len() < 4 {
                    for panel in &mut cur[0] {
                        update(panel, Some(&mut self.scatter));
                    }
                } else {
                    let lanes = workers_for(workers, self.symbolic.level_work[l], 1024);
                    parallel_batches(&mut cur[0], lanes, |panel| {
                        update(panel, None);
                        Ok(())
                    })?;
                }
                for panel in &cur[0] {
                    self.ratios[panel.pattern.tree_index] = panel.ratio;
                    ok &= panel.ratio != 0.;
                    updated += panel.updated as u64;
                    root_updated += panel.root_updated;
                }
            }
        }
        if ok && !self.bad_input.load(std::sync::atomic::Ordering::Relaxed) {
            if self.compact.is_none() && !sparse_update {
                for i in (1..leaf).rev() {
                    self.ratios[i] = self.ratios[2 * i].min(self.ratios[2 * i + 1]);
                }
            }
            self.stats.nnz_off_block = self.symbolic.off_count;
            (self.stats.nnz_l, self.stats.nnz_u) = self.symbolic.static_sizes;
            self.stats.min_pivot_ratio = self.ratios[1];
            if factor {
                self.stats.factor_calls += 1;
            } else {
                self.stats.record_refactor(updated, n);
                self.root_m_hist[root_bucket(root_updated)] += 1;
                self.stats.updated_columns += updated;
            }
            Ok(true)
        } else {
            // Discard every unconsumed prefix before retrying a failed pivot.
            self.batch.clear();
            if !ok && self.compact.is_none() && !sparse_update {
                if let Some(panel) = self.levels.iter().flatten().find(|p| p.ratio == 0.) {
                    self.last_failed_col = (0..panel.pattern.len())
                        .map(|p| {
                            let col = panel.pattern.column(p);
                            col.rows[col.diagonal]
                        })
                        .find(|&k| self.rejected_column(k));
                }
            }
            Ok(false)
        }
    }

    pub fn factor(&mut self, values: &[f64]) -> Result<()> {
        self.check_len(values)?;
        self.column_maxima = false;
        self.numeric_csc(values, false, true, None, true)
    }
    fn check_len(&self, values: &[f64]) -> Result<()> {
        if self.symbolic.pattern.row_idx.len() != values.len() {
            return Err(error("wrong CSC value count"));
        }
        Ok(())
    }
    pub fn refactor(&mut self, values: &[f64]) -> Result<RefactorStatus> {
        self.check_len(values)?;
        if !self.valid {
            return Err(error("refactor requires a successful factorization"));
        }
        self.column_maxima = false;
        let repivots = self.stats.repivots;
        // Compare every CSC slot with the previous numeric input. The
        // compact masks and panel DAG propagate only changed L bits.
        // numeric forces a complete reload after a pivoted fallback.
        self.numeric_csc(values, true, false, None, false)?;
        Ok(if self.fallback || self.stats.repivots != repivots {
            RefactorStatus::Repivoted
        } else {
            RefactorStatus::Reused
        })
    }
    fn force_factor(&self, iter: usize) -> bool {
        !self.valid || iter == super::REPIVOT_ITER
    }

    // The full Newton driver supplies every possible writer only for
    // within-stage TRAL updates without other nonlinear devices or
    // condensation. Passive entries and k are fixed by the stage. Never
    // interpret a reduced scatter's trial mask as this contract.
    pub(crate) fn update_active(
        &mut self,
        values: &[f64],
        iter: usize,
        writers: &[usize],
        changes: &mut JacobianChanges,
    ) -> Result<()> {
        self.check_len(values)?;
        let Some(bits) = changes.k_bits else {
            return self.update_csc(iter, values);
        };
        let k = f64::from_bits(bits);
        if iter == 0
            || !changes.matches(self, k, iter)
            || writers.len() >= self.symbolic.partial_limit
        {
            return self.update_csc(iter, values);
        }
        let raw = self.raw_input.as_ref().unwrap_or(&self.input);
        changes.columns.clear();
        for &j in writers {
            let range = self.symbolic.pattern.column(j);
            if !super::same_stamp(&values[range.clone()], &raw[range]) {
                changes.columns.push(j);
            }
        }
        changes.complete = true;
        self.apply_changes(k, values, iter, changes)
    }

    pub(crate) fn update_jacobian(
        &mut self,
        k: f64,
        values: &[f64],
        iter: usize,
        changes: &mut JacobianChanges,
    ) -> Result<()> {
        self.check_len(values)?;
        changes.complete = changes.matches(self, k, iter)
            && self.changed_jacobian_columns(
                values,
                iter,
                &mut changes.columns,
                self.symbolic.reduced,
            );
        self.apply_changes(k, values, iter, changes)
    }

    // Only final CSC comparisons against the committed reduced factor
    // qualify. An activity list (even an empty one) cannot prove coverage.
    pub(crate) fn update_jacobian_with_dirty_cols(
        &mut self,
        k: f64,
        values: &[f64],
        iter: usize,
        dirty_cols: &[u64],
        changes: &mut JacobianChanges,
    ) -> Result<()> {
        self.check_len(values)?;
        let n = self.symbolic.pattern.n;
        if !self.symbolic.reduced
            || !changes.matches(self, k, iter)
            || dirty_cols.len() != n.div_ceil(64)
            || (!n.is_multiple_of(64) && dirty_cols[n / 64] >> (n % 64) != 0)
        {
            return self.update_jacobian(k, values, iter, changes);
        }
        changes.columns.clear();
        for (word, &bits) in dirty_cols.iter().enumerate() {
            let mut mask = bits;
            while mask != 0 {
                changes
                    .columns
                    .push(word * 64 + mask.trailing_zeros() as usize);
                mask &= mask - 1;
            }
        }
        changes.complete = true;
        self.apply_changes(k, values, iter, changes)
    }

    fn apply_changes(
        &mut self,
        k: f64,
        values: &[f64],
        iter: usize,
        changes: &mut JacobianChanges,
    ) -> Result<()> {
        if !std::mem::take(&mut changes.complete) || !changes.matches(self, k, iter) {
            let full = self.force_factor(iter);
            self.column_maxima = false;
            return self.numeric_csc(values, !full, full, None, iter == 0);
        }
        // Coverage is consumed before any fallible numeric work. No clean
        // columns need to be loaded or compared by the factorization.
        self.column_maxima = false;
        if changes.columns.is_empty() {
            self.same_static_input = true;
            self.stats.record_refactor(0, self.symbolic.pattern.n);
            self.root_m_hist[root_bucket(0)] += 1;
            return Ok(());
        }
        self.numeric_csc(values, true, false, Some(&changes.columns), iter == 0)
    }

    pub(crate) fn update_dc(
        &mut self,
        stage_entry: bool,
        value: impl Fn(usize) -> f64 + Sync,
    ) -> Result<()> {
        self.column_maxima = false;
        self.numeric::<true>(value, self.valid, !self.valid, None, stage_entry, None)
    }

    pub(crate) fn update(
        &mut self,
        iter: usize,
        columns: Option<&[usize]>,
        value: impl Fn(usize) -> f64 + Sync,
    ) -> Result<()> {
        let full = self.force_factor(iter);
        self.column_maxima = false;
        // A Newton activity list says nothing about the previous trial's
        // integration coefficient or switch state.
        let columns = columns.filter(|cols| iter != 0 && cols.len() < self.symbolic.partial_limit);
        self.numeric::<false>(value, !full, full, columns, iter == 0, None)
    }

    pub(crate) fn update_csc(&mut self, iter: usize, values: &[f64]) -> Result<()> {
        self.check_len(values)?;
        let full = self.force_factor(iter);
        self.column_maxima = false;
        self.numeric_csc(values, !full, full, None, iter == 0)
    }

    pub fn solve(&self, rhs: &mut [f64], work: &mut [f64]) {
        assert!(self.valid);
        assert_eq!(rhs.len(), self.symbolic.perm.len());
        assert_eq!(work.len(), rhs.len());
        if self.fallback {
            self.pivoted.as_ref().unwrap().0.solve(rhs, work);
            return;
        }
        self.substitute(rhs, work);
        self.unpermute(work, rhs);
    }

    /// Solve several right-hand sides in place. Each slice holds one RHS,
    /// and each workspace row holds the corresponding entries of all N solves.
    pub fn solve_many<const N: usize>(&self, rhs: &mut [&mut [f64]; N], work: &mut [[f64; N]]) {
        let n = self.symbolic.perm.len();
        assert!(self.valid && work.len() == n && rhs.iter().all(|b| b.len() == n));
        if N <= 1 {
            for b in rhs {
                self.solve(b, &mut work.as_flattened_mut()[..n]);
            }
        } else if self.fallback {
            let gp = &self.pivoted.as_ref().unwrap().0;
            // GP applies every product, even at signed zero.
            for (dst, &row) in work.iter_mut().zip(&gp.row_perm) {
                let i = gp.symbolic.original_row[row];
                *dst = std::array::from_fn(|r| rhs[r][i]);
            }
            for k in 0..n {
                let v = work[k];
                for &(i, l) in gp.l.column(k) {
                    let dst = &mut work[gp.inv_row_perm[i]];
                    for r in 0..N {
                        dst[r] -= l * v[r];
                    }
                }
            }
            for k in (0..n).rev() {
                let v = work[k].map(|x| x / gp.u_diag[k]);
                for r in 0..N {
                    rhs[r][gp.symbolic.col_perm[k]] = v[r];
                }
                for &(i, u) in gp.u.column(k) {
                    let dst = &mut work[i];
                    for r in 0..N {
                        dst[r] -= u * v[r];
                    }
                }
            }
        } else if let Some(flat) = &self.symbolic.flat {
            self.batch(rhs, work, |k| flat.column(&self.levels, k));
        } else {
            self.batch(rhs, work, |k| self.column(k));
        }
    }

    fn batch<'a, const N: usize, I: SolveRow + 'a>(
        &self,
        rhs: &mut [&mut [f64]; N],
        work: &mut [[f64; N]],
        column: impl Fn(usize) -> Column<'a, I>,
    ) {
        // HELIX skips both signs of zero independently in each RHS.
        #[inline(always)]
        fn scatter<const N: usize>(
            work: &mut [[f64; N]],
            v: [f64; N],
            entries: impl Iterator<Item = (usize, f64)>,
        ) {
            if v.iter().all(|&x| x != 0.) {
                for (i, a) in entries {
                    let dst = &mut work[i];
                    for r in 0..N {
                        dst[r] -= a * v[r];
                    }
                }
            } else {
                for (i, a) in entries {
                    let dst = &mut work[i];
                    for r in 0..N {
                        if v[r] != 0. {
                            dst[r] -= a * v[r];
                        }
                    }
                }
            }
        }

        for (dst, &i) in work.iter_mut().zip(&self.symbolic.row_perm) {
            *dst = std::array::from_fn(|r| rhs[r][i] * self.row_scale[i]);
        }
        // Reverse the destination rows, keeping each row's descending source
        // order. Gather all couplings here or scatter them below, never both.
        let mut incoming = (self.symbolic.solve_plan.segment_count() != 0).then(|| {
            self.static_packed()
                .incoming
                .chunk_by(|a, b| a.0 == b.0)
                .rev()
                .peekable()
        });
        let ends = &self.symbolic.block_ends;
        for (id, &end) in ends.iter().enumerate().rev() {
            let first = if id == 0 { 0 } else { ends[id - 1] };
            if let Some(rows) = &mut incoming {
                while let Some(row) = rows.next_if(|row| row[0].0 >= first) {
                    if row.len() < SEGMENT_MIN {
                        for &(i, j, s) in row {
                            scatter(work, work[j], std::iter::once((i, self.input[s])));
                        }
                        continue;
                    }
                    // Like SolvePlan::dense, start each sum at +0 and include
                    // zero products. Only the independent RHS lanes vectorize.
                    let i = row[0].0;
                    for part in row.chunks(SEGMENT_TERMS) {
                        let mut sum = [0.; N];
                        for &(_, j, s) in part {
                            for r in 0..N {
                                sum[r] += work[j][r] * self.input[s];
                            }
                        }
                        for r in 0..N {
                            work[i][r] -= sum[r];
                        }
                    }
                }
            }
            for k in first..end - 1 {
                scatter(work, work[k], column(k).lower());
            }
            for k in (first..end).rev() {
                let c = column(k);
                let v = work[k].map(|x| x / c.values[c.diagonal]);
                scatter(work, v, c.upper());
                if incoming.is_some() {
                    // Later gathers need the solution before column scaling.
                    work[k] = v;
                } else if self.symbolic.off_count != 0 {
                    scatter(
                        work,
                        v,
                        self.symbolic.off_block[k]
                            .iter()
                            .map(|&(i, s)| (i, self.input[s])),
                    );
                }
                let j = self.symbolic.perm[k];
                for r in 0..N {
                    rhs[r][j] = v[r] * self.col_scale[j];
                }
            }
        }
    }

    // Segmented coupling rows need SolvePlan's fixed summation order
    // and solution permutation, even when the factors are compact.
    fn compact_solve(&self) -> Option<&Compact> {
        self.compact
            .as_deref()
            .filter(|_| self.symbolic.solve_plan.segment_count() == 0)
    }

    // With no parallel work or segmented couplings, pivot order avoids
    // remapping each triangular update through the subtree permutation.
    fn serial_flat(&self) -> bool {
        self.symbolic.flat.is_some()
            && self.solve_workers() == 1
            && self.symbolic.solve_plan.segment_count() == 0
    }

    // Keep the input separate until both sweeps finish. Newton can gather
    // from its original RHS without first copying it into the output buffer.
    fn substitute(&self, rhs: &[f64], work: &mut [f64]) {
        if let Some(plan) = self.compact_solve() {
            if plan.has_sweep() {
                super::solve_plan::gather(self, rhs, work);
                let ends = &self.symbolic.block_ends;
                for (id, &end) in ends.iter().enumerate().rev() {
                    let first = if id == 0 { 0 } else { ends[id - 1] };
                    plan.sweep(first..end, work);
                }
                return;
            }
            serial(
                self,
                &self.symbolic.block_ends,
                rhs,
                work,
                |k| plan.lower(k),
                |k| plan.upper(k),
            );
        } else if rhs.len() < SPARSE_MIN {
            serial(
                self,
                &self.symbolic.block_ends,
                rhs,
                work,
                |k| self.column(k).lower(),
                |k| {
                    let c = self.column(k);
                    (c.values[c.diagonal], c.upper())
                },
            );
        } else if let Some(flat) = &self.symbolic.flat {
            if self.serial_flat() {
                let coupled = self.symbolic.off_count != 0;
                let rows = &self.symbolic.row_perm;
                if !coupled && self.symbolic.block_ends.len() == rows.len() {
                    return serial(
                        self,
                        &self.symbolic.block_ends,
                        rhs,
                        work,
                        |k| flat.column(&self.levels, k).lower(),
                        |k| {
                            let c = flat.column(&self.levels, k);
                            (c.values[c.diagonal], c.upper())
                        },
                    );
                }
                super::solve_plan::gather(self, rhs, work);
                let ends = &self.symbolic.block_ends;
                let off =
                    coupled.then_some((self.symbolic.off_block.as_slice(), self.input.as_slice()));
                for (id, &end) in ends.iter().enumerate().rev() {
                    let first = if id == 0 { 0 } else { ends[id - 1] };
                    flat.sweep_tail(&self.levels, &mut work[..end], 0, first, |i| i, off);
                }
                return;
            }
            self.symbolic
                .solve_plan
                .dense(self, rhs, work, |k| flat.column(&self.levels, k));
        } else {
            self.symbolic
                .solve_plan
                .dense(self, rhs, work, |k| self.column(k));
        }
    }

    fn unpermute(&self, work: &[f64], out: &mut [f64]) {
        if out.len() < SPARSE_MIN || self.compact_solve().is_some() || self.serial_flat() {
            // Every value has already passed through a diagonal division.
            // Unit equilibration leaves even a signed zero unchanged.
            if self.unit_scaling {
                for (&j, &v) in self.symbolic.perm.iter().zip(work) {
                    out[j] = v;
                }
            } else {
                for (&j, &v) in self.symbolic.perm.iter().zip(work) {
                    out[j] = v * self.col_scale[j];
                }
            }
        } else {
            self.symbolic.solve_plan.unpermute(self, work, out);
        }
    }

    /// Solve Aᵀ x = b in the original coordinates using the current factors.
    pub fn solve_transpose(&self, rhs: &mut [f64], work: &mut [f64]) {
        self.solve_transpose_rhs::<false, _>(rhs, work)
    }

    pub(crate) fn solve_transpose_rhs<const SPARSE: bool, R>(&self, rhs: &mut [R], work: &mut [R])
    where
        R: Copy
            + Default
            + PartialEq
            + std::ops::Div<f64, Output = R>
            + std::ops::SubAssign
            + std::ops::Mul<f64, Output = R>,
        f64: std::ops::Mul<R, Output = R>,
    {
        assert!(self.valid);
        assert_eq!(rhs.len(), self.symbolic.perm.len());
        assert_eq!(work.len(), rhs.len());
        if self.fallback {
            self.pivoted
                .as_ref()
                .unwrap()
                .0
                .solve_transpose_rhs(rhs, work);
            return;
        }
        // A column view is borrowed twice per pivot. Keep its construction
        // inside each sweep so neither half needs to materialize the view.
        if let Some(plan) = &self.compact {
            self.transpose_columns::<SPARSE, _, _>(
                rhs,
                work,
                #[inline(always)]
                |k| plan.column(k),
            );
        } else if let Some(flat) = &self.symbolic.flat {
            self.transpose_columns::<SPARSE, _, _>(
                rhs,
                work,
                #[inline(always)]
                |k| flat.column(&self.levels, k),
            );
        } else {
            self.transpose_columns::<SPARSE, _, _>(
                rhs,
                work,
                #[inline(always)]
                |k| self.column(k),
            );
        }
    }

    #[inline(never)]
    fn transpose_columns<'a, const SPARSE: bool, I: SolveRow + 'a, R>(
        &self,
        rhs: &mut [R],
        work: &mut [R],
        column: impl Fn(usize) -> Column<'a, I>,
    ) where
        R: Copy
            + Default
            + PartialEq
            + std::ops::Div<f64, Output = R>
            + std::ops::SubAssign
            + std::ops::Mul<f64, Output = R>,
        f64: std::ops::Mul<R, Output = R>,
    {
        // Transposing the upper BTF gives a lower block triangle. Earlier
        // blocks already contain their final solution when their rows occur
        // in a coupling column. Within each block solve Uᵀ then unit Lᵀ.
        // A sparse selector usually reaches only a small fraction of Uᵀ.
        // successors[k] lists every strict U(k,j), independent of numeric
        // cancellations. Couplings from earlier blocks still enter below.
        // Fall back to the full gather if marking becomes dense.
        let mut sparse = SPARSE && rhs.len() >= SPARSE_MIN;
        let mut reached = vec![false; if sparse { rhs.len() } else { 0 }];
        let mut budget = rhs.len();
        let mut first = 0;
        for &end in &self.symbolic.block_ends {
            for k in first..end {
                let j = self.symbolic.perm[k];
                let mut v = rhs[j] * self.col_scale[j];
                if self.symbolic.off_count != 0 {
                    for &(i, slot) in &self.symbolic.off_block[k] {
                        v -= self.input[slot] * work[i];
                    }
                }
                if sparse && !reached[k] && v == R::default() {
                    work[k] = v;
                    continue;
                }
                let c = column(k);
                for (i, u) in c.upper() {
                    v -= u * work[i];
                }
                work[k] = v / c.values[c.diagonal];
                if sparse && work[k] != R::default() {
                    let next = &self.symbolic.successors[k];
                    if next.len() > budget {
                        sparse = false;
                    } else {
                        budget -= next.len();
                        for &j in next {
                            reached[j] = true;
                        }
                    }
                }
            }
            for k in (first..end).rev() {
                let c = column(k);
                let mut v = work[k];
                for (i, l) in c.lower() {
                    v -= l * work[i];
                }
                work[k] = v;
            }
            first = end;
        }
        for (&i, &v) in self.symbolic.row_perm.iter().zip(work.iter()) {
            rhs[i] = v * self.row_scale[i];
        }
    }

    /// Hager–Higham lower estimate of ‖A‖₁ ‖A⁻¹‖₁. Supply the original,
    /// unscaled CSC values used for the current factorization. The estimate
    /// is diagnostic only and never changes pivoting or solve decisions.
    pub fn estimate_kappa_1(&self, values: &[f64]) -> f64 {
        assert!(self.valid);
        assert_eq!(values.len(), self.symbolic.pattern.row_idx.len());
        let n = self.symbolic.perm.len();
        if n == 0 {
            return 0.;
        }
        let norm = self
            .symbolic
            .pattern
            .col_ptr
            .windows(2)
            .map(|p| values[p[0]..p[1]].iter().map(|v| v.abs()).sum::<f64>())
            .fold(0., f64::max);
        norm * self.inverse_norm.get_or_init(|| {
            let mut work = vec![0.; n];
            super::inverse_norm_1(&mut vec![0.; n], |probe, transpose| {
                if transpose {
                    self.solve_transpose(probe, &mut work);
                } else {
                    self.solve(probe, &mut work);
                }
            })
        })
    }
    // Bound ||A^-1 D||_inf with one nonnegative sweep. A local pivot
    // ratio alone misses chains of well-pivoted but amplifying rows.
    // Limit fill explicitly so the screen costs O(n) even for dense fronts.
    pub(crate) fn schur_pivot_margin(
        &self,
        scales: &[f64],
        threshold: f64,
        work: &mut [f64],
    ) -> bool {
        let plan = &self.symbolic;
        let n = plan.perm.len();
        if self.stats.nnz_l + self.stats.nnz_u + self.stats.nnz_off_block > 33 * n {
            return false;
        }
        // Keep a factor of two for roundoff in the bound and the probes.
        let limit = 0.5 / threshold;
        if self.fallback {
            return self
                .pivoted
                .as_ref()
                .unwrap()
                .0
                .schur_pivot_margin(scales, limit, work);
        }
        for (v, &i) in work.iter_mut().zip(&plan.row_perm) {
            *v = scales[i].abs() * self.row_scale[i];
        }
        for (id, &end) in plan.block_ends.iter().enumerate().rev() {
            let first = if id == 0 { 0 } else { plan.block_ends[id - 1] };
            for k in first..end - 1 {
                let v = work[k];
                for (i, l) in self.column(k).lower() {
                    work[i] += l.abs() * v;
                }
            }
            for k in (first..end).rev() {
                let c = self.column(k);
                let pivot = c.values[c.diagonal].abs();
                let bound = work[k] / pivot;
                let scaled = bound * self.col_scale[plan.perm[k]];
                if !pivot.is_normal() || !scaled.is_finite() || scaled >= limit {
                    return false;
                }
                for (i, u) in c.upper() {
                    work[i] += u.abs() * bound;
                }
                for &(i, slot) in &plan.off_block[k] {
                    work[i] += self.input[slot].abs() * bound;
                }
            }
        }
        true
    }

    pub(crate) fn rank_warning(&self, n: usize) -> bool {
        if self.fallback {
            return self.pivoted.as_ref().unwrap().0.rank_warning(n);
        }
        if let Some(plan) = &self.compact {
            return plan.rank_warning(n);
        }
        let limit = super::pivot_warning_threshold(n);
        self.levels.iter().flatten().any(|p| p.rank_warning(limit))
    }
    pub(super) fn column(&self, k: usize) -> Column<'_> {
        if let Some(plan) = &self.compact {
            return plan.column(k);
        }
        let (l, p) = self.symbolic.position[k];
        self.levels[l][p / WIDTH].column(p % WIDTH)
    }
    pub(crate) fn solve_activity(
        &self,
        rhs: &[f64],
        out: &mut [f64],
        work: &mut [f64],
        reach: &mut super::Reach,
    ) {
        assert!(self.valid);
        assert_eq!(rhs.len(), self.symbolic.perm.len());
        assert_eq!(work.len(), rhs.len());
        assert_eq!(out.len(), rhs.len());
        if self.fallback {
            let lu = &self.pivoted.as_ref().unwrap().0;
            lu.gather_rhs(rhs, work);
            lu.substitute(work, out);
        } else if rhs.len() >= SPARSE_MIN
            && self.symbolic.solve_plan.prepare(self, rhs, work, reach)
        {
            let plan = &self.symbolic.solve_plan;
            if let Some(compact) = &self.compact {
                out.copy_from_slice(&compact.zero_solution);
                plan.sparse(self, out, work, reach, |k| compact.column(k));
            } else if let Some(flat) = &self.symbolic.flat {
                plan.sparse(self, out, work, reach, |k| flat.column(&self.levels, k));
            } else {
                plan.sparse(self, out, work, reach, |k| self.column(k));
            }
        } else {
            self.substitute(rhs, work);
            self.unpermute(work, out);
        }
    }
    pub fn stats(&self) -> LuStats {
        self.stats
    }

    /// Audit the zero-stamp matching without factoring. A private plan
    /// slot keeps the audit out of the ordinary HELIX cache.
    pub fn symbolic_plan_metadata(pattern: &CscPattern) -> Result<LuPlanMetadata> {
        Ok(Self::analyze_with(pattern, None, 1, Some(&mut None))?.plan_metadata())
    }

    /// Constant-time view of the current plan. Until a factor succeeds or
    /// after invalidation, report the static schedule, never stale counters.
    pub fn plan_metadata(&self) -> LuPlanMetadata {
        let plan = &self.symbolic;
        let (lower_nnz, upper_nnz, off_block_nnz, cost) = if self.valid && self.fallback {
            (self.stats.nnz_l, self.stats.nnz_u, 0, self.pivoted_cost)
        } else {
            let (l, u) = plan.static_sizes;
            (l, u, plan.off_count, plan.cost)
        };
        LuPlanMetadata {
            dimension: plan.pattern.n,
            lower_nnz,
            upper_nnz,
            off_block_nnz,
            cost,
        }
    }

    /// Frozen at analysis, or when a pivot search installs a new pattern.
    pub fn symbolic_cost_model(&self) -> SymbolicCostModel {
        if self.fallback {
            self.pivoted_cost
        } else {
            self.symbolic.cost
        }
    }

    pub(crate) fn take_root_hist(&mut self) -> [u64; 4] {
        std::mem::take(&mut self.root_m_hist)
    }

    /// None until a factorization has succeeded.
    pub(crate) fn shape(&self) -> Option<FactorShape> {
        let s = &self.stats;
        if s.nnz_l == 0 {
            return None;
        }
        let kind = if self.fallback {
            LuKind::Gp
        } else if self.compact.is_some() {
            LuKind::Compact
        } else {
            LuKind::Panel
        };
        let (root_width, root_flops_pct) = if kind == LuKind::Gp {
            (0, 0.)
        } else {
            (self.symbolic.root.len(), self.symbolic.root_flops_pct)
        };
        Some(FactorShape {
            kind,
            cost: self.symbolic_cost_model(),
            factor_nnz: s.nnz_l + s.nnz_u + s.nnz_off_block - self.symbolic.perm.len(),
            root_width,
            root_flops_pct,
        })
    }
}

#[cfg(test)]
#[path = "pex_tests.rs"]
mod pex_tests;

#[cfg(test)]
#[path = "compact_tests.rs"]
mod compact_tests;

#[cfg(test)]
mod tests {
    use super::*;
    use ordering::OrderingPolicy::*;

    #[test]
    fn issue_2354_weighted_ring_fallback_checks_gp_diagonal() -> Result<()> {
        let taps = ordering::WIDE_BLOCK;
        let n = taps + 2;
        let mut a = CscPattern {
            n,
            col_ptr: vec![0],
            row_idx: Vec::new(),
        };
        let mut values = Vec::new();
        for j in 0..taps {
            // Reserve the reverse edge. Weighted matching takes the
            // forward edge, while structural matching keeps the diagonal.
            a.row_idx.extend([j, (j + 1) % taps, (j + taps - 1) % taps]);
            values.extend([0.01, 1., 0.]);
            a.col_ptr.push(values.len());
        }
        a.row_idx.extend([taps, taps + 1, taps, taps + 1]);
        values.extend([2., 1., 1., 2.]);
        a.col_ptr.extend([values.len() - 2, values.len()]);
        // Force a static rejection in a separate block without changing
        // the ring or its weighted matching.
        let mut live = values.clone();
        live[a.col_ptr[taps]] = 0.;
        let run = |workers| -> Result<_> {
            let mut lu = HelixLu::analyze(&a, &values, workers)?;
            for j in 0..taps {
                assert_eq!(
                    lu.symbolic.row_perm[lu.symbolic.col_order[j]],
                    (j + 1) % taps
                );
            }
            lu.factor(&live)?;
            assert!(lu.fallback);
            assert_eq!(lu.weak_blocks, [0]);
            let gp = &lu.pivoted.as_ref().unwrap().0;
            assert!(gp.symbolic.col_perm[..taps / 2]
                .iter()
                .copied()
                .eq(0..taps / 2));
            assert!(gp.stats.nnz_l + gp.stats.nnz_u - n <= 6 * n);
            let rhs: Vec<_> = (0..n).map(|j| (j % 7) as f64).collect();
            let mut x = rhs.clone();
            lu.solve(&mut x, &mut vec![0.; n]);
            for j in 0..taps {
                let prev = (j + taps - 1) % taps;
                assert!((x[prev] + 0.01 * x[j] - rhs[j]).abs() < 1e-14);
            }
            // The same plan must discard the weak order at a healthy bias.
            let mut strong = live.clone();
            for j in 0..taps {
                strong[a.col_ptr[j]] = 2.;
            }
            lu.factor(&strong)?;
            assert!(lu.fallback && lu.weak_blocks.is_empty());
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        let serial = run(1)?;
        assert_eq!(serial, run(4)?);
        assert_eq!(serial, run(8)?);
        Ok(())
    }

    #[test]
    fn inspection_tracks_structural_fill_pivots_and_invalidation() -> Result<()> {
        let a = CscPattern {
            n: 3,
            col_ptr: vec![0, 2, 4, 6],
            row_idx: vec![0, 1, 0, 1, 1, 2],
        };
        let mut lu = HelixLu::analyze(&a, &[0.; 6], 1)?;
        let hits = PLAN_HITS.get();
        let plan = HelixLu::symbolic_plan_metadata(&a)?;
        assert_eq!(PLAN_HITS.get(), hits);
        assert_eq!(plan, lu.plan_metadata());
        assert_eq!(lu.stats(), LuStats::default());
        assert_eq!(
            (
                plan.dimension,
                plan.lower_nnz,
                plan.upper_nnz,
                plan.off_block_nnz
            ),
            (3, 4, 4, 1)
        );
        assert_eq!((plan.cost.refactor_flops, plan.cost.solve_flops), (3, 9));
        let values = [4., 1., 1., 4., 2., 3.];
        lu.factor(&values)?;
        assert_eq!(lu.plan_metadata(), plan);
        let pivot = [0., 1., 1., 0., 2., 3.];
        assert_eq!(lu.refactor(&pivot)?, RefactorStatus::Repivoted);
        let current = lu.plan_metadata();
        assert_eq!(
            (current.lower_nnz, current.upper_nnz, current.off_block_nnz),
            (4, 6, 0)
        );
        assert_eq!(
            (current.cost.refactor_flops, current.cost.solve_flops),
            (5, 11)
        );
        assert_eq!(
            Some(current),
            lu.pivoted.as_ref().unwrap().0.plan_metadata()
        );
        assert!(lu.factor(&[0.; 6]).is_err());
        assert_eq!(lu.plan_metadata(), plan);
        lu.factor(&values)?;
        assert_eq!(lu.plan_metadata(), plan);

        let empty = HelixLu::symbolic_plan_metadata(&dense_blocks(std::iter::empty()))?;
        assert_eq!((empty.lower_nnz, empty.upper_nnz), (0, 0));
        assert_eq!(empty.cost, SymbolicCostModel::default());
        let mut bad = a;
        bad.row_idx[0] = 1;
        assert!(HelixLu::symbolic_plan_metadata(&bad).is_err());
        Ok(())
    }

    #[test]
    fn inspection_preserves_factor_refactor_and_batched_solve_bits() -> Result<()> {
        // Cross both the compact dimension and the serial fill limits.
        for blocks in [1, 1025] {
            let a = dense_blocks(std::iter::repeat_n(8, blocks));
            let run = |observe, workers| -> Result<_> {
                let mut lu = HelixLu::analyze_pattern(&a, None, workers)?;
                let mut values = vec![-0.125; a.row_idx.len()];
                for j in 0..a.n {
                    values[8 * j + j % 8] = 3. + (j % 7) as f64;
                }
                lu.factor(&values)?;
                let mut words = Vec::new();
                for step in 0..2 {
                    if step == 1 {
                        values[0] += 0.125;
                        assert_eq!(lu.refactor(&values)?, RefactorStatus::Reused);
                    }
                    if observe {
                        let before = (lu.stats(), lu.factor_gen());
                        let meta = lu.plan_metadata();
                        assert_eq!(meta.lower_nnz, 36 * blocks);
                        assert_eq!(meta.upper_nnz, 36 * blocks);
                        assert_eq!(meta.cost, lu.symbolic_cost_model());
                        assert_eq!((lu.stats(), lu.factor_gen()), before);
                    }
                    let mut x = [1., -0., 0.25, -2.].repeat(a.n / 4);
                    let mut y = vec![0.125; a.n];
                    let mut single = x.clone();
                    let mut work = vec![0.; a.n];
                    lu.solve(&mut single, &mut work);
                    lu.solve_many(&mut [&mut x, &mut y], &mut vec![[0.; 2]; a.n]);
                    assert!(crate::sparse_lu::same_stamp(&x, &single));
                    lu.solve_transpose(&mut single, &mut work);
                    words.extend(x.into_iter().chain(y).chain(single).map(f64::to_bits));
                    words.extend(factors(&lu));
                }
                Ok((words, lu.stats()))
            };
            let expected = run(false, 1)?;
            for (observe, workers) in [(true, 1), (false, 4), (true, 4)] {
                assert_eq!(run(observe, workers)?, expected);
            }
        }
        Ok(())
    }

    #[test]
    fn limited_nr_symbolic_cost_tracks_rc_fill_bit_exactly() -> Result<()> {
        use crate::linear::{Csc, Matrix};

        let mut previous = 0.;
        for (width, height, layers) in [(512, 1, 1), (32, 16, 1), (8, 8, 8)] {
            // Same number of grounded capacitors and unit-conductance links
            // along each available axis. The first network is a ladder.
            let plane = width * height;
            let n = plane * layers;
            let mut m = Matrix::new(n);
            for j in 0..n {
                m.add(j, j, 1.); // kC
                for (linked, stride) in [
                    (j % width > 0, 1),
                    (j / width % height > 0, width),
                    (j >= plane, plane),
                ] {
                    if linked {
                        let i = j - stride;
                        m.add(i, i, 1.);
                        m.add(j, j, 1.);
                        m.add(i, j, -1.);
                        m.add(j, i, -1.);
                    }
                }
            }
            let a = CscPattern::from_matrix(&m)?.pattern;
            let values = Csc::from(&m).values;
            let mut reference = None;
            for workers in [1, 4, 8] {
                // Give each analysis its own cache slot.
                let mut lu = HelixLu::analyze_with(&a, Some(&values), workers, Some(&mut None))?;
                let cost = lu.symbolic_cost_model();
                lu.factor(&values)?;
                // Independently enumerate the left-looking updates in U column order.
                let mut products = 0;
                for j in 0..n {
                    for (p, _) in lu.column(j).upper() {
                        products += lu.column(p).lower().count() as u64;
                    }
                }
                let s = lu.stats();
                let refactor = 2 * products + (s.nnz_l - n) as u64;
                let solve = (2 * (s.nnz_l + s.nnz_u - 2 * n) + n) as u64;
                assert_eq!((cost.refactor_flops, cost.solve_flops), (refactor, solve));
                assert_eq!(
                    cost.r_hat.to_bits(),
                    (refactor as f64 / solve as f64).to_bits()
                );
                let mut changed = values.clone();
                changed[0] += 0.125;
                assert_eq!(lu.refactor(&changed)?, RefactorStatus::Reused);
                assert_eq!(lu.symbolic_cost_model(), cost);
                assert_eq!(cost, *reference.get_or_insert(cost));
            }
            let cost = reference.unwrap();
            eprintln!("{width}x{height}x{layers} {cost:?}");
            assert!(cost.r_hat > previous);
            previous = cost.r_hat;
        }
        Ok(())
    }

    #[test]
    fn limited_nr_empty_and_pivoted_costs() -> Result<()> {
        let empty = dense_blocks(std::iter::empty());
        assert_eq!(
            HelixLu::analyze(&empty, &[], 1)?.symbolic_cost_model(),
            SymbolicCostModel::default()
        );
        // A BTF coupling contributes only to substitution. An off-diagonal
        // pivot in the first block brings that coupling into GP elimination.
        let a = CscPattern {
            n: 3,
            col_ptr: vec![0, 2, 4, 6],
            row_idx: vec![0, 1, 0, 1, 1, 2],
        };
        let mut lu = HelixLu::analyze_pattern(&a, None, 1)?;
        let cost = lu.symbolic_cost_model();
        assert_eq!((cost.refactor_flops, cost.solve_flops), (3, 9));
        let mut v = [4., 1., 1., 4., 2., 3.];
        lu.factor(&v)?;
        v[0] = 0.;
        v[3] = 0.;
        assert_eq!(lu.refactor(&v)?, RefactorStatus::Repivoted);
        // Swapping the first two rows leaves L(1,0) and U(0,1),
        // U(0,2), U(1,2) in the pattern, including structural zeros.
        // Two products and one division cost 5 flops. Substitution
        // visits four strict entries and divides by three pivots.
        let pivoted = lu.symbolic_cost_model();
        assert_ne!(pivoted, cost);
        assert_eq!(
            pivoted,
            SymbolicCostModel {
                refactor_flops: 5,
                solve_flops: 11,
                r_hat: 5. / 11.,
            }
        );
        lu.factor(&[4., 1., 1., 4., 2., 3.])?;
        assert_eq!(lu.symbolic_cost_model(), cost);
        Ok(())
    }

    #[test]
    fn auto_pex_tree_reuses_default_plan_and_factor_bits() -> Result<()> {
        for n in [7, 2049] {
            let mut m = crate::linear::Matrix::new(n);
            m.add(0, 0, 4.);
            for j in 1..n {
                m.add(j, j, 4.);
                m.add(j, (j - 1) / 2, -1.);
                m.add((j - 1) / 2, j, -1.);
            }
            let a = CscPattern::from_matrix(&m)?.pattern;
            let v = crate::linear::Csc::from(&m).values;
            let mut amd = HelixLu::analyze(&a, &v, 1)?;
            amd.factor(&v)?;
            let bits = |lu: &HelixLu| {
                let mut x = vec![1.; n];
                lu.solve(&mut x, &mut vec![0.; n]);
                lu.pack(&mut x);
                x.into_iter().map(f64::to_bits).collect::<Vec<_>>()
            };
            for workers in [1, 4, 8] {
                let lu = HelixLu::factor_with_policy(&a, &v, workers, AutoPex)?;
                assert_eq!(lu.ordering_selection(), Default::default());
                assert!(Arc::ptr_eq(&lu.symbolic, &amd.symbolic));
                assert_eq!(lu.stats(), amd.stats());
                assert_eq!(bits(&lu), bits(&amd));
            }
        }
        Ok(())
    }

    #[test]
    fn policy_factor_checks_degenerate_and_invalid_stamps() -> Result<()> {
        for policy in [AmdDefault, NestedDissection, AutoPex] {
            let factor = |a: &CscPattern, v: &[f64]| HelixLu::factor_with_policy(a, v, 1, policy);
            factor(&dense_blocks([].into_iter()), &[])?.solve(&mut [], &mut []);
            let one = dense_blocks([1].into_iter());
            let mut x = [6.];
            factor(&one, &[2.])?.solve(&mut x, &mut [0.]);
            assert_eq!(x, [3.]);
            for v in [0., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                assert!(factor(&one, &[v]).is_err());
            }
            let dependent = [1., 17., 18., 1., 16., 17., 16., 16., 32.];
            assert!(factor(&dense_blocks([3].into_iter()), &dependent).is_err());
            let mut a = dense_blocks([2].into_iter());
            assert!(factor(&a, &[]).is_err());
            assert!(factor(&a, &[1.; 4]).is_err());
            a.row_idx[0] = 1;
            assert!(factor(&a, &[1.; 4]).is_err());
            a.row_idx[0] = 2;
            assert!(factor(&a, &[1.; 4]).is_err());
            a.col_ptr[1] = usize::MAX;
            assert!(factor(&a, &[1.; 4]).is_err());
        }
        Ok(())
    }

    fn factors(lu: &HelixLu) -> Vec<u64> {
        lu.levels
            .iter()
            .flatten()
            .flat_map(|c| c.values.iter().map(|v| v.to_bits()))
            .collect()
    }

    fn check_packed(lu: &HelixLu, b: &[f64]) {
        let n = b.len();
        let mut work = vec![0.; n];
        let mut expected = b.to_vec();
        lu.solve(&mut expected, &mut work);
        let mut data = Vec::new();
        let plan = lu.pack(&mut data);
        let mut x = vec![f64::NAN; n];
        plan.solve(&data, b, &mut x, &mut work);
        assert!(x
            .iter()
            .zip(expected)
            .all(|(v, w)| v.to_bits() == w.to_bits()));
        let mut expected = b.to_vec();
        lu.solve_transpose(&mut expected, &mut work);
        plan.solve_transpose(&data, b, &mut x, &mut work);
        for (v, w) in x.into_iter().zip(expected) {
            assert!((v - w).abs() <= 1e-14 * w.abs().max(1.));
        }
    }

    fn dense_blocks(widths: impl Iterator<Item = usize>) -> CscPattern {
        let mut a = CscPattern {
            n: 0,
            col_ptr: vec![0],
            row_idx: Vec::new(),
        };
        for width in widths {
            for _ in 0..width {
                a.row_idx.extend(a.n..a.n + width);
                a.col_ptr.push(a.row_idx.len());
            }
            a.n += width;
        }
        a
    }

    #[test]
    fn narrow_dirty_runs_split_at_clean_columns_and_recover_after_abort() -> Result<()> {
        // Ordinary cached offsets near the front and uncached dense columns
        // near the root. Unit scaling keeps unchanged lower entries exact.
        let n = 257;
        let a = dense_blocks([n].into_iter());
        let identity: Vec<_> = (0..n).collect();
        let mut plan = Symbolic::build_panels(
            &a,
            &identity,
            hard_limit(&a),
            (identity.clone(), vec![n]),
            false,
        )?;
        plan.compact = None;
        let plan = Arc::new(plan);
        let mut values = vec![0.; n * n];
        for j in 0..n {
            for i in 0..n {
                values[j * n + i] = if j == i {
                    8.
                } else if i < j || j < WIDTH && i < WIDTH {
                    ((17 * i + j) % 23) as f64 / 1024.
                } else {
                    0.
                };
            }
        }
        let mut lus = [1, 4, 8].map(|w| HelixLu::from_newton_plan(plan.clone(), w));
        for lu in &mut lus {
            lu.factor(&values)?;
            assert_eq!(lu.panel_workers(), lu.workers);
            assert_eq!(lu.batch.is_empty(), lu.workers == 1);
        }
        let solve = |lu: &HelixLu| {
            let mut x: Vec<_> = (0..n).map(|i| (i % 7) as f64 - 2.).collect();
            lu.solve(&mut x, &mut vec![0.; n]);
            x.into_iter().map(f64::to_bits).collect::<Vec<_>>()
        };
        for (start, len, gap) in [
            (WIDTH, 1, None),
            (WIDTH, 2, None),
            (128, WIDTH, None),
            (160, WIDTH + 1, None),
            (192, 6, Some(194)),
        ] {
            let columns: Vec<_> = (start..start + len).filter(|&k| Some(k) != gap).collect();
            for &k in &columns {
                values[k * (n + 1)] += 0.25;
            }
            for lu in &mut lus {
                lu.batch.clear();
                let before = lu.stats.updated_columns;
                lu.update(1, Some(&columns), |i| values[i])?;
                assert_eq!(lu.stats.updated_columns - before, columns.len() as u64);
                let expected = if lu.workers == 1 || len == 1 {
                    0
                } else if gap.is_some() {
                    3
                } else {
                    len.min(WIDTH).min(4 * lu.workers)
                };
                assert_eq!(lu.batch.len(), expected);
                assert!(lu.batch.iter().all(|work| work.slots.is_empty()));
            }
            for lu in &lus[1..] {
                assert_eq!(factors(lu), factors(&lus[0]));
                assert_eq!(lu.ratios, lus[0].ratios);
                assert_eq!(solve(lu), solve(&lus[0]));
            }
        }

        let mut bad = values.clone();
        let columns = [200, 201, 202, 203];
        for k in columns {
            bad[k * (n + 1)] += 1.;
        }
        bad[a.column(201)].fill(0.);
        let expected = factors(&lus[0]);
        for lu in &mut lus {
            assert!(lu.update(1, Some(&columns), |i| bad[i]).is_err());
            assert_eq!(lu.last_failed_col, Some(201));
            assert!(!lu.is_valid());
            assert!(lu.batch.is_empty());
            lu.factor(&values)?;
            assert_eq!(factors(lu), expected);
        }
        Ok(())
    }

    #[test]
    fn narrow_staging_skips_short_prefixes_and_light_work() -> Result<()> {
        // Each level has one column, but two WIDTH-long prefixes in this
        // small block cannot supply two workers with a full grain each.
        let n = 64;
        let a = dense_blocks([n].into_iter());
        let identity: Vec<_> = (0..n).collect();
        let mut plan = Symbolic::build_panels(
            &a,
            &identity,
            hard_limit(&a),
            (identity.clone(), vec![n]),
            false,
        )?;
        plan.compact = None;
        let mut lu = HelixLu::from_newton_plan(Arc::new(plan), 8);
        let narrow = Narrow {
            position: &lu.symbolic.position,
            input: &lu.input,
            workers: 8,
            batch_len: WIDTH,
        };
        for first in [0, WIDTH] {
            lu.dirty.mark(first + 1);
            let run = narrow.stage(
                &lu.levels,
                first,
                Some((&lu.dirty, first)),
                None,
                &mut lu.batch,
            )?;
            assert!(run.is_empty());
            assert!(lu.batch.is_empty());
        }
        Ok(())
    }

    #[test]
    fn narrow_staging_stops_at_an_unresolved_interior_run_pivot() -> Result<()> {
        // Pivot 33 is ready before pivot 32. Of four heavy panels starting
        // at level 33, only the first can stage any work.
        let rows: Vec<_> = (0..256).collect();
        let local: Vec<u16> = (0..256).collect();
        let mut position: Vec<_> = rows.iter().map(|&j| (j, 0)).collect();
        position.swap(32, 33);
        let mut patterns = Vec::new();
        for j in (0..32).chain([33, 32]).chain(34..37) {
            let mut pattern = PanelPattern::default();
            let chain = if j < 34 { j + 1 } else { 1 };
            let start = if j == 33 { j } else { 0 };
            pattern.push(&rows[start..], j - start, j, &rows, rows.len(), None, chain);
            if j >= 34 {
                pattern
                    .cache_runs(&patterns, &position, &local, 1024)
                    .unwrap();
            }
            patterns.push(vec![pattern]);
        }
        let levels: Vec<Vec<Panel>> = patterns
            .into_iter()
            .map(|level| {
                level
                    .into_iter()
                    .map(|p| Panel::new(&Arc::new(p)))
                    .collect()
            })
            .collect();
        let narrow = Narrow {
            position: &position,
            input: &[0.; 256],
            workers: 4,
            batch_len: 4,
        };
        let mut batch = Vec::new();
        let target = &levels[34][0].pattern;
        assert_eq!(target.staging_flops(&levels[..33], &position, None), 0);
        assert!(narrow
            .stage(&levels, 33, None, None, &mut batch)?
            .is_empty());
        assert!(batch.is_empty());

        // Once all 34 pivots are ready, count the entire first run and
        // stop before the next, still pending, run in later panels.
        let work = 2 * (1..=34).map(|j| rows.len() - j).sum::<usize>();
        for level in &levels[34..] {
            assert_eq!(
                level[0]
                    .pattern
                    .staging_flops(&levels[..34], &position, None),
                work
            );
        }
        assert_eq!(narrow.stage(&levels, 34, None, None, &mut batch)?, 0..3);
        Ok(())
    }

    #[test]
    fn narrow_level_sweep_resumes_cached_runs_at_the_target_level() -> Result<()> {
        // Two supernodes. The second can stage the whole first run while
        // the current run still depends on uncommitted levels.
        let n = 260;
        let mut a = dense_blocks([n].into_iter());
        a.row_idx.clear();
        for j in 0..n {
            a.row_idx.extend(0..n - usize::from(j < 64));
            a.col_ptr[j + 1] = a.row_idx.len();
        }
        let identity: Vec<_> = (0..n).collect();
        let mut plan = Symbolic::build_panels(
            &a,
            &identity,
            hard_limit(&a),
            (identity.clone(), vec![n]),
            true,
        )?;
        plan.compact = None;
        let plan = Arc::new(plan);
        let mut values = vec![0.; a.row_idx.len()];
        for j in 0..n {
            for s in a.column(j) {
                values[s] = if a.row_idx[s] == j {
                    16.
                } else {
                    ((s % 19) as f64 - 8.) / 2048.
                };
            }
        }
        let mut reference = HelixLu::from_newton_plan(plan.clone(), 1);
        reference.factor(&values)?;
        let mut changed = values.clone();
        for j in (64..n).filter(|j| j % 4 != 0) {
            changed[a.col_ptr[j] + j] += 0.125;
        }
        for workers in [4, 8] {
            let mut lu = HelixLu::from_newton_plan(plan.clone(), workers);
            lu.factor(&values)?;
            assert!(!lu.batch.is_empty());
            assert_eq!(factors(&lu), factors(&reference));
            lu.batch.clear();
            assert_eq!(lu.refactor(&changed)?, RefactorStatus::Reused);
            assert_eq!(lu.batch.len(), 3);
            let mut cold = HelixLu::from_newton_plan(plan.clone(), 1);
            cold.factor(&changed)?;
            assert_eq!(factors(&lu), factors(&cold));
            assert_eq!(lu.ratios, cold.ratios);
        }
        Ok(())
    }

    #[test]
    fn run_scatter_rejects_weak_pivots_and_excessive_growth() -> Result<()> {
        // Isolate a panel with a single long supernode. Structural zeros
        // and a late threshold crossing must survive the packed replay.
        let n = 40;
        let a = dense_blocks([n].into_iter());
        let identity: Vec<_> = (0..n).collect();
        let mut plan = Symbolic::build_panels(
            &a,
            &identity,
            hard_limit(&a),
            (identity.clone(), vec![n]),
            true,
        )?;
        plan.compact = None;
        let plan = Arc::new(plan);
        let mut stamp = vec![-0.; n * n];
        for i in 0..n {
            stamp[i * n + i] = 1.;
        }
        let d = 33 * (n + 1);
        stamp[d + 1] = -1.;
        for workers in [1, 4, 8] {
            let mut lu = HelixLu::from_newton_plan(plan.clone(), workers);
            lu.factor(&stamp)?;
            let mut values = stamp.clone();
            values[d] = 0.1;
            assert_eq!(lu.refactor(&values)?, RefactorStatus::Reused);
            values[d] = 0.1_f64.next_down();
            assert_eq!(lu.refactor(&values)?, RefactorStatus::Repivoted);
            assert!(lu.fallback);
            values[d] = f64::NAN;
            assert!(lu.refactor(&values).is_err());
            assert!(!lu.is_valid());

            // Wilkinson growth in the last column, despite unit pivots.
            let mut lu = HelixLu::from_newton_plan(plan.clone(), workers);
            lu.factor(&stamp)?;
            for j in 0..n - 1 {
                values[j * n + j..(j + 1) * n].fill(-1.);
                values[j * n + j] = 1.;
            }
            values[(n - 1) * n..].fill(1.);
            assert_eq!(lu.refactor(&values)?, RefactorStatus::Repivoted);
            assert!(lu.fallback);
        }
        Ok(())
    }

    #[test]
    fn root_shape_and_update_histogram_follow_the_dense_suffix() -> Result<()> {
        // Dominant diagonal, so the static order never needs a retry.
        let stamp = |a: &CscPattern| -> Vec<f64> {
            (0..a.n)
                .flat_map(|j| a.column(j).map(move |s| (j, s)))
                .map(|(j, s)| {
                    if a.row_idx[s] == j {
                        2. * a.n as f64
                    } else {
                        1. + (s % 7) as f64 / 8.
                    }
                })
                .collect()
        };
        // Independent dense blocks: the widest one is the root.
        for (widths, kind, root) in [
            (vec![3, 5, 1], LuKind::Compact, 5),
            (vec![400], LuKind::Panel, 400),
        ] {
            let a = dense_blocks(widths.iter().copied());
            let mut values = stamp(&a);
            let mut lu = HelixLu::analyze(&a, &values, 1)?;
            assert_eq!(lu.shape(), None);
            lu.factor(&values)?;
            let shape = lu.shape().unwrap();
            assert_eq!((shape.kind, shape.root_width), (kind, root));
            assert_eq!(
                shape.factor_nnz,
                widths.iter().map(|w| w * w).sum::<usize>()
            );
            // Dense width w: pivot p updates each later column below row p.
            let brute = |w: usize| {
                (0..w)
                    .map(|k| (0..k).map(|p| w - 1 - p).sum::<usize>())
                    .sum::<usize>()
            };
            let total: usize = widths.iter().map(|&w| brute(w)).sum();
            let expected = 100. * brute(root) as f64 / total as f64;
            assert_eq!(shape.root_flops_pct.to_bits(), expected.to_bits());

            // A full factorization is not an update.
            assert_eq!(lu.take_root_hist(), [0; 4]);
            lu.refactor(&values)?;
            assert_eq!(lu.take_root_hist(), [1, 0, 0, 0]);
            // Recompute exactly the last `m` pivots of the root.
            let end = lu.symbolic.root.end;
            for (m, bucket) in [(1, 1), (7, 1), (8, 2), (63, 2), (64, 3), (400, 3)] {
                if m > root {
                    continue;
                }
                let j = lu.symbolic.perm[end - m];
                for s in a.column(j) {
                    values[s] *= 1. + 2_f64.powi(-20);
                    // Keep every successor dirty even if L is only rescaled.
                    if a.row_idx[s] != j {
                        values[s] += 2_f64.powi(-10);
                    }
                }
                lu.refactor(&values)?;
                let mut expected = [0; 4];
                expected[bucket] = 1;
                assert_eq!(lu.take_root_hist(), expected, "width {root}, m = {m}");
            }
        }
        // Without products there is nothing to attribute to the root.
        let a = dense_blocks([1, 1].into_iter());
        let mut lu = HelixLu::analyze(&a, &[1., 1.], 1)?;
        lu.factor(&[1., 1.])?;
        let shape = lu.shape().unwrap();
        assert_eq!((shape.root_width, shape.root_flops_pct), (1, 0.));
        Ok(())
    }

    const BOUNDARIES: [usize; 9] = [31, 32, 33, 63, 64, 65, 127, 128, 129];

    #[test]
    fn unit_csc_diff_checks_unchanged_words_and_short_tails() {
        for n in 1..=11 {
            let mut dst = vec![0.; n];
            let mut src = dst.clone();
            for i in 0..n {
                src[i] = -0.;
                assert_eq!(HelixLu::load_csc_unit(&mut dst, &src), (true, false));
                assert_eq!(HelixLu::load_csc_unit(&mut dst, &src), (false, false));
                src[i] = f64::from_bits(0x7ff8_0000_0000_0042);
                assert_eq!(HelixLu::load_csc_unit(&mut dst, &src), (true, true));
                assert_eq!(HelixLu::load_csc_unit(&mut dst, &src), (false, true));
                assert!(super::super::same_stamp(&dst, &src));
                src[i] = 0.;
                assert_eq!(HelixLu::load_csc_unit(&mut dst, &src), (true, false));
            }
        }
    }

    #[test]
    fn dirty_columns_visit_new_successors_in_pivot_order_and_clear_after_abort() {
        let mut dirty = DirtyColumns::new(16_387);
        for k in [16_386, 4096, 61, 4095, 61] {
            dirty.mark(k);
        }
        assert_eq!(dirty.pop(), Some(61));
        // Reopen the just-drained word, add a new word and hit a column
        // that is already scheduled in the next group.
        for k in [4096, 64, 63, 62] {
            dirty.mark(k);
        }
        let order: Vec<_> = std::iter::from_fn(|| dirty.pop()).collect();
        assert_eq!(order, [62, 63, 64, 4095, 4096, 16_386]);

        dirty.clear();
        for k in [4095, 4096, 4097, 16_386] {
            dirty.mark(k);
        }
        assert_eq!(dirty.pop(), Some(4095));
        dirty.clear();
        dirty.mark(4097);
        assert_eq!(dirty.pop(), Some(4097));
        assert_eq!(dirty.pop(), None);
    }

    #[test]
    fn sparse_panel_updates_cross_bitset_boundaries_at_zero_ulp() -> Result<()> {
        // Two dense blocks begin at pivots 63 and 4095. Each first pivot
        // reaches all eight successors, including one already marked.
        let a = dense_blocks(std::iter::repeat_n(9, 911));
        let plan = HelixLu::reduced_plan(&a)?;
        assert!(plan.compact.is_none());
        let mut base = vec![-0.03125; a.row_idx.len()];
        for j in 0..a.n {
            base[a.col_ptr[j] + j % 9] = 4.;
        }
        let columns = [a.n - 1, 4097, 4095, 65, 63].map(|k| plan.perm[k]);
        let mut next = base.clone();
        for j in columns {
            next[a.col_ptr[j] + j % 9] = 5.;
        }
        let solve = |lu: &HelixLu| {
            let mut rhs = [1., -0., 0.3].repeat(a.n / 3);
            lu.solve(&mut rhs, &mut vec![0.; a.n]);
            rhs
        };
        let mut cold = HelixLu::from_newton_plan(plan.clone(), 1);
        cold.factor(&next)?;
        for workers in [1, 4, 8] {
            let mut lu = HelixLu::from_newton_plan(plan.clone(), workers);
            assert_eq!(lu.panel_workers(), workers);
            lu.factor(&base)?;
            let original = factors(&lu);
            lu.update(1, Some(&columns), |s| next[s])?;
            assert_eq!(lu.stats.updated_columns, 19);
            assert_eq!(factors(&lu), factors(&cold));
            assert!(super::super::same_stamp(&solve(&lu), &solve(&cold)));
            // Seed from a full CSC comparison on the return trip.
            assert_eq!(lu.refactor(&base)?, RefactorStatus::Reused);
            assert_eq!(lu.stats.updated_columns, 38);
            assert_eq!(factors(&lu), original);
        }
        Ok(())
    }

    #[test]
    fn unit_panel_csc_load_tracks_full_and_partial_stamps() -> Result<()> {
        let a = dense_blocks(std::iter::repeat_n(8, 514));
        let symbolic = Arc::new(Symbolic::build(&a, &(0..a.n).collect::<Vec<_>>()));
        let mut stamp = vec![0.; a.row_idx.len()];
        for j in 0..a.n {
            stamp[a.col_ptr[j] + j % 8] = 2.;
        }
        let mut lu = HelixLu::from_newton_plan(symbolic, 4);
        assert!(!lu.is_compact());
        for (iter, slot, value, same) in [
            (0, 1, 0., false),
            (1, 1, 0., true),
            (2, 1, -0., false),
            (3, 1, -0., true),
            (super::super::REPIVOT_ITER, 1, -0., false),
            (1, 7, 0.125, false),
            (2, 7, 0.125, true),
        ] {
            stamp[slot] = value;
            lu.update_csc(iter, &stamp)?;
            assert_eq!(lu.same_static_input(), same);
            assert!(lu.raw_input.is_none());
            assert!(super::super::same_stamp(
                lu.unscaled_input().unwrap(),
                &stamp
            ));
            assert_eq!(lu.input.last().unwrap().to_bits(), 0);
            let mut rhs = vec![1.; a.n];
            lu.solve(&mut rhs, &mut vec![0.; a.n]);
            assert_eq!(rhs[7].to_bits(), ((1. - stamp[7] * 0.5) / 2.).to_bits());
        }
        stamp[7] = f64::INFINITY;
        assert!(lu.update_csc(super::super::REPIVOT_ITER, &stamp).is_err());
        assert!(!lu.is_valid());
        Ok(())
    }

    #[test]
    fn flat_solve_four_way_bit_parity() -> Result<()> {
        // Enough independent two-row blocks for 20 solve batches. Include
        // both a segmented coupling row and a short sparse reach at the end.
        let n = 33 * 1024;
        let mut a = CscPattern {
            n,
            col_ptr: vec![0],
            row_idx: Vec::new(),
        };
        let mut values = Vec::new();
        for j in 0..n {
            if (2..2050).contains(&j) || j == n - 1 {
                a.row_idx.push(if j == n - 1 { n - 4 } else { 0 });
                values.push(-0.007);
            }
            a.row_idx.extend([j & !1, j | 1]);
            values.extend(if j % 2 == 0 {
                [3.1, -0.7]
            } else {
                [0.21, -2.3]
            });
            a.col_ptr.push(values.len());
        }
        let run = |workers, candidate: bool| -> Result<Vec<u64>> {
            let mut symbolic = Symbolic::build(&a, &(0..n).collect::<Vec<_>>());
            assert!(symbolic.flat.is_some());
            if !candidate {
                symbolic.flat = None;
            }
            let mut lu = HelixLu::from_newton_plan(Arc::new(symbolic), workers);
            let mut stamp = values.clone();
            let mut work = vec![0.; n];
            let mut reach = super::super::Reach::new(n);
            let mut bits = Vec::new();
            for step in 0..2 {
                if step == 0 {
                    lu.factor(&stamp)?;
                } else {
                    stamp[a.col_ptr[n - 2]] = 4.9;
                    lu.update(step, Some(&[n - 2]), |s| stamp[s])?;
                }
                assert!(!lu.fallback && !lu.is_compact());
                assert_eq!(lu.panel_workers(), workers);
                assert_eq!(lu.solve_workers(), workers);
                let mut dense = [0.7, -1.2, -0., 0.].repeat(n / 4);
                dense[n - 10] = f64::from_bits(0x7ff8_0000_0000_0123);
                dense[n - 8] = f64::INFINITY;
                dense[n - 6] = f64::NEG_INFINITY;
                for transpose in [false, true] {
                    let mut rhs = dense.clone();
                    if transpose {
                        lu.solve_transpose(&mut rhs, &mut work);
                    } else {
                        lu.solve(&mut rhs, &mut work);
                    }
                    assert!(rhs.iter().any(|v| v.is_nan()));
                    assert!(rhs.iter().any(|v| v.to_bits() == (-0_f64).to_bits()));
                    bits.extend(rhs.into_iter().map(f64::to_bits));
                }
                let mut rhs = vec![-0.; n];
                rhs[n - 1] = 1.3;
                rhs[n - 10] = f64::from_bits(0x7ff8_0000_0000_0456);
                rhs[n - 6] = f64::INFINITY;
                assert!(lu.symbolic.solve_plan.sparse_rhs(&lu, &rhs));
                lu.solve_activity(&rhs.clone(), &mut rhs, &mut work, &mut reach);
                assert_ne!(rhs[n - 4], 0.);
                bits.extend(rhs.into_iter().map(f64::to_bits));
            }
            Ok(bits)
        };
        let baseline = run(1, false)?;
        for (workers, candidate) in [
            (20, false),
            (1, true),
            (4, true),
            (6, true),
            (8, true),
            (12, true),
            (20, true),
        ] {
            let actual = run(workers, candidate)?;
            assert_eq!(baseline.len(), actual.len());
            for (i, (a, b)) in baseline.iter().zip(actual).enumerate() {
                assert_eq!(*a, b, "workers={workers} candidate={candidate} slot={i}");
            }
        }
        Ok(())
    }

    fn check_panel_warning(lu: &HelixLu, n: usize, expected: bool) {
        assert!(!lu.fallback && lu.compact.is_none());
        // Original entry-by-entry diagnostic in pivot order.
        let uncached = (0..lu.symbolic.perm.len()).any(|k| {
            let c = lu.column(k);
            let p = c.values[c.diagonal].abs();
            c.values[..c.diagonal]
                .iter()
                .any(|u| p <= super::super::pivot_warning_threshold(n) * u.abs())
        });
        assert_eq!(uncached, expected, "n={n}");
        assert_eq!(lu.rank_warning(n), uncached, "n={n}");
    }

    #[test]
    fn panel_rank_warning_matches_scan_at_rounded_threshold() -> Result<()> {
        // Structural zeros keep the arrowhead in one block without changing
        // the last pivot. Its largest upper entry is negative and interior.
        for n in BOUNDARIES {
            let mut a = CscPattern {
                n,
                col_ptr: vec![0],
                row_idx: Vec::new(),
            };
            let mut values = Vec::new();
            for j in 0..n - 1 {
                a.row_idx.extend([j, n - 1]);
                values.extend([1., -0.]);
                a.col_ptr.push(values.len());
            }
            a.row_idx.extend(0..n);
            values.extend(vec![0.5; n]);
            values[a.col_ptr[n - 1] + n / 2] = -1.05;
            a.col_ptr.push(values.len());
            let mut lu = HelixLu::analyze_pattern(&a, None, 1)?;
            // Small systems would otherwise bypass the panel schedule.
            lu.compact = None;
            lu.levels = lu.symbolic.new_panels();
            let edge = super::super::pivot_warning_threshold(n) * 1.05;
            for (step, pivot) in [edge.next_up(), edge, edge.next_down(), edge.next_up()]
                .into_iter()
                .enumerate()
            {
                *values.last_mut().unwrap() = -pivot;
                lu.update(step, Some(&[n - 1]), |s| values[s])?;
                check_panel_warning(&lu, n, pivot <= edge);
                // A Schur check can use a larger dimension on the same factors.
                check_panel_warning(&lu, n + 1, true);
                check_panel_warning(&lu, n, pivot <= edge);
            }
        }
        Ok(())
    }

    #[test]
    fn panel_rank_warning_tracks_predecessors_across_panel_boundaries() -> Result<()> {
        // One column per block in each of three levels. Include enough
        // full panels to exercise all twenty workers as well as short tails.
        for width in BOUNDARIES.into_iter().chain([20 * WIDTH]) {
            let n = 3 * width;
            let a = CscPattern {
                n,
                col_ptr: (0..=n).map(|j| 3 * j).collect(),
                row_idx: (0..n).flat_map(|j| 3 * (j / 3)..3 * (j / 3) + 3).collect(),
            };
            let run = |workers| -> Result<_> {
                let mut lu = HelixLu::analyze_pattern(&a, None, workers)?;
                lu.compact = None;
                lu.levels = lu.symbolic.new_panels();
                let mut values = [1., 1., 0., 0., 1., 0., 1., -1., 1.].repeat(width);
                *values.last_mut().unwrap() = 2. * super::super::pivot_warning_threshold(n);
                let mut bits = Vec::new();
                for (step, lower) in [1., 0.5, 1., 1.].into_iter().enumerate() {
                    // Only the predecessor changes. Elimination makes the
                    // last column's largest U magnitude 1 + lower.
                    values[a.col_ptr[n - 3] + 1] = lower;
                    lu.update(step, Some(&[n - 3]), |s| values[s])?;
                    check_panel_warning(&lu, n, lower == 1.);
                    bits.extend(factors(&lu));
                    let mut rhs = [1., -0., 3.].repeat(width);
                    check_packed(&lu, &rhs);
                    lu.solve(&mut rhs, &mut vec![0.; n]);
                    bits.extend(rhs.into_iter().map(f64::to_bits));
                }
                Ok(bits)
            };
            assert_eq!(run(1)?, run(20)?, "width={width}");
        }
        Ok(())
    }

    // Freeze the pre-reuse permutations and unscaled HELIX solution bits.
    fn check_ordering<const N: usize>(
        columns: [&[usize]; N],
        perm: [usize; N],
        ends: &[usize],
        global: [usize; N],
        expected: [f64; N],
    ) -> Result<()> {
        let mut a = CscPattern {
            n: N,
            col_ptr: vec![0],
            row_idx: Vec::new(),
        };
        let mut values = Vec::new();
        for (j, rows) in columns.into_iter().enumerate() {
            for &i in rows {
                a.row_idx.push(i);
                values.push(if i == j { 8. } else { -1. });
            }
            a.col_ptr.push(values.len());
        }
        assert_eq!(GpLu::analyze(&a)?.symbolic.col_perm, perm);
        assert_eq!(
            super::super::ComplexGpLu::analyze(&a)?.symbolic.col_perm,
            global
        );
        for workers in [1, 20] {
            // Force independent ordering passes for both worker counts.
            PLANS.with_borrow_mut(Vec::clear);
            let mut lu = HelixLu::analyze_pattern(&a, None, workers)?;
            assert_eq!(lu.symbolic.perm, perm);
            assert_eq!(lu.symbolic.block_ends, ends);
            lu.factor(&values)?;
            let mut x = std::array::from_fn::<_, N, _>(|i| (i + 1) as f64);
            lu.solve(&mut x, &mut [0.; N]);
            assert_eq!(x.map(f64::to_bits), expected.map(f64::to_bits));
        }
        Ok(())
    }

    #[test]
    fn ordering_and_solve_on_coupled_blocks() -> Result<()> {
        // Shrink, skip a singleton, then grow again with different local edges.
        check_ordering(
            [
                &[0, 1, 2, 3],
                &[0, 1],
                &[0, 2, 4],
                &[0, 3, 4],
                &[2, 3, 4],
                &[1, 5, 6],
                &[6, 5],
                &[6, 7],
                &[7, 8, 9, 10, 11],
                &[8, 9],
                &[8, 10],
                &[8, 11],
            ],
            [1, 0, 2, 3, 4, 5, 6, 7, 9, 10, 8, 11],
            &[5, 7, 8, 12],
            [9, 10, 11, 8, 7, 6, 5, 1, 0, 2, 3, 4],
            [
                0.31850790358522785,
                0.4013515116275706,
                0.5108558585271261,
                0.6358558585271261,
                0.7683389646317815,
                0.892304189435337,
                1.138433515482696,
                1.2151639344262295,
                1.721311475409836,
                1.4651639344262295,
                1.5901639344262295,
                1.7151639344262295,
            ],
        )
    }

    #[test]
    fn ordering_and_solve_on_irreducible_sparse_pattern() -> Result<()> {
        let perm = [2, 6, 3, 5, 0, 1, 4, 7, 8];
        check_ordering(
            [
                &[0, 1, 4, 6],
                &[1, 2, 5],
                &[2, 3],
                &[3, 4, 7],
                &[1, 4, 5],
                &[5, 6, 8],
                &[6, 7],
                &[0, 7, 8],
                &[0, 2, 8],
            ],
            perm,
            &[9],
            perm,
            [
                0.44865621835749736,
                0.40019854095898544,
                0.5984052492607642,
                0.5748006561575955,
                0.7529321093143866,
                0.8941413312841715,
                1.0428496937052085,
                1.2022062937328506,
                1.3870434531271278,
            ],
        )
    }

    #[test]
    fn dc_and_transient_share_symbolic_plan_with_identical_solution_bits() -> Result<()> {
        use crate::{linear::Backend, CircuitBuilder, Source, SparseLuMode, GROUND};

        // Independent RC pairs form wide levels even at the first pivot.
        let mut builder = CircuitBuilder::new();
        for _ in 0..320 {
            let a = builder.private_node();
            let b = builder.private_node();
            builder.resistor(a, GROUND, 2.);
            builder.resistor(a, b, 3.);
            builder.resistor(b, GROUND, 5.);
            builder.capacitor(b, GROUND, 0.25);
            builder.current(GROUND, a, Source::Dc(0.75));
        }
        let mut circuit = builder.build()?;
        // Require a new numeric workspace at each step, even on a cache hit.
        circuit.sparse_lu_mode = SparseLuMode::FullFactorPerStage;
        let run = |workers, cold: bool| -> Result<_> {
            let c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut trace = Vec::new();
            let mut plan = None;
            for k in [0., 1., 4., 0., 1.] {
                if cold {
                    PLANS.with_borrow_mut(Vec::clear);
                }
                let x = if k == 0. {
                    c.dc(0., &Backend::Sparse)?
                } else {
                    c.stage(0., &[0.; 640], k, &[0.; 640], &Backend::Sparse)?.0
                };
                let current = PLANS.with_borrow(|plans| Arc::clone(&plans[0]));
                if let Some(prev) = &plan {
                    assert_eq!(Arc::ptr_eq(prev, &current), !cold);
                }
                plan = Some(current);
                trace.extend(x.into_iter().map(f64::to_bits));
            }
            Ok(trace)
        };
        let fresh = run(1, true)?;
        assert_eq!(fresh, run(1, false)?);
        assert_eq!(fresh, run(20, false)?);
        Ok(())
    }

    #[test]
    fn restamped_grid_reuses_symbolic_plans_with_cold_bits() -> Result<()> {
        use crate::{linear::Backend, CircuitBuilder, Source, GROUND};
        let build = |r| {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            let out = b.node("out");
            b.voltage(a, GROUND, Source::Dc(1.));
            b.resistor(a, out, r);
            b.resistor(out, GROUND, 200.);
            b
        };
        let pristine = build(100.).build()?;
        PLANS.with_borrow_mut(Vec::clear);
        PLAN_HITS.set(0);
        let solve = |mut c: crate::Circuit| -> Result<_> {
            Ok(c.operating_point(None, None, &Backend::Sparse)?
                .into_iter()
                .map(f64::to_bits)
                .collect::<Vec<_>>())
        };
        for r in [100., 110., 105.] {
            let warm = solve(build(r).restamp(pristine.clone())?)?;
            let before = PLAN_HITS.get();
            assert_eq!(warm, solve(build(r).build()?)?);
            assert!(PLAN_HITS.get() > before);
        }
        Ok(())
    }

    #[test]
    fn symbolic_cache_checks_slot_order_and_column_boundaries_and_evicts() -> Result<()> {
        let a = CscPattern {
            n: 3,
            col_ptr: vec![0, 2, 3, 4],
            row_idx: vec![0, 2, 1, 2],
        };
        let mut reordered = a.clone();
        reordered.row_idx.swap(0, 1);
        let mut moved = a.clone();
        moved.col_ptr[1] = 1;
        let plan = |p: &CscPattern| HelixLu::analyze_pattern(p, None, 1).map(|lu| lu.symbolic);
        let first = plan(&a)?;
        let second = plan(&reordered)?;
        assert!(!Arc::ptr_eq(&first, &second));
        assert!(Arc::ptr_eq(&first, &plan(&a.clone())?));
        assert!(!Arc::ptr_eq(&first, &plan(&moved)?));
        assert!(Arc::ptr_eq(&first, &plan(&a)?));
        assert!(!Arc::ptr_eq(&second, &plan(&reordered)?));
        Ok(())
    }

    #[test]
    fn symbolic_cache_respects_rematching_and_keeps_pivots_private() -> Result<()> {
        let a = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let diagonal = [2., 0., 0., 4.];
        let swapped = [0., 1., 1., 0.];
        let mut dc = HelixLu::analyze(&a, &diagonal, 1)?;
        dc.factor(&diagonal)?;
        let rematched = HelixLu::analyze(&a, &swapped, 20)?;
        assert!(!Arc::ptr_eq(&dc.symbolic, &rematched.symbolic));
        assert!(rematched.symbolic.matches_rows(&[1, 0]));

        let mut first = HelixLu::analyze_pattern(&a, None, 20)?;
        assert!(Arc::ptr_eq(&dc.symbolic, &first.symbolic));
        assert_ne!(dc.scale, first.scale);
        first.factor(&swapped)?;
        assert!(first.fallback);
        let mut second = HelixLu::analyze_pattern(&a, None, 1)?;
        assert!(!second.is_valid());
        assert_eq!(second.stats(), LuStats::default());
        assert!(second.pivoted.is_none());
        second.factor(&[0., 3., 2., 0.])?;
        assert!(Arc::ptr_eq(
            &first.pivoted.as_ref().unwrap().0.symbolic,
            &second.pivoted.as_ref().unwrap().0.symbolic,
        ));
        for (lu, expected) in [(&dc, [1., 1.5]), (&first, [6., 2.]), (&second, [2., 1.])] {
            let mut rhs = [2., 6.];
            lu.solve(&mut rhs, &mut [0.; 2]);
            assert_eq!(rhs, expected);
        }
        Ok(())
    }

    #[test]
    fn refreshed_matching_agrees_with_fresh_scaling() -> Result<()> {
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        // A diagonal tie, competing maxima, and an off-diagonal match.
        // The last pair has distinct magnitudes but equal rounded logs.
        let large = 2_f64.powi(80);
        let inputs = [
            [2., -2., -1., 3.],
            [8., -1., -4., 2.],
            [1., -2., -3., 1.],
            [large, -large.next_up(), -large, large],
        ];
        for initial in inputs {
            for values in inputs {
                let mut lu = HelixLu::analyze(&pattern, &initial, 1)?;
                let fresh = HelixLu::analyze(&pattern, &values, 1)?;
                let same = lu.symbolic.row_perm == fresh.symbolic.row_perm
                    && lu.symbolic.perm == fresh.symbolic.perm;
                assert_eq!(lu.refresh_scales(&values), same);
                if same {
                    assert_eq!(lu.row_scale, fresh.row_scale);
                    assert_eq!(lu.col_scale, fresh.col_scale);
                    assert_eq!(lu.scale, fresh.scale);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn factor_after_declined_linear_refresh_solves_the_factored_matrix() -> Result<()> {
        let a = dense_blocks(std::iter::once(2));
        let v0 = [4., 1., 2., 1.];
        let v1 = [4., 3., 2., 0.1];
        let mut lu = HelixLu::analyze(&a, &v0, 1)?;
        lu.factor(&v0)?;
        // Column zero passes, but column one requires a different matching.
        assert!(!lu.update_linear(&v1, None)?);
        lu.factor(&v0)?;
        let mut x = [1., 1.];
        lu.solve(&mut x, &mut [0.; 2]);
        assert_eq!(x, [-0.5, 1.5]);
        Ok(())
    }

    #[test]
    fn unit_scaled_plan_column_refresh_solves_the_refreshed_matrix() -> Result<()> {
        let a = dense_blocks(std::iter::once(2));
        let v1 = [1., 0.25, 0.5, 1.];
        let v2 = [4., 0.25, 0.5, 1.];
        let mut lu = HelixLu::analyze_pattern(&a, None, 1)?;
        lu.factor(&v1)?;
        lu.certify_column_maxima(&v1);
        assert!(!lu.can_refresh_columns());
        assert!(lu.update_linear(&v2, Some(&[0]))?);
        let mut x = [1., 1.];
        lu.solve(&mut x, &mut [0.; 2]);
        assert!((x[0] - 0.5 / 3.875).abs() <= 1e-15, "{x:?}");
        assert!((x[1] - 3.75 / 3.875).abs() <= 1e-15, "{x:?}");
        Ok(())
    }

    #[test]
    fn reduced_schedules_share_only_ordered_structure() -> Result<()> {
        let a = CscPattern {
            n: 3,
            col_ptr: vec![0, 2, 3, 4],
            row_idx: vec![0, 2, 1, 2],
        };
        let mut moved = a.clone();
        moved.col_ptr[1] = 1;
        let mut changed = a.clone();
        changed.row_idx[1] = 1;
        let first = HelixLu::reduced_plan(&a)?;
        let second = HelixLu::reduced_plan(&moved)?;
        assert!(!Arc::ptr_eq(&first, &second));
        assert!(!Arc::ptr_eq(&first, &HelixLu::newton_plan(&a)?));
        let hit = HelixLu::reduced_plan(&a.clone())?;
        assert!(Arc::ptr_eq(&first, &hit));
        let mut serial = HelixLu::from_newton_plan(first.clone(), 1);
        serial.factor(&[2., -0., 3., 4.])?;
        let mut parallel = HelixLu::from_newton_plan(hit, 20);
        assert!(!parallel.is_valid());
        parallel.factor(&[2., 0., 3., 4.])?;
        assert!(serial.matches_unscaled(&[2., -0., 3., 4.], 0));
        assert!(!parallel.matches_unscaled(&[2., -0., 3., 4.], 0));
        assert!(!Arc::ptr_eq(&first, &HelixLu::reduced_plan(&changed)?));
        assert!(!Arc::ptr_eq(&second, &HelixLu::reduced_plan(&moved)?));
        Ok(())
    }

    #[test]
    fn reduced_642_rows_retry_once_and_refactor_only_listed_inputs() -> Result<()> {
        let a = dense_blocks(std::iter::repeat_n(2, 321));
        let plan = HelixLu::reduced_plan(&a)?;
        let first = plan.perm[0];
        let pivot = a.col_ptr[first] + plan.row_perm[0] % 2;
        let mut values = [4., 2., 4., 4.].repeat(321);
        let mut lu = HelixLu::from_newton_plan(plan.clone(), 20);
        lu.factor(&values)?;
        values[pivot] = -0.;
        lu.update(1, Some(&[first]), |s| {
            assert!(a.column(first).contains(&s));
            values[s]
        })?;
        assert!(lu.is_compact() && !lu.fallback && lu.pivoted.is_none());
        assert_eq!((lu.stats.factor_calls, lu.stats.repivots), (2, 1));
        assert_eq!(lu.workers, 20);
        assert!(!lu.unit_scaling && !lu.matches_unscaled(&values, 0));
        assert!(lu.matches_unscaled(&values, 1));
        assert_ne!(lu.symbolic.row_perm, plan.row_perm);
        assert!(Arc::ptr_eq(&plan, &HelixLu::reduced_plan(&a)?));

        let mut reference = HelixLu::analyze(&a, &values, 1)?;
        assert_eq!(lu.scale, reference.scale);
        // Just below the cutoff, rematched factors still skip unlisted columns.
        let dirty: Vec<_> = (0..a.n).step_by(2).collect();
        assert_eq!(dirty.len(), lu.symbolic.partial_limit);
        lu.update(2, Some(&dirty[1..]), |s| {
            assert!(s >= 2 && (s / 2) % 2 == 0);
            values[s]
        })?;
        // At the cutoff, reload the complete CSC but only refactor changes.
        use std::sync::atomic::{AtomicUsize, Ordering};
        let reads = AtomicUsize::new(0);
        let last = dirty[dirty.len() - 1];
        values[a.col_ptr[last]] = 8.;
        lu.update(2, Some(&dirty), |s| {
            reads.fetch_add(1, Ordering::Relaxed);
            values[s]
        })?;
        assert_eq!(reads.into_inner(), values.len());
        assert_eq!(lu.stats.updated_columns, 2);
        assert!(lu.matches_unscaled(&values, 2));
        lu.update(3, Some(&[]), |_| panic!("read a clean column"))?;
        reference.factor(&values)?;
        for k in 0..a.n {
            assert!(super::super::same_stamp(
                lu.column(k).values,
                reference.column(k).values
            ));
        }
        let mut rhs = [0.7, -0.].repeat(321);
        let mut expected = rhs.clone();
        reference.solve(&mut expected, &mut vec![0.; a.n]);
        lu.solve(&mut rhs, &mut vec![0.; a.n]);
        assert!(super::super::same_stamp(&rhs, &expected));

        // A checkpoint after the input changed must retain the original
        // matching, not recompute the scales from the latest CSC.
        let mut out = crate::disk_io::Encoder(Vec::new());
        lu.save_retry(&mut out);
        let mut replay = HelixLu::from_newton_plan(plan.clone(), 1);
        replay.load_retry(&mut crate::disk_io::Decoder(&out.0))?;
        replay.factor(&values)?;
        assert!(replay.used_reduced_retry());
        assert_eq!(replay.symbolic.row_perm, lu.symbolic.row_perm);
        assert_eq!(replay.scale, lu.scale);
        assert!(replay.matches_unscaled(&values, 1));
        let mut actual = [0.7, -0.].repeat(321);
        replay.solve(&mut actual, &mut vec![0.; a.n]);
        assert!(super::super::same_stamp(&rhs, &actual));

        // The opposite matching is now required. The retry was consumed,
        // so GP takes over and the scaled plan can recover on a later stamp.
        let identity = [1., 0., 0., 1.].repeat(321);
        assert_eq!(lu.refactor(&identity)?, RefactorStatus::Repivoted);
        assert!(lu.fallback);
        let mut rhs = vec![0.75; a.n];
        lu.solve(&mut rhs, &mut vec![0.; a.n]);
        assert_eq!(rhs, vec![0.75; a.n]);
        lu.factor(&values)?;
        assert!(lu.is_compact() && !lu.fallback && lu.matches_unscaled(&values, 1));
        Ok(())
    }

    #[test]
    fn reduced_retry_equilibrates_even_when_matching_is_unchanged() -> Result<()> {
        let a = dense_blocks(std::iter::once(2));
        let plan = HelixLu::reduced_plan(&a)?;
        let values = [1., 20., 0.1, 100.];
        let mut lu = HelixLu::from_newton_plan(plan.clone(), 1);
        lu.factor(&values)?;
        assert!(Arc::ptr_eq(&lu.symbolic, &plan));
        assert!(lu.is_compact() && !lu.fallback && !lu.unit_scaling);
        assert_ne!(lu.row_scale, [1., 1.]);
        assert_ne!(lu.col_scale, [1., 1.]);
        let mut fresh = HelixLu::analyze(&a, &values, 1)?;
        fresh.factor(&values)?;
        let mut actual = [0.7, -0.3];
        let mut expected = actual;
        fresh.solve_transpose(&mut expected, &mut [0.; 2]);
        lu.solve_transpose(&mut actual, &mut [0.; 2]);
        assert!(super::super::same_stamp(&actual, &expected));
        Ok(())
    }

    #[test]
    fn compact_partial_diagnostics_follow_changed_pivots_across_words() -> Result<()> {
        let a = dense_blocks(std::iter::repeat_n(2, 33));
        let plan = HelixLu::newton_plan(&a)?;
        let mut lu = HelixLu::from_newton_plan(plan, 1);
        let mut values = [1., 0., 1., 1.].repeat(33);
        let edge = super::super::pivot_warning_threshold(a.n);
        values[0] = 0.25;
        values[1] = 1.;
        values[4] = 0.5;
        values[5] = 1.;
        values[131] = edge;
        lu.factor(&values)?;
        assert!(lu.rank_warning(a.n));
        assert_eq!(lu.stats.min_pivot_ratio, 0.25);
        // Raising the minimum of the first word must expose its runner-up.
        // The warning in the untouched last word is still active.
        values[0] = 2.;
        lu.update(1, Some(&[0]), |s| values[s])?;
        assert!(lu.rank_warning(a.n));
        assert_eq!(lu.stats.min_pivot_ratio, 0.5);
        values[131] = edge.next_up();
        lu.update(2, Some(&[65]), |s| values[s])?;
        assert!(!lu.rank_warning(a.n));
        assert!(lu.rank_warning(a.n + 1));
        assert_eq!(lu.stats.min_pivot_ratio, 0.5);

        // The Schur dimension can straddle the cached warning limit.
        // Check the exact comparison on both sides, then clear the bit.
        for n in [16_714, U16_SLOTS, U16_SLOTS + 1] {
            let edge = super::super::pivot_warning_threshold(n);
            for pivot in [edge, edge.next_up(), 1.] {
                values[131] = pivot;
                lu.update(1, Some(&[65]), |s| values[s])?;
                assert_eq!(lu.rank_warning(n), pivot <= edge);
                assert!(!lu.rank_warning(a.n));
            }
        }
        Ok(())
    }

    #[test]
    fn covered_writers_exclude_identical_columns_and_expire_on_stage_entry() -> Result<()> {
        let a = dense_blocks(std::iter::repeat_n(1, 128));
        let mut lu = HelixLu::from_newton_plan(HelixLu::newton_plan(&a)?, 1);
        let mut changes = JacobianChanges::default();
        let mut values = vec![1.; a.n];
        lu.factor(&values)?;
        changes.commit(&lu, 2.);
        values[63] = 3.;
        lu.update_active(&values, 1, &[1, 63, 64], &mut changes)?;
        assert_eq!(changes.columns, [63]);
        assert!(lu.matches_unscaled(&values, 1));
        changes.commit(&lu, 2.);
        values[0] = 4.;
        lu.update_active(&values, 0, &[], &mut changes)?;
        assert!(lu.matches_unscaled(&values, 1));
        Ok(())
    }

    #[test]
    fn dense_rhs_rejects_before_gathering_or_seeding_reach() -> Result<()> {
        let n = 1024;
        let a = dense_blocks(std::iter::repeat_n(1, n));
        let mut lu = HelixLu::from_newton_plan(HelixLu::newton_plan(&a)?, 1);
        lu.factor(&vec![1.; n])?;
        let mut reach = super::super::Reach::new(n);
        let mut work = vec![f64::NAN; n];
        assert!(!lu
            .symbolic
            .solve_plan
            .prepare(&lu, &vec![2.; n], &mut work, &mut reach));
        assert!(work.iter().all(|v| v.is_nan()));
        assert!(lu
            .symbolic
            .solve_plan
            .prepare(&lu, &vec![-0.; n], &mut work, &mut reach));
        assert!(work.iter().all(|v| v.to_bits() == (-0_f64).to_bits()));
        Ok(())
    }

    #[test]
    fn scaled_dense_rhs_rejects_early_unless_products_underflow() -> Result<()> {
        let n = 1024;
        let a = dense_blocks(std::iter::repeat_n(1, n));
        let mut lu = HelixLu::from_newton_plan(HelixLu::newton_plan(&a)?, 1);
        lu.factor(&vec![1.; n])?;
        lu.unit_scaling = false;
        let mut reach = super::super::Reach::new(n);
        for (scale, dense) in [(0.25, true), (2_f64.powi(-60), false)] {
            lu.row_scale.fill(scale);
            // The smaller scale rounds every product to a signed zero.
            let rhs: Vec<_> = (0..n)
                .map(|i| if i % 2 == 0 { 1e-310 } else { -1e-310 })
                .collect();
            let mut work = vec![f64::NAN; n];
            let plan = &lu.symbolic.solve_plan;
            assert_eq!(!plan.prepare(&lu, &rhs, &mut work, &mut reach), dense);
            if dense {
                assert!(work.iter().all(|v| v.is_nan()));
                continue;
            }
            assert!(work.iter().all(|v| *v == 0.));
            assert!(work.iter().any(|v| v.is_sign_negative()));
        }
        Ok(())
    }

    #[test]
    fn direct_dirty_bitmap_matches_full_refactor_zero_ulp() -> Result<()> {
        let a = dense_blocks(std::iter::repeat_n(3, 45));
        let plan = HelixLu::reduced_plan(&a)?;
        let mut base = vec![0.125; a.row_idx.len()];
        for j in 0..a.n {
            base[a.col_ptr[j] + j % 3] = 4.;
        }
        let mut next = base.clone();
        let mut mask = [0_u64; 3];
        for j in [0, 63, 64, 127, 134] {
            next[a.col_ptr[j]] = if j == 134 { -0. } else { 0.25 };
            mask[j / 64] |= 1 << (j % 64);
        }
        let mut reference = HelixLu::from_newton_plan(plan.clone(), 1);
        reference.factor(&base)?;
        reference.refactor(&next)?;
        let solve = |lu: &HelixLu| {
            let mut rhs: Vec<_> = (1..=a.n).map(|i| i as f64 / 7.).collect();
            lu.solve(&mut rhs, &mut vec![0.; a.n]);
            rhs
        };
        for workers in [1, 6, 12, 20] {
            let mut lu = HelixLu::from_newton_plan(plan.clone(), workers);
            let mut changes = JacobianChanges::default();
            lu.factor(&base)?;
            changes.commit(&lu, 2.);
            lu.update_jacobian_with_dirty_cols(2., &next, 0, &mask, &mut changes)?;
            assert_eq!(changes.columns, [0, 63, 64, 127, 134]);
            assert_eq!(factors(&lu), factors(&reference));
            assert!(super::super::same_stamp(&solve(&lu), &solve(&reference)));
            // Stale generation, changed coefficient, foreign symbolic plan,
            // and malformed coverage must all ignore a false clean bitmap.
            lu.update_jacobian_with_dirty_cols(2., &base, 1, &[0; 3], &mut changes)?;
            assert!(lu.matches_unscaled(&base, 1));
            changes.commit(&lu, 2.);
            lu.update_jacobian_with_dirty_cols(2_f64.next_up(), &next, 1, &[0; 3], &mut changes)?;
            assert!(lu.matches_unscaled(&next, 1));
            changes.commit(&lu, 2.);
            changes.symbolic = Some(HelixLu::newton_plan(&a)?);
            lu.update_jacobian_with_dirty_cols(2., &base, 1, &[0; 3], &mut changes)?;
            assert!(lu.matches_unscaled(&base, 1));
            changes.commit(&lu, 2.);
            lu.update_jacobian_with_dirty_cols(2., &next, 1, &[0; 2], &mut changes)?;
            assert!(lu.matches_unscaled(&next, 1));
        }
        Ok(())
    }

    #[test]
    fn committed_changes_require_current_generation_coefficient_and_symbolic() -> Result<()> {
        let a = dense_blocks(std::iter::repeat_n(1, 128));
        let mut lu = HelixLu::from_newton_plan(HelixLu::reduced_plan(&a)?, 1);
        let mut changes = JacobianChanges::default();
        let mut values = vec![2.; a.n];
        lu.factor(&values)?;
        changes.commit(&lu, 1.);
        lu.update_jacobian(1., &values, 0, &mut changes)?;
        assert_eq!(lu.stats.refactor_identity, 1);
        assert!(!changes.complete);
        values[64] = 3.;
        lu.update_jacobian(1., &values, 1, &mut changes)?;
        assert_eq!(changes.columns, [64]);
        assert_eq!(lu.stats.refactor_partial, 1);
        assert!(!changes.matches(&lu, 1., 1));
        values.fill(4.);
        lu.update_jacobian(1., &values, 1, &mut changes)?;
        assert!(lu.matches_unscaled(&values, 1));
        assert_eq!(lu.stats.refactor_full, 1);
        assert_eq!(lu.stats.refactor_calls, 3);
        changes.commit(&lu, 1.);
        assert!(!changes.matches(&lu, 2., 1));
        changes.symbolic = Some(HelixLu::newton_plan(&a)?);
        assert!(!changes.matches(&lu, 1., 1));
        values[127] = 7.;
        lu.update_jacobian(1., &values, 1, &mut changes)?;
        assert!(lu.matches_unscaled(&values, 1));
        changes.commit(&lu, 1.);
        lu.update_jacobian(1., &values, super::super::REPIVOT_ITER, &mut changes)?;
        assert_eq!(lu.stats.refactor_repivot, 1);
        assert_eq!(lu.stats.refactor_calls, 4);
        Ok(())
    }

    #[test]
    fn reduced_dirty_column_cutoff_is_exclusive_and_plan_local() -> Result<()> {
        for n in [4096, 4097] {
            let a = dense_blocks(std::iter::repeat_n(1, n));
            let reduced = HelixLu::reduced_plan(&a)?;
            let ordinary = HelixLu::newton_plan(&a)?;
            for (plan, limit) in [
                (reduced, if n <= 4096 { n / 2 } else { n / 4 }),
                (ordinary, n / 4),
            ] {
                let mut lu = HelixLu::from_newton_plan(plan, 1);
                let mut values = vec![1.; n];
                lu.factor(&values)?;
                let mut changed = Vec::new();
                values[..limit - 1].fill(1_f64.next_up());
                assert!(lu.changed_jacobian_columns(&values, 0, &mut changed, false));
                assert_eq!(changed.len(), limit - 1);
                values[n - 1] = 2.;
                assert!(!lu.changed_jacobian_columns(&values, 0, &mut changed, false));
            }
        }
        Ok(())
    }

    #[test]
    fn reduced_dirty_cutoff_follows_factor_layout_across_4096_rows() -> Result<()> {
        // Fill forces panels below 4096 rows and permits compact u32 above it.
        for (blocks, width, compact) in [(121, 33, false), (258, 16, true)] {
            let a = dense_blocks(std::iter::repeat_n(width, blocks));
            let plan = HelixLu::reduced_plan(&a)?;
            assert_eq!(plan.compact.is_some(), compact);
            assert_eq!(plan.partial_limit, if compact { a.n / 2 } else { a.n / 4 });
            let mut lu = HelixLu::from_newton_plan(plan, 20);
            if !compact {
                assert_eq!(lu.panel_workers(), 20);
            }
            let mut values = vec![0.; a.row_idx.len()];
            for j in 0..a.n {
                values[a.col_ptr[j] + j % width] = 1.;
            }
            lu.factor(&values)?;
            for j in 0..a.n / 3 {
                values[a.col_ptr[j] + j % width] = 2.;
            }
            assert_eq!(
                lu.changed_jacobian_columns(&values, 0, &mut Vec::new(), false),
                compact
            );
            let mut changes = JacobianChanges::default();
            changes.commit(&lu, 1.);
            lu.update_jacobian(1., &values, 0, &mut changes)?;
            let mut rhs = vec![1.; a.n];
            lu.solve(&mut rhs, &mut vec![0.; a.n]);
            assert!(rhs[..a.n / 3].iter().all(|&x| x == 0.5));
            assert!(rhs[a.n / 3..].iter().all(|&x| x == 1.));
        }
        Ok(())
    }

    #[test]
    fn inverse_norm_follows_numeric_generation_and_original_units() -> Result<()> {
        let a = dense_blocks([1, 1].into_iter());
        let mut lu = HelixLu::analyze(&a, &[2., 4.], 1)?;
        lu.factor(&[2., 4.])?;
        assert_eq!(lu.estimate_kappa_1(&[2., 4.]), 2.);
        assert_eq!(lu.inverse_norm.get(), Some(&0.5));
        lu.set_workers(20);
        lu.refactor(&[2., 4.])?;
        assert_eq!(lu.inverse_norm.get(), Some(&0.5));
        // The matrix norm is still computed from the caller's values.
        assert_eq!(lu.estimate_kappa_1(&[2., 8.]), 4.);
        lu.refactor(&[1., 4.])?;
        assert!(lu.inverse_norm.get().is_none());
        assert_eq!(lu.estimate_kappa_1(&[1., 4.]), 4.);
        assert!(lu.update_linear(&[4., 8.], None)?);
        assert!(lu.inverse_norm.get().is_none());
        assert_eq!(lu.estimate_kappa_1(&[4., 8.]), 2.);
        assert!(lu.refactor(&[0., 8.]).is_err());
        assert!(lu.inverse_norm.get().is_none());
        Ok(())
    }

    #[test]
    fn reduced_refactor_reaches_only_changed_lower_descendants() -> Result<()> {
        // Cross both the 64-pivot and 4096-pivot mask boundaries inside
        // one dense block. The wider case uses the panel schedule.
        for blocks in [257, 513] {
            let a = dense_blocks(std::iter::once(1).chain(std::iter::repeat_n(16, blocks)));
            let plan = HelixLu::reduced_plan(&a)?;
            assert_eq!(plan.compact.is_some(), blocks == 257);
            let mut initial = vec![0.; a.row_idx.len()];
            for j in 0..a.n {
                for s in a.column(j) {
                    initial[s] = if j == a.row_idx[s] { 8. } else { -0.03125 };
                }
            }
            let k = 4095;
            let j = plan.perm[k];
            let diag = a
                .column(j)
                .find(|&s| a.row_idx[s] == plan.row_perm[k])
                .unwrap();
            let mut cold = HelixLu::from_newton_plan(plan.clone(), 1);
            for workers in [1, 12, 20] {
                let mut warm = HelixLu::from_newton_plan(plan.clone(), workers);
                let mut values = initial.clone();
                warm.factor(&values)?;
                for (step, expected) in [0, 2, 1, 0].into_iter().enumerate() {
                    if step == 1 {
                        values[diag] += 0.5;
                    } else if step == 2 {
                        for v in &mut values[a.column(j)] {
                            *v *= 2.;
                        }
                    }
                    let before = warm.stats.updated_columns;
                    assert_eq!(warm.refactor(&values)?, RefactorStatus::Reused);
                    assert_eq!(warm.stats.updated_columns - before, expected);
                    cold.factor(&values)?;
                    for p in 0..a.n {
                        assert!(super::super::same_stamp(
                            warm.column(p).values,
                            cold.column(p).values
                        ));
                    }
                    assert_eq!(
                        warm.stats.min_pivot_ratio.to_bits(),
                        cold.stats.min_pivot_ratio.to_bits()
                    );
                    assert_eq!(warm.rank_warning(a.n), cold.rank_warning(a.n));
                    let solve = |lu: &HelixLu| {
                        let mut x = vec![-0.; a.n];
                        x[plan.row_perm[k]] = 0.7;
                        lu.solve(&mut x, &mut vec![0.; a.n]);
                        x
                    };
                    assert!(super::super::same_stamp(&solve(&warm), &solve(&cold)));
                }
            }
        }
        Ok(())
    }

    #[test]
    fn reduced_dirty_hint_checks_chords_and_passive_changes_zero_ulp() -> Result<()> {
        for (width, blocks) in [(4, 33), (33, 121)] {
            let a = dense_blocks(std::iter::repeat_n(width, blocks));
            let plan = HelixLu::reduced_plan(&a)?;
            let mut values = vec![0.; a.row_idx.len()];
            let mut mask = vec![0u64; a.n.div_ceil(64)];
            for j in 0..a.n {
                values[a.col_ptr[j] + j % width] = 2.;
                if j % 3 == 0 {
                    mask[j / 64] |= 1 << (j % 64);
                }
            }
            let mut next = values.clone();
            for j in (0..a.n).step_by(3) {
                next[a.col_ptr[j] + j % width] = 3.;
            }
            // The last scatter can agree with a skipped chord and still
            // differ from the LU, even in a column with no device activity.
            next[a.col_ptr[65]] = -0.;
            next[a.col_ptr[a.n - 1] + width - 1] = 2_f64.next_up();
            let mut cold = HelixLu::from_newton_plan(plan.clone(), 1);
            cold.factor(&next)?;
            let solve = |lu: &HelixLu| {
                let mut rhs = vec![0.7; a.n];
                lu.solve(&mut rhs, &mut vec![0.; a.n]);
                rhs
            };
            for workers in [1, 12, 20] {
                let mut lu = HelixLu::from_newton_plan(plan.clone(), workers);
                lu.factor(&values)?;
                let mut changes = JacobianChanges::default();
                changes.commit(&lu, 1.);
                changes
                    .columns
                    .extend((0..a.n).filter(|&j| mask[j / 64] & (1 << (j % 64)) != 0));
                lu.update_jacobian(1., &next, 1, &mut changes)?;
                assert!(changes.columns.contains(&65));
                assert!(lu.matches_unscaled(&next, 1));
                assert_eq!(factors(&lu), factors(&cold));
                assert!(super::super::same_stamp(&solve(&lu), &solve(&cold)));
                let generation = lu.factor_gen();
                changes.commit(&lu, 1.);
                changes.columns.clear();
                lu.update_jacobian(1., &next, 2, &mut changes)?;
                assert!(changes.columns.is_empty());
                assert_eq!(lu.factor_gen(), generation);
                assert!(lu.same_static_input());
            }
        }
        Ok(())
    }

    #[test]
    fn reduced_partial_refactor_matches_cold_factors_and_solves() -> Result<()> {
        // Exercise both compact masks and panels just below their cutoffs.
        for n in [64, 65, 98] {
            let a = dense_blocks([n].into_iter());
            let plan = HelixLu::reduced_plan(&a)?;
            let count = plan.partial_limit - 1;
            let columns: Vec<_> = (0..count).collect();
            let mut values: Vec<_> = (0..n * n)
                .map(|s| if s / n == s % n { 8. } else { -0.03125 })
                .collect();
            values[n - 1] = 0.;
            let mut next = values.clone();
            next[n - 1] = -0.;
            for j in 1..count {
                next[j * n + j] = 8_f64.next_up();
            }
            let solve = |lu: &HelixLu| {
                let mut rhs = vec![0.7; n];
                rhs[1] = -0.;
                lu.solve(&mut rhs, &mut vec![0.; n]);
                rhs.into_iter().map(f64::to_bits).collect::<Vec<_>>()
            };
            let mut cold = HelixLu::from_newton_plan(plan.clone(), 1);
            cold.factor(&next)?;
            for workers in [1, 12, 20] {
                let mut warm = HelixLu::from_newton_plan(plan.clone(), workers);
                warm.factor(&values)?;
                let mut changes = JacobianChanges::default();
                changes.commit(&warm, 1.);
                warm.update_jacobian(1., &next, 0, &mut changes)?;
                assert_eq!(changes.columns, columns);
                assert!(warm.matches_unscaled(&next, 0));
                for k in 0..n {
                    assert!(super::super::same_stamp(
                        warm.column(k).values,
                        cold.column(k).values
                    ));
                }
                assert_eq!(solve(&warm), solve(&cold));
                // A certified list below the limit must avoid all clean reads.
                warm.update(1, Some(&columns), |s| {
                    assert!(s < count * n);
                    values[s]
                })?;
                warm.update(0, None, |s| next[s])?;
                assert_eq!(solve(&warm), solve(&cold));
            }
        }
        Ok(())
    }

    #[test]
    fn compact_sweep_refreshes_off_block_only_changes() -> Result<()> {
        let mut a = dense_blocks(std::iter::repeat_n(2, 321));
        let j = a.n - 1;
        let slot = a.col_ptr[j];
        a.row_idx.insert(slot, 0);
        a.col_ptr[a.n] += 1;
        let mut values = [2., 0., 0., 2.].repeat(321);
        values.insert(slot, 1.);
        let plan = HelixLu::reduced_plan(&a)?;
        let mut lu = HelixLu::from_newton_plan(plan, 4);
        lu.factor(&values)?;
        assert!(lu.compact_solve().unwrap().has_sweep());
        for v in [1., -0.5, 2., -0., 0.125] {
            values[slot] = v;
            lu.update(1, Some(&[j]), |s| values[s])?;
            let mut x = vec![2.; a.n];
            lu.solve(&mut x, &mut vec![0.; a.n]);
            assert_eq!(x[0].to_bits(), ((2. - v) / 2.).to_bits());
            assert!(x[1..].iter().all(|&x| x == 1.));
        }
        Ok(())
    }

    #[test]
    fn compact_schur_sweeps_match_scalar_updates_across_gaps_and_cancellation() -> Result<()> {
        // A sparse chain feeds a dense boundary. An earlier singleton
        // receives off-block contributions from multiple boundary pivots.
        let n = 642;
        let mut a = CscPattern {
            n,
            col_ptr: vec![0],
            row_idx: Vec::new(),
        };
        let mut values = Vec::new();
        for j in 0..n {
            for i in 0..n {
                if i == j
                    || (i == 0 && j >= n - 47)
                    || (i.min(j) > 0
                        && (i.abs_diff(j) <= 2 || i.min(j) >= n - 47 || i.max(j) == n - 1))
                {
                    a.row_idx.push(i);
                    values.push(if i == j {
                        9. + (j % 7) as f64
                    } else {
                        -0.003 * ((i + j) % 11) as f64
                    });
                }
            }
            a.col_ptr.push(values.len());
        }
        let plan = HelixLu::reduced_plan(&a)?;
        let mut lu = HelixLu::from_newton_plan(plan.clone(), 8);
        lu.factor(&values)?;
        let factor = lu.compact_solve().unwrap();
        assert!(factor.has_sweep() && plan.off_count > 0);
        let k = plan.root.start;
        assert!(plan.root.len() >= 47);
        let first = factor.lower(k).next().unwrap();
        assert_eq!(first.0, k + 1);
        let mut rhs = vec![-0.; n];
        rhs[plan.row_perm[k]] = 1.;
        for v in [
            first.1,
            0.3,
            f64::INFINITY,
            f64::from_bits(0xfff8_0000_0000_0042),
        ] {
            // The first case cancels the second pivot exactly. Its L
            // updates must be skipped, including signed-zero destinations.
            rhs[plan.row_perm[k + 1]] = v;
            let mut reference = vec![0.; n];
            serial(
                &lu,
                &plan.block_ends,
                &rhs,
                &mut reference,
                |j| factor.lower(j),
                |j| factor.upper(j),
            );
            let mut work = vec![f64::NAN; n];
            lu.substitute(&rhs, &mut work);
            assert!(super::super::same_stamp(&work, &reference));
        }
        Ok(())
    }

    #[test]
    fn compact_condensed_block_matches_panels_and_gp_at_zero_ulp() -> Result<()> {
        // A dense Schur block generates one product for each lower slot
        // in every later column. The next larger block exceeds 32 * fill.
        const N: usize = 97;
        let a = dense_blocks([N].into_iter());
        let products: usize = (1..N).map(|i| i * i).sum();
        assert!(products > 8 * a.row_idx.len());
        assert!(products <= 32 * N * N);
        let over = dense_blocks([N + 1].into_iter());
        assert!(HelixLu::reduced_plan(&over)?.compact.is_none());

        let plan = HelixLu::reduced_plan(&a)?;
        let first = plan.perm[0];
        let last_lower = a.col_ptr[first] + plan.row_perm[N - 1];
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        for workers in [1, 12, 20] {
            let mut compact = HelixLu::from_newton_plan(plan.clone(), workers);
            assert!(compact.is_compact());
            let mut panels = HelixLu::from_newton_plan(plan.clone(), workers);
            panels.compact = None;
            panels.levels = plan.new_panels();
            let mut gp = GpLu::analyze(&a)?;
            let mut values: Vec<_> = (0..N * N)
                .map(|s| {
                    if s / N == s % N {
                        8.
                    } else {
                        -0.013 * (1 + s % 7) as f64
                    }
                })
                .collect();
            values[last_lower] = -0.;
            for step in 0..3 {
                if step == 1 {
                    for v in &mut values[a.column(first)] {
                        *v *= 2.;
                    }
                } else if step == 2 {
                    values[last_lower] = 0.;
                }
                for lu in [&mut compact, &mut panels] {
                    let before = lu.stats.updated_columns;
                    lu.update(step, Some(&[first]), |s| values[s])?;
                    assert!(!lu.fallback);
                    if step != 0 {
                        let expected = if step == 1 { 1 } else { N as u64 };
                        assert_eq!(lu.stats.updated_columns - before, expected);
                    }
                }
                assert_eq!(
                    compact.column(0).values[N - 1].to_bits(),
                    values[last_lower].to_bits()
                );
                for k in 0..N {
                    assert_eq!(
                        bits(compact.column(k).values),
                        bits(panels.column(k).values)
                    );
                }
                gp.factor(&values)?;
                let mut reference: Vec<_> = (0..N).map(|i| 0.17 * i as f64 - 2.).collect();
                let mut rhs = reference.clone();
                gp.solve(&mut reference, &mut [0.; N]);
                compact.solve(&mut rhs, &mut [0.; N]);
                assert_eq!(bits(&rhs), bits(&reference));
            }
        }
        Ok(())
    }

    #[test]
    fn compact_u32_pivot_fallback_matches_gp_and_recovers() -> Result<()> {
        // The final block starts at slot 65536. Fail its first static
        // pivot while leaving a nonzero row available to GP.
        let a = dense_blocks(std::iter::repeat_n(16, 257));
        let plan = HelixLu::newton_plan(&a)?;
        assert!(plan.compact.as_ref().unwrap().uses_u32());
        let k = a.n - 16;
        let pivot = a.col_ptr[plan.perm[k]] + plan.row_perm[k] % 16;
        let mut values: Vec<_> = (0..a.n)
            .flat_map(|j| (0..16).map(move |i| if j % 16 == i { 4. } else { -0.125 }))
            .collect();
        let mut gp = GpLu::analyze(&a)?;
        for workers in [1, 20] {
            let mut lu = HelixLu::from_newton_plan(plan.clone(), workers);
            assert!(lu.is_compact());
            lu.factor(&values)?;
            assert!(!lu.fallback);
            values[pivot] = -0.;
            assert_eq!(lu.refactor(&values)?, RefactorStatus::Repivoted);
            assert!(lu.fallback);
            assert!(lu.compact.is_none() && lu.is_compact());
            gp.factor(&values)?;
            for transpose in [false, true] {
                let mut rhs = [0.7, -0., 0.125, -1.].repeat(a.n / 4);
                let mut reference = rhs.clone();
                let mut work = vec![0.; a.n];
                if transpose {
                    gp.solve_transpose(&mut reference, &mut work);
                    lu.solve_transpose(&mut rhs, &mut work);
                } else {
                    gp.solve(&mut reference, &mut work);
                    lu.solve(&mut rhs, &mut work);
                }
                assert!(super::super::same_stamp(&rhs, &reference));
            }
            values[pivot] = 4.;
            lu.factor(&values)?;
            assert!(lu.is_compact() && !lu.fallback);
        }
        Ok(())
    }

    // Each source feeds every long row and, optionally, one short row.
    // Alternating signs and non-unit column scales make the sum order visible.
    fn fan_in_factor(terms: usize, long: usize, short: usize) -> Result<HelixLu> {
        let first = long + short;
        let n = first + terms;
        let mut a = CscPattern {
            n,
            col_ptr: vec![0],
            row_idx: Vec::new(),
        };
        let mut values = Vec::new();
        for j in 0..n {
            if j >= first {
                for i in 0..long {
                    a.row_idx.push(i);
                    values.push(if (i + j) % 2 == 0 { 0.071 } else { -0.071 });
                }
                if short != 0 {
                    a.row_idx.push(long + j % short);
                    values.push(0.13);
                }
            }
            a.row_idx.push(j);
            values.push(2. + (j % 7) as f64);
            if j == 0 && short != 0 {
                // Feed the first long row's solution into a later BTF level.
                a.row_idx.push(long);
                values.push(-0.19);
            }
            a.col_ptr.push(values.len());
        }
        let mut lu = HelixLu::analyze(&a, &values, 1)?;
        lu.factor(&values)?;
        assert!(!lu.fallback);
        Ok(lu)
    }

    #[test]
    fn solve_many_fan_in_matches_scalar_bits() -> Result<()> {
        fn check<const N: usize>(lu: &HelixLu, input: &[Vec<f64>; N], scalar: &[Vec<f64>]) {
            let mut batch = input.clone();
            let mut work = vec![[f64::NAN; N]; input[0].len()];
            lu.solve_many(&mut batch.each_mut().map(Vec::as_mut_slice), &mut work);
            for r in 0..N {
                for (i, (&x, &y)) in batch[r].iter().zip(&scalar[r]).enumerate() {
                    assert_eq!(x.to_bits(), y.to_bits(), "N={N}, rhs={r}, row={i}");
                }
            }
            // A scalar fallback would leave all but the first n words untouched.
            assert!(work.iter().flatten().all(|v| v.is_finite()));
        }

        for (terms, long, short, segments) in [
            (2047, 1, 4, 0),
            (2048, 1, 4, 8),
            (2049, 1, 4, 9),
            (5001, 1, 4, 20),
            // Cross both the solve and level cutoffs for eight reduction workers.
            (8193, 8, 1025, 264),
        ] {
            let mut lu = fan_in_factor(terms, long, short)?;
            assert_eq!(lu.symbolic.solve_plan.segment_count(), segments);
            let n = lu.symbolic.perm.len();
            let input = [
                vec![-0.; n],
                vec![1.13; n],
                (0..n).map(|i| [1e15, 1e15, 0.1, -0.][i % 4]).collect(),
                (0..n).map(|i| (i % 23) as f64 - 11.).collect(),
            ];
            let mut work = vec![0.; n];
            let mut baseline = None;
            for workers in [1, 4, 8] {
                lu.set_workers(workers);
                if long == 8 {
                    assert_eq!(lu.solve_workers(), workers);
                }
                let mut scalar = input.clone();
                for b in &mut scalar {
                    lu.solve(b, &mut work);
                }
                assert!(scalar[0].iter().all(|v| v.to_bits() == (-0_f64).to_bits()));
                let reference = baseline.get_or_insert_with(|| scalar.clone());
                for (x, y) in scalar.iter().zip(reference) {
                    assert!(super::super::same_stamp(x, y));
                }
                check(&lu, &input, &scalar);
                check(&lu, input.first_chunk::<2>().unwrap(), &scalar);
            }
        }
        Ok(())
    }

    #[test]
    #[ignore = "release microbenchmark"]
    fn bench_solve_many_segmented() -> Result<()> {
        use std::{hint::black_box, time::Instant};

        let lu = fan_in_factor(4096, 1, 0)?;
        let n = lu.symbolic.perm.len();
        let input = [0.7, -1.2, 0.13, 1.1].map(|v| vec![v; n]);
        let mut x = input.clone();
        let mut work = vec![[0.; 4]; n];
        let mut measure = |batch| {
            let start = Instant::now();
            for _ in 0..256 {
                x.clone_from(&input);
                if batch {
                    lu.solve_many(&mut x.each_mut().map(Vec::as_mut_slice), &mut work);
                } else {
                    for b in &mut x {
                        lu.solve(b, &mut work.as_flattened_mut()[..n]);
                    }
                }
                black_box(&x);
            }
            start.elapsed().as_secs_f64() / 256.
        };
        measure(true);
        let mut times = [(); 9].map(|_| (measure(false), measure(true)));
        times.sort_by(|a, b| (a.0 / a.1).total_cmp(&(b.0 / b.1)));
        let (single, batch) = times[4];
        eprintln!(
            "4 scalar {single:.3e}s, batched {batch:.3e}s, {:.2}x",
            single / batch
        );
        Ok(())
    }

    #[test]
    fn compact_last_slot_and_off_block_reductions_match_panel_bits() -> Result<()> {
        check_compact_last_slot(4096, 65_536, false)
    }

    #[test]
    fn compact_u32_last_slot_matches_panel_bits_at_one_and_twenty_threads() -> Result<()> {
        check_compact_last_slot(8192, 131_072, true)
    }

    fn check_compact_last_slot(n: usize, fill: usize, wide: bool) -> Result<()> {
        // Full 16x16 blocks reach the last destination slot. Spread the
        // couplings across rows or make one segmented reduction.
        for segmented in [false, true] {
            let mut a = CscPattern {
                n,
                col_ptr: vec![0],
                row_idx: Vec::new(),
            };
            let mut stamp = Vec::new();
            for j in 0..n {
                if j >= n / 2 {
                    a.row_idx.push(if segmented { 0 } else { j % 16 });
                    stamp.push(-0.007);
                }
                let first = j / 16 * 16;
                for i in first..first + 16 {
                    a.row_idx.push(i);
                    stamp.push(if i == j { 8. } else { -0.01 });
                }
                a.col_ptr.push(stamp.len());
            }
            let plan = HelixLu::reduced_plan(&a)?;
            let (l, u) = plan.static_sizes;
            assert_eq!(l + u - n, fill);
            assert_eq!(plan.off_count, n / 2);
            assert_eq!(plan.compact.as_ref().unwrap().uses_u32(), wide);
            assert_eq!(
                HelixLu::newton_plan(&a)?
                    .compact
                    .as_ref()
                    .unwrap()
                    .uses_u32(),
                wide
            );
            let run = |workers, compact: bool| -> Result<_> {
                let mut lu = HelixLu::from_newton_plan(plan.clone(), workers);
                assert!(lu.is_compact());
                assert_eq!(lu.panel_workers(), if wide { workers } else { 1 });
                assert_eq!(lu.compact_solve().is_none(), segmented);
                if !compact {
                    lu.compact = None;
                    lu.levels = plan.new_panels();
                }
                let mut values = stamp.clone();
                let j = plan.perm[n - 16];
                let last = a
                    .column(j)
                    .find(|&s| a.row_idx[s] == plan.row_perm[n - 1])
                    .unwrap();
                values[last] = -0.;
                lu.factor(&values)?;
                let mut bits = Vec::new();
                for (iter, count) in [(1, 1), (2, 16)] {
                    // Rescaling leaves all 15 multipliers unchanged. A
                    // sign change in the very last one must propagate.
                    if iter == 1 {
                        for v in &mut values[a.column(j)] {
                            *v *= 2.;
                        }
                    } else {
                        values[last] = 0.;
                    }
                    let before = lu.stats.updated_columns;
                    lu.update(iter, Some(&[j]), |s| values[s])?;
                    assert!(!lu.fallback);
                    assert_eq!(lu.stats.updated_columns - before, count);
                    for k in 0..n {
                        bits.extend(lu.column(k).values.iter().map(|v| v.to_bits()));
                    }
                    let mut rhs = [0.7, -0., 1.1, -0.2].repeat(n / 4);
                    let mut batch = [rhs.clone(), vec![-0.; n]];
                    lu.solve_many(
                        &mut batch.each_mut().map(Vec::as_mut_slice),
                        &mut vec![[0.; 2]; n],
                    );
                    lu.solve(&mut rhs, &mut vec![0.; n]);
                    assert!(super::super::same_stamp(&batch[0], &rhs));
                    let mut zeros = vec![-0.; n];
                    lu.solve(&mut zeros, &mut vec![0.; n]);
                    assert!(super::super::same_stamp(&batch[1], &zeros));
                    bits.extend(rhs.into_iter().map(f64::to_bits));
                }
                Ok(bits)
            };
            let reference = run(1, false)?;
            assert_eq!(reference, run(12, false)?);
            assert_eq!(reference, run(20, false)?);
            for workers in [1, 12, 20] {
                assert_eq!(reference, run(workers, true)?);
            }
        }
        Ok(())
    }

    #[test]
    fn one_slot_over_compact_limit_uses_parallel_panels() -> Result<()> {
        // 509 * 16² + 20² + 12² + 15² = 131,073, with n still below 8192.
        let a = dense_blocks(std::iter::repeat_n(16, 509).chain([20, 12, 15]));
        let plan = HelixLu::reduced_plan(&a)?;
        let (l, u) = plan.static_sizes;
        assert_eq!(l + u - a.n, 131_073);
        assert!(plan.compact.is_none());
        assert!(CompactPattern::new(&plan.perm, l + u - a.n, |k| {
            let (l, p) = plan.position[k];
            let panel = &plan.levels[l][p / WIDTH];
            (panel.column(p % WIDTH), panel.sources(p % WIDTH))
        })
        .is_none());
        assert_eq!(HelixLu::from_newton_plan(plan, 20).panel_workers(), 20);
        Ok(())
    }

    #[test]
    fn compact_u32_starts_at_65537_and_stops_at_dimension_8192() -> Result<()> {
        let a = dense_blocks(std::iter::repeat_n(16, 253).chain([20, 12, 15]));
        let plan = HelixLu::reduced_plan(&a)?;
        let (l, u) = plan.static_sizes;
        assert_eq!(l + u - a.n, 65_537);
        assert!(plan.compact.as_ref().unwrap().uses_u32());
        let a = dense_blocks(std::iter::repeat_n(16, 511).chain([15, 2]));
        assert_eq!(a.n, 8193);
        let plan = HelixLu::reduced_plan(&a)?;
        let (l, u) = plan.static_sizes;
        assert!((65_537..=131_072).contains(&(l + u - a.n)));
        assert!(plan.compact.is_none());
        Ok(())
    }

    #[test]
    fn reduced_wide_factor_matches_panel_bits() -> Result<()> {
        for n in [644, 3073, 4096] {
            check_reduced_wide_factor(n)?;
        }
        Ok(())
    }

    fn check_reduced_wide_factor(n: usize) -> Result<()> {
        // A shared rail gives one wide level and one final pivot.
        let mut a = CscPattern {
            n,
            col_ptr: vec![0],
            row_idx: Vec::new(),
        };
        let mut values = Vec::new();
        for i in 0..n - 1 {
            a.row_idx.extend([i, n - 1]);
            values.extend([2. + (i % 5) as f64, -0.25]);
            a.col_ptr.push(values.len());
        }
        a.row_idx.extend(0..n);
        values.extend(vec![-0.125; n - 1]);
        values.push(n as f64);
        a.col_ptr.push(values.len());
        // Force the panel reference now that ordinary wide factors also fit.
        let mut panel = Symbolic::build(&a, &super::super::matching(&a)?);
        panel.compact = None;
        let panel = Arc::new(panel);
        let reduced = HelixLu::reduced_plan(&a)?;
        if n == 4096 {
            assert!(reduced.branches.is_some());
        }
        assert!(reduced.compact.is_some());
        let run = |plan, workers| -> Result<_> {
            let mut lu = HelixLu::from_newton_plan(plan, workers);
            let mut stamp = values.clone();
            let mut work = vec![0.; n];
            let mut bits = Vec::new();
            // Scale a leaf and its coupling together. The large rail
            // column only needs updating when the multiplier bits change.
            for (iter, v) in [-0.25, -0., 0., -0.125, -0.125, -0.25]
                .into_iter()
                .enumerate()
            {
                if iter == 5 {
                    stamp[126] *= 2.;
                }
                stamp[127] = v;
                let before = lu.stats.updated_columns;
                lu.update(iter, None, |s| stamp[s])?;
                assert!(!lu.fallback);
                if matches!(iter, 1..=3 | 5) {
                    assert_eq!(
                        lu.stats.updated_columns - before,
                        if iter == 5 { 1 } else { 2 }
                    );
                }
                for k in 0..n {
                    bits.extend(lu.column(k).values.iter().map(|x| x.to_bits()));
                }
                let mut rhs = vec![-0.; n];
                if iter != 0 {
                    rhs[63] = 0.8;
                }
                lu.solve(&mut rhs, &mut work);
                bits.extend(rhs.into_iter().map(f64::to_bits));
            }
            Ok(bits)
        };
        let reference = run(panel.clone(), 1)?;
        assert_eq!(reference, run(panel, 20)?);
        for workers in [1, 20] {
            assert_eq!(reference, run(reduced.clone(), workers)?);
        }
        Ok(())
    }

    #[test]
    fn two_rail_refactors_stop_at_identical_multipliers_but_propagate_zero_signs() -> Result<()> {
        // Three-column blocks exercise both compact flag representations
        // and wide panel levels. Scaling one column per block exceeds the
        // sparse queue cutoff. The next two updates use just one column.
        for n in [63, 66, 3072, 6144] {
            let pattern = CscPattern {
                n,
                col_ptr: (0..=n).map(|j| 3 * j).collect(),
                row_idx: (0..n).flat_map(|j| (j / 3 * 3)..(j / 3 * 3 + 3)).collect(),
            };
            let plan = HelixLu::newton_plan(&pattern)?;
            assert_eq!(plan.compact.is_some(), n <= 4096);
            let mut fresh = HelixLu::from_newton_plan(plan.clone(), 1);
            let mut stamp = vec![0.; 3 * n];
            let slot = |i: usize, j: usize| 3 * plan.perm[j] + plan.row_perm[i] % 3;
            for workers in [1, 20] {
                let mut lu = HelixLu::from_newton_plan(plan.clone(), workers);
                for k in (0..n).step_by(3) {
                    for (j, col) in [[4., -1., -0.], [1., 4., -0.], [1., 1., 4.]]
                        .iter()
                        .enumerate()
                    {
                        for (i, &v) in col.iter().enumerate() {
                            stamp[slot(k + i, k + j)] = v;
                        }
                    }
                }
                lu.factor(&stamp)?;
                for j in plan.perm.iter().step_by(3) {
                    for v in &mut stamp[pattern.column(*j)] {
                        *v *= 2.;
                    }
                }
                lu.update(0, None, |s| stamp[s])?;
                assert_eq!(lu.stats.updated_columns, (n / 3) as u64);
                let k = n - 3;
                for (step, zero, count) in [(1, -0., 1), (2, 0., 3)] {
                    let j = plan.perm[k];
                    stamp[slot(k, k)] *= 2.;
                    stamp[slot(k + 1, k)] *= 2.;
                    stamp[slot(k + 2, k)] = zero;
                    let before = lu.stats.updated_columns;
                    lu.update(step, Some(&[j]), |s| stamp[s])?;
                    assert_eq!(lu.stats.updated_columns - before, count);
                    fresh.factor(&stamp)?;
                    for i in 0..n {
                        let bits = |f: &HelixLu| {
                            f.column(i)
                                .values
                                .iter()
                                .map(|v| v.to_bits())
                                .collect::<Vec<_>>()
                        };
                        assert_eq!(bits(&lu), bits(&fresh));
                    }
                    let solve = |f: &HelixLu| {
                        let mut b = [1., -0., 0.25].repeat(n / 3);
                        f.solve(&mut b, &mut vec![0.; n]);
                        b.into_iter().map(f64::to_bits).collect::<Vec<_>>()
                    };
                    assert_eq!(solve(&lu), solve(&fresh));
                }
            }
        }
        Ok(())
    }

    #[test]
    fn compact_refactors_and_solves_match_panels_bit_for_bit() {
        // Two irreducible blocks with cross-block couplings, fill, signed
        // zero RHS entries and a changing column at the mask boundary.
        for n in [8, 35, 64, 65, 209] {
            let mut pattern = CscPattern {
                n,
                col_ptr: vec![0],
                row_idx: Vec::new(),
            };
            let mut a = Vec::new();
            for j in 0..n {
                let first = if j < n / 2 { 0 } else { n / 2 };
                let end = if j < n / 2 { n / 2 } else { n };
                for i in 0..end {
                    if i == j
                        || (i >= first && (i.abs_diff(j) == 1 || i.abs_diff(j) == 3))
                        || (i == j % 3 && first != 0)
                    {
                        pattern.row_idx.push(i);
                        a.push(if i == j {
                            7. + (i % 5) as f64
                        } else {
                            // Bound the branch weight as the fixture grows.
                            -0.013 * ((i + j) % 128 + 1) as f64
                        });
                    }
                }
                pattern.col_ptr.push(a.len());
            }
            let mut compact = HelixLu::analyze(&pattern, &a, 1).unwrap();
            let mut panels = HelixLu::analyze(&pattern, &a, 20).unwrap();
            assert!(compact.compact.is_some());
            panels.compact = None;
            panels.levels = panels.symbolic.new_panels();
            for step in 0..12 {
                let j = if step == 2 { n - 1 } else { 7 * step % n };
                let s = if step % 3 == 0 {
                    pattern.col_ptr[j]
                } else {
                    pattern
                        .column(j)
                        .find(|&s| pattern.row_idx[s] == j)
                        .unwrap()
                };
                a[s] += 0.003;
                let cols = [j];
                let subset = (step % 2 == 0).then_some(cols.as_slice());
                for f in [&mut compact, &mut panels] {
                    f.update(step % 5, subset, |s| a[s]).unwrap();
                    assert!(!f.fallback);
                }
                let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
                for k in 0..n {
                    assert_eq!(
                        bits(compact.column(k).values),
                        bits(panels.column(k).values)
                    );
                }
                assert_eq!(
                    compact.stats().min_pivot_ratio,
                    panels.stats().min_pivot_ratio
                );
                assert_eq!(compact.rank_warning(n), panels.rank_warning(n));
                for transpose in [false, true] {
                    let solve = |f: &HelixLu| {
                        let mut rhs: Vec<_> = (0..n)
                            .map(|i| if i % 5 == 0 { -0. } else { (i + step) as f64 })
                            .collect();
                        let mut work = vec![0.; n];
                        if transpose {
                            f.solve_transpose(&mut rhs, &mut work);
                        } else {
                            f.solve(&mut rhs, &mut work);
                        }
                        bits(&rhs)
                    };
                    assert_eq!(solve(&compact), solve(&panels));
                }
            }
        }
    }

    #[test]
    fn coupled_singletons_preserve_pivot_boundary_and_solution_bits() -> Result<()> {
        // Each 2x2 block is followed by two singletons matched to swapped
        // rows. Both singleton columns also carry an off-block coupling.
        for n in [8, 68, 1024, 4100] {
            let pattern = CscPattern {
                n,
                col_ptr: (0..=n).map(|j| 2 * j).collect(),
                row_idx: (0..n)
                    .step_by(4)
                    .flat_map(|i| [0, 1, 0, 1, 1, 3, 2, 3].map(|r| i + r))
                    .collect(),
            };
            let run = |workers| -> Result<_> {
                let limit = 0.1_f64 * 43.;
                let mut a = [limit, -43., 1., 4., -0.5, -3., 5., 0.25].repeat(n / 4);
                let mut lu = HelixLu::analyze_pattern(&pattern, None, workers)?;
                if n > 4096 {
                    assert!(lu.levels[0].len() >= 20);
                } else {
                    assert!(lu.is_compact());
                }
                lu.factor(&a)?;
                assert_eq!(lu.stats.nnz_off_block, n / 2);
                assert_eq!(lu.stats.min_pivot_ratio.to_bits(), (limit / 43.).to_bits());

                a[2 * n - 2] = -2.5;
                lu.update(1, Some(&[n - 1]), |s| a[s])?;
                assert_eq!(lu.stats.updated_columns, 1);
                assert_eq!(lu.column(n - 1).values, &[-2.5]);
                let mut matrix = crate::linear::Matrix::new(n);
                for j in 0..n {
                    for s in pattern.column(j) {
                        matrix.add(pattern.row_idx[s], j, a[s]);
                    }
                }
                let b = [1., 4.5, 5., 3.25].repeat(n / 4);
                let mut bits = Vec::new();
                for k in 0..n {
                    bits.extend(lu.column(k).values.iter().map(|v| v.to_bits()));
                }
                let mut work = vec![0.; n];
                let mut x = b.clone();
                lu.solve(&mut x, &mut work);
                assert!(matrix.backward_error(&x, &b) < 1e-14);
                bits.extend(x.into_iter().map(f64::to_bits));
                let mut y = b.clone();
                lu.solve_transpose(&mut y, &mut work);
                bits.extend(y.into_iter().map(f64::to_bits));

                a[0] = limit.next_down();
                assert_eq!(lu.refactor(&a)?, RefactorStatus::Repivoted);
                let mut x = b;
                lu.solve(&mut x, &mut work);
                bits.extend(x.into_iter().map(f64::to_bits));
                Ok((bits, lu.stats()))
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }

    #[test]
    fn singleton_pivots_reject_invalid_values_and_recover_from_underflow() -> Result<()> {
        for n in [1, 512] {
            let pattern = CscPattern {
                n,
                col_ptr: (0..=n).collect(),
                row_idx: (0..n).collect(),
            };
            let mut a = vec![4.; n];
            let mut lu = HelixLu::analyze(&pattern, &a, 20)?;
            lu.factor(&a)?;
            // Scaling by 1/4 loses this nonzero pivot. GP must retry in
            // original units, where the smallest subnormal is valid.
            let tiny = f64::from_bits(1);
            a[n - 1] = tiny;
            assert_eq!(lu.refactor(&a)?, RefactorStatus::Repivoted);
            let mut x = a.clone();
            lu.solve(&mut x, &mut vec![0.; n]);
            assert_eq!(x, vec![1.; n]);

            let mut unscaled = HelixLu::analyze_pattern(&pattern, None, 20)?;
            for invalid in [-0., f64::INFINITY, f64::NAN] {
                unscaled.factor(&a)?;
                assert!(!unscaled.fallback);
                assert_eq!(unscaled.stats.min_pivot_ratio, 1.);
                assert_eq!(unscaled.column(n - 1).values, &[tiny]);
                a[n - 1] = invalid;
                assert!(unscaled.refactor(&a).is_err());
                assert!(!unscaled.is_valid());
                a[n - 1] = tiny;
            }
        }
        Ok(())
    }

    #[test]
    fn overflowing_combined_scale_keeps_finite_entries_and_zero_signs() -> Result<()> {
        // The first row needs a scale near 2^474 and both columns near
        // 2^600. Their product overflows, but scaling in two steps is safe.
        let tiny = f64::from_bits(1);
        let s = 2_f64.powi(-600);
        // Two entries per column put the factor above the serial cutoff.
        let n = 33 * 1024;
        let pattern = CscPattern {
            n,
            col_ptr: (0..=n).map(|j| 2 * j).collect(),
            row_idx: (0..n).flat_map(|j| [j & !1, j | 1]).collect(),
        };
        let run = |workers| -> Result<_> {
            let mut a = [tiny, s, -0., s].repeat(n / 2);
            let mut lu = HelixLu::analyze(&pattern, &a, workers)?;
            assert!(lu.scale[0].is_infinite());
            assert_eq!(lu.panel_workers(), workers);
            let mut work = vec![0.; n];
            let mut bits = Vec::new();
            for upper in [-0_f64, 0.] {
                if upper.is_sign_negative() {
                    lu.factor(&a)?;
                } else {
                    for block in a.as_chunks_mut::<4>().0 {
                        block[2] = upper;
                    }
                    lu.update(0, None, |slot| a[slot])?;
                    assert_eq!(lu.stats.updated_columns, (n / 2) as u64);
                }
                assert!(!lu.fallback);
                assert!(lu.input[0].is_normal());
                assert_eq!(lu.input[2].to_bits(), upper.to_bits());
                let mut x = [tiny, 0.].repeat(n / 2);
                let mut y = [tiny, -0.].repeat(n / 2);
                lu.solve(&mut x, &mut work);
                lu.solve_transpose(&mut y, &mut work);
                for (x, y) in x.as_chunks::<2>().0.iter().zip(y.as_chunks::<2>().0) {
                    assert!((x[0] - 1.).abs() <= 4. * f64::EPSILON);
                    assert!((x[1] + 1.).abs() <= 4. * f64::EPSILON);
                    assert!((y[0] - 1.).abs() <= 4. * f64::EPSILON);
                    // Uᵀ subtracts the signed upper entry from -0.
                    assert_eq!(y[1].to_bits(), (-upper).to_bits());
                }
                bits.extend(factors(&lu));
                bits.extend(x.into_iter().chain(y).map(f64::to_bits));
            }
            Ok((bits, lu.stats()))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn lost_off_diagonal_during_scaling_retries_in_original_units() -> Result<()> {
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        // Freeze column scales of 1/4 and 2. The diagonal stays healthy
        // even if scaling erases a coupling or sends it to infinity.
        let initial = [4., -0., 0., 0.5];
        let tiny = f64::from_bits(1);
        let mut lu = HelixLu::analyze(&pattern, &initial, 1)?;
        assert!(lu.is_compact());
        for (a, rhs, expected) in [
            ([1., -tiny, 0., 1.], [1., -0.], [1., tiny]),
            ([1., -0., f64::MAX, 1.], [-0., 1.], [-f64::MAX, 1.]),
        ] {
            lu.factor(&initial)?;
            assert!(!lu.fallback);
            assert_eq!(lu.refactor(&a)?, RefactorStatus::Repivoted);
            let mut x = rhs;
            let mut y = [rhs[1], rhs[0]];
            lu.solve(&mut x, &mut [0.; 2]);
            lu.solve_transpose(&mut y, &mut [0.; 2]);
            assert_eq!(x.map(f64::to_bits), expected.map(f64::to_bits));
            assert_eq!(
                y.map(f64::to_bits),
                [expected[1], expected[0]].map(f64::to_bits)
            );

            lu.update(0, None, |slot| initial[slot])?;
            assert!(!lu.fallback);
            let mut restored = [-0., 0.5];
            lu.solve(&mut restored, &mut [0.; 2]);
            assert_eq!(restored.map(f64::to_bits), [-0., 1.].map(f64::to_bits));
        }
        Ok(())
    }

    #[test]
    fn compact_stage_entry_ignores_stale_newton_activity() -> Result<()> {
        for n in [64, 65] {
            let pattern = CscPattern {
                n,
                col_ptr: (0..=n).collect(),
                row_idx: (0..n).collect(),
            };
            for workers in [1, 20] {
                let mut lu = HelixLu::analyze_pattern(&pattern, None, workers)?;
                assert!(lu.is_compact());
                let mut stamp = vec![2.; n];
                lu.factor(&stamp)?;
                // An idle device list from the previous Newton iteration
                // cannot exclude an integration change in the last column.
                stamp[n - 1] = 3.;
                lu.update(0, Some(&[]), |s| stamp[s])?;
                assert_eq!(lu.stats.updated_columns, 1);
                assert!(lu.matches_unscaled(&stamp, 0));
                let mut rhs = stamp.clone();
                lu.solve(&mut rhs, &mut vec![0.; n]);
                assert_eq!(rhs, vec![1.; n]);

                stamp[n - 1] = 0.;
                assert!(lu.update(0, Some(&[0]), |s| stamp[s]).is_err());
                assert!(!lu.matches_unscaled(&stamp, 0));
                stamp[n - 1] = 3.;
                lu.update(0, Some(&[]), |s| stamp[s])?;
                assert_eq!(lu.stats.factor_calls, 2);
                lu.invalidate_numeric();
                assert!(!lu.matches_unscaled(&stamp, 0));
                lu.update(0, None, |s| stamp[s])?;
                lu.update(4, Some(&[]), |s| stamp[s])?;
                assert_eq!(lu.stats.factor_calls, 4);
            }
        }
        Ok(())
    }

    #[test]
    fn pivot_margin_follows_numeric_row_swaps() -> Result<()> {
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let mut lu = HelixLu::analyze(&pattern, &[1., 0., 0., 1.], 1)?;
        lu.factor(&[0., 1e-12, 1., 0.])?;
        assert!(lu.fallback);
        let threshold = crate::linear::schur_warning_threshold(2);
        assert!(lu.schur_pivot_margin(&[1., 1e-12], threshold, &mut [0.; 2]));
        assert!(!lu.schur_pivot_margin(&[1e-12, 1.], threshold, &mut [0.; 2]));
        Ok(())
    }

    #[test]
    fn each_stage_starts_numerical_fallback_with_fresh_pivots() {
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let mut lu = HelixLu::analyze(&pattern, &[1., 0., 0., 1.], 1).unwrap();
        let swapped = [0., 2., 3., 0.];
        lu.factor(&swapped).unwrap();
        assert!(lu.fallback);
        let before = lu.stats;
        lu.update(1, None, |s| swapped[s]).unwrap();
        lu.update(0, None, |s| swapped[s]).unwrap();
        assert_eq!(lu.stats.factor_calls, before.factor_calls);
        assert_eq!(lu.stats.refactor_calls, before.refactor_calls + 2);
        assert_eq!(lu.stats.updated_columns, before.updated_columns);
        assert_eq!(lu.stats.repivots, before.repivots);
        let mut rhs = [6., 2.];
        lu.solve(&mut rhs, &mut [0.; 2]);
        assert_eq!(rhs, [1., 2.]);

        // A healthy static diagonal returns during Newton. Keep the locked
        // GP pivot until the next stage or forced factor probes the panels.
        let restored = [1., 2., 3., 0.];
        for iter in [0, 4] {
            lu.update(1, None, |s| restored[s]).unwrap();
            assert!(lu.fallback);
            assert_eq!(&lu.input[..4], &swapped);
            lu.update(iter, Some(&[]), |s| restored[s]).unwrap();
            assert!(!lu.fallback);
            let mut rhs = [7., 2.];
            lu.solve(&mut rhs, &mut [0.; 2]);
            assert_eq!(rhs, [1., 2.]);
            lu.factor(&swapped).unwrap();
            assert!(lu.fallback);
        }
    }

    #[test]
    fn fallback_sticks_across_stages_until_a_large_stamp_change() -> Result<()> {
        use crate::profiling::StageTimings;
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let run = |workers| -> Result<_> {
            let mut lu = HelixLu::analyze_pattern(&pattern, None, workers)?;
            let mut timings = StageTimings::default();
            let mut bits = Vec::new();
            timings.measure(|| -> Result<()> {
                lu.factor(&[0., 2., 3., 0.])?;
                for step in 0..16 {
                    let stamp = [-0., 2. + step as f64 / 64., 3., 0.];
                    lu.update(0, Some(&[]), |s| stamp[s])?;
                    assert!(lu.fallback);
                    let mut rhs = [-0., 2.];
                    lu.solve(&mut rhs, &mut [0.; 2]);
                    bits.extend(rhs.map(f64::to_bits));
                }
                // The new diagonal makes the original order viable.
                lu.update(0, Some(&[]), |s| [2., 2., 3., 0.][s])?;
                assert!(!lu.fallback);
                let mut rhs = [8., 2.];
                lu.solve(&mut rhs, &mut [0.; 2]);
                assert_eq!(rhs, [1., 2.]);
                bits.extend(rhs.map(f64::to_bits));
                Ok(())
            })?;
            assert_eq!(timings.counters.helix_gp_fallbacks, 1);
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn cached_later_pivot_failure_skips_static_and_matches_cold_bits() -> Result<()> {
        use std::cell::Cell;

        for (blocks, panels) in [(5, false), (40, false), (40, true)] {
            let pattern = dense_blocks(std::iter::repeat_n(2, blocks));
            let plan = HelixLu::newton_plan(&pattern)?;
            let make = || {
                let mut lu = HelixLu::from_newton_plan(plan.clone(), 1);
                if panels {
                    lu.compact = None;
                    lu.levels = plan.new_panels();
                }
                lu
            };
            let solve = |lu: &HelixLu| {
                let mut rhs = [0.7, -0.3].repeat(blocks);
                lu.solve(&mut rhs, &mut vec![0.; pattern.n]);
                rhs.into_iter().map(f64::to_bits).collect::<Vec<_>>()
            };
            let mut warm = make();
            let col_fail = pattern.n - 2;
            let pivot = warm.column_sources(col_fail)[0];
            let other = warm.column_sources(0)[0];
            for partial in [false, true] {
                let mut values = [4., 1., 1., 4.].repeat(blocks);
                warm.factor(&values)?;
                assert_eq!(warm.last_failed_col, None);
                values[pivot] = -0.;
                if partial {
                    warm.update(1, Some(&[plan.perm[col_fail]]), |s| values[s])?;
                } else {
                    warm.factor(&values)?;
                }
                assert!(warm.fallback);
                assert_eq!(warm.last_failed_col, Some(col_fail));

                values[other] = 4.25;
                let reads = Cell::new(0);
                assert!(warm.static_still_fails(&|s| {
                    reads.set(reads.get() + 1);
                    assert_eq!(s, pivot);
                    values[s]
                }));
                assert_eq!(reads.get(), 1);
                // The lower entry is one. Equality must restore static LU,
                // even when the previous stamp missed by just one ULP.
                let limit = super::super::PIVOT_TOL;
                for x in [0., 0.05, limit.next_down(), limit, 4.] {
                    values[pivot] = x;
                    let mut cold = make();
                    cold.factor(&values)?;
                    warm.update(0, None, |s| values[s])?;
                    assert_eq!(warm.fallback, x < limit);
                    assert_eq!(warm.fallback, cold.fallback);
                    assert_eq!(warm.last_failed_col, cold.last_failed_col);
                    assert_eq!(solve(&warm), solve(&cold));
                }
                assert!(!warm.fallback);
                assert_eq!(warm.last_failed_col, None);
            }
        }
        Ok(())
    }

    #[test]
    fn dc_rechecks_previous_rejections_after_static_recovery() -> Result<()> {
        let pattern = dense_blocks(std::iter::repeat_n(2, 4));
        let plan = HelixLu::newton_plan(&pattern)?;
        let mut warm = HelixLu::from_newton_plan(plan.clone(), 1);
        let solve = |lu: &HelixLu| {
            let mut rhs = [0.7, -0.3].repeat(4);
            lu.solve(&mut rhs, &mut [0.; 8]);
            rhs.into_iter().map(f64::to_bits).collect::<Vec<_>>()
        };
        let limit = super::super::PIVOT_TOL;
        let mut timings = crate::profiling::StageTimings::default();
        for k in [2, 6, 2, 6, 6] {
            let mut stamp = [4., 1., 1., 4.].repeat(4);
            let slot = warm.column_sources(k)[0];
            for diag in [limit.next_down(), limit] {
                stamp[slot] = diag;
                timings.measure(|| warm.update_dc(diag == limit, |s| stamp[s]))?;
                let mut fresh = HelixLu::from_newton_plan(plan.clone(), 1);
                fresh.factor(&stamp)?;
                assert_eq!(warm.fallback, diag < limit);
                assert_eq!(warm.pivoted.is_some(), warm.fallback);
                assert_eq!(
                    warm.compact.is_none() && warm.levels.is_empty(),
                    warm.fallback
                );
                assert_eq!(solve(&warm), solve(&fresh));
            }
        }
        // Only the first encounter with each bad pivot tries static LU.
        assert_eq!(timings.counters.helix_gp_fallbacks, 2);
        assert_eq!(warm.stats.factor_calls, 4);
        assert_eq!(warm.stats.refactor_calls, 6);
        assert_eq!(warm.stats.refactor_repivot, 3);
        warm.invalidate_numeric();
        assert_eq!(warm.dc_rejections, [NONE; 8]);
        Ok(())
    }

    #[test]
    fn cached_zero_diagonal_recovers_when_a_predecessor_fills_it() -> Result<()> {
        let pattern = dense_blocks(std::iter::once(3));
        let mut warm = HelixLu::analyze_pattern(&pattern, None, 1)?;
        let mut values = [2., 0., 0., 1., 0., 1., 0., 1., 2.];
        warm.factor(&values)?;
        assert_eq!(warm.last_failed_col, Some(1));
        values[1] = 2.;
        assert!(!warm.static_still_fails(&|s| values[s]));
        warm.update(0, None, |s| values[s])?;
        assert!(!warm.fallback);
        let mut cold = HelixLu::analyze_pattern(&pattern, None, 1)?;
        cold.factor(&values)?;
        let solve = |lu: &HelixLu| {
            let mut rhs = [0.7, -0.3, 1.1];
            lu.solve(&mut rhs, &mut [0.; 3]);
            rhs.map(f64::to_bits)
        };
        assert_eq!(solve(&warm), solve(&cold));
        Ok(())
    }

    #[test]
    fn small_pivot_recovery_matches_fresh_static_factor() -> Result<()> {
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let run = |workers| -> Result<_> {
            let mut lu = HelixLu::analyze(&pattern, &[3., 0., 0., 7.], workers)?;
            let stamp = [0.25, 2., 3., 1.];
            let solve = |lu: &HelixLu| {
                let mut rhs = [0.7, 0.3];
                lu.solve(&mut rhs, &mut [0.; 2]);
                rhs.map(f64::to_bits)
            };
            lu.factor(&stamp)?;
            assert!(!lu.fallback);
            let expected = solve(&lu);
            for iter in [0, 4] {
                lu.factor(&[0., 2., 3., 1.])?;
                check_packed(&lu, &[-0., 0.3]);
                check_packed(&lu, &[0.2, 0.7]);
                assert!(lu.fallback);
                lu.update(1, None, |s| stamp[s])?;
                assert!(lu.fallback);
                lu.update(iter, None, |s| stamp[s])?;
                assert!(!lu.fallback);
                assert_eq!(solve(&lu), expected);
            }
            Ok(expected)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn fallback_rechecks_locked_pivot_ties_on_stage_entry() -> Result<()> {
        let pattern = CscPattern {
            n: 3,
            col_ptr: vec![0, 3, 6, 9],
            row_idx: [0, 1, 2].repeat(3),
        };
        let mut lu = HelixLu::analyze_pattern(&pattern, None, 1)?;
        let mut v = [0., 1., 2., 1., 3., 0., 1., 0., 4.];
        lu.factor(&v)?;
        v[1] = 2.;
        lu.update(1, None, |s| v[s])?;
        assert_eq!(lu.pivoted.as_ref().unwrap().0.row_perm[0], 2);
        lu.update(0, None, |s| v[s])?;
        assert!(lu.fallback);
        assert_eq!(lu.pivoted.as_ref().unwrap().0.row_perm[0], 1);
        assert_eq!(lu.stats.factor_calls, 2);
        lu.update(0, None, |s| v[s])?;
        assert_eq!(lu.stats.factor_calls, 2);
        lu.update(4, None, |s| v[s])?;
        assert_eq!(lu.stats.factor_calls, 3);
        Ok(())
    }

    #[test]
    fn compact_sparse_events_match_serial_after_crossover_and_pivot_changes() -> Result<()> {
        let a = dense_blocks(std::iter::repeat_n(3, 257));
        let plan = HelixLu::newton_plan(&a)?;
        let mut lu = HelixLu::from_newton_plan(plan, 1);
        let mut stamp = [4., 1., 0., 2., -5., 1., -0., 1., 6.].repeat(257);
        let mut reach = super::super::Reach::new(a.n);
        let mut work = vec![0.; a.n];
        let mut out = vec![0.; a.n];
        for workers in [1, 12, 20] {
            lu.set_workers(workers);
            if workers == 1 {
                lu.factor(&stamp)?;
            } else {
                stamp[9 * 64] *= -1.;
                lu.update(1, Some(&[3 * 64]), |s| stamp[s])?;
            }
            assert!(lu.is_compact() && !lu.fallback);
            for dense in [true, false] {
                let mut rhs = vec![if dense { 1. } else { 0. }; a.n];
                rhs[0] = -0.;
                rhs[63] = 3.5;
                rhs[64] = -2.;
                rhs[a.n - 3] = f64::INFINITY; // Explicit zero multipliers remain live.
                assert_eq!(lu.symbolic.solve_plan.sparse_rhs(&lu, &rhs), !dense);
                let mut reference = rhs.clone();
                lu.solve(&mut reference, &mut work);
                work.fill(f64::NAN);
                out.fill(f64::NAN);
                lu.solve_activity(&rhs, &mut out, &mut work, &mut reach);
                assert!(crate::sparse_lu::same_stamp(&reference, &out));
            }
        }
        Ok(())
    }

    #[test]
    fn sparse_rhs_reaches_only_coupled_blocks_and_rejects_nonfinite_coupling() {
        let n = 512;
        let mut a = CscPattern {
            n,
            col_ptr: vec![0],
            row_idx: Vec::new(),
        };
        let mut values = Vec::new();
        for j in 0..n {
            if j == 1 {
                a.row_idx.push(0);
                values.push(-0.5);
            }
            a.row_idx.push(j);
            values.push(2.);
            a.col_ptr.push(values.len());
        }
        let mut lu = HelixLu::analyze(&a, &values, 20).unwrap();
        lu.factor(&values).unwrap();
        let mut rhs = vec![0.; n];
        rhs[1] = 8.;
        assert!(lu.symbolic.solve_plan.sparse_rhs(&lu, &rhs));
        let mut reach = super::super::Reach::new(n);
        lu.solve_activity(&rhs.clone(), &mut rhs, &mut vec![0.; n], &mut reach);
        assert_eq!(&rhs[..2], &[1., 4.]);
        assert!(rhs[2..].iter().all(|&v| v == 0.));

        // Row zero cancels during substitution. The remaining untouched
        // rows include both signs of zero and both signs of pivot.
        values[3] = -2.;
        values[4] = -2.;
        lu.factor(&values).unwrap();
        rhs.fill(-0.);
        rhs[..3].copy_from_slice(&[-2., 8., 0.]);
        assert!(lu.symbolic.solve_plan.sparse_rhs(&lu, &rhs));
        let mut dense = rhs.clone();
        lu.solve(&mut dense, &mut vec![0.; n]);
        lu.solve_activity(&rhs.clone(), &mut rhs, &mut vec![0.; n], &mut reach);
        for (i, (x, y)) in rhs.iter().zip(dense).enumerate() {
            assert_eq!(x.to_bits(), y.to_bits(), "row {i}");
        }

        values[1] = f64::NAN;
        assert!(lu.refactor(&values).is_err());
        values[1] = -0.5;
        lu.factor(&values).unwrap();
    }

    #[test]
    fn narrow_levels_and_fixed_k_jacobians_match_fresh_lu_at_zero_ulp() -> Result<()> {
        // Three panels per level, with enough fill to exceed even 20 work
        // grains near the root. Keep the factor above the compact limit.
        const BLOCK: usize = 37;
        let n = BLOCK * 3 * WIDTH;
        let pattern = CscPattern {
            n,
            col_ptr: (0..=n).map(|j| j * BLOCK).collect(),
            row_idx: (0..n)
                .flat_map(|j| {
                    let base = j / BLOCK * BLOCK;
                    base..base + BLOCK
                })
                .collect(),
        };
        let plan = HelixLu::newton_plan(&pattern)?;
        assert!(plan.compact.is_none());
        assert_eq!(plan.levels.last().unwrap().len(), 3);
        assert!(plan.level_work.last().unwrap() >= &(20 * 1024));
        let mut fresh = HelixLu::from_newton_plan(plan.clone(), 1);
        for workers in [1, 4, 20] {
            let mut lu = HelixLu::from_newton_plan(plan.clone(), workers);
            let mut values: Vec<_> = (0..n)
                .flat_map(|j| (0..BLOCK).map(move |i| if j % BLOCK == i { 8. } else { -0.03125 }))
                .collect();
            let first = plan.perm[0];
            let lower = first * BLOCK + plan.row_perm[1] % BLOCK;
            values[lower] = 0.;
            lu.factor(&values)?;
            let mut changed = Vec::new();
            assert!(lu.changed_jacobian_columns(&values, 0, &mut changed, false));
            assert!(changed.is_empty());
            assert!(!lu.changed_jacobian_columns(
                &values,
                super::super::REPIVOT_ITER,
                &mut changed,
                false
            ));
            for (iter, slot, v) in [
                (0, lower, -0.),
                (1, lower, 0.),
                (2, values.len() - 1, 8_f64.next_up()),
                (3, lower, -0.125),
            ] {
                values[slot] = v;
                assert!(lu.changed_jacobian_columns(&values, iter, &mut changed, false));
                assert_eq!(changed, [slot / BLOCK]);
                let before = lu.stats.updated_columns;
                let mut changes = JacobianChanges::default();
                changes.commit(&lu, 1.);
                lu.update_jacobian(1., &values, iter, &mut changes)?;
                assert_eq!(changes.columns, changed);
                assert!((1..=BLOCK as u64).contains(&(lu.stats.updated_columns - before)));
                fresh.factor(&values)?;
                assert!(!lu.fallback && !fresh.fallback);
                assert_eq!(factors(&lu), factors(&fresh));
                assert_eq!(
                    lu.stats.min_pivot_ratio.to_bits(),
                    fresh.stats.min_pivot_ratio.to_bits()
                );
                let solve = |f: &HelixLu| {
                    let mut x = [1., -0., 0.125].repeat(n / 3);
                    f.solve(&mut x, &mut vec![0.; n]);
                    x.into_iter().map(f64::to_bits).collect::<Vec<_>>()
                };
                assert_eq!(solve(&lu), solve(&fresh));
            }
        }
        Ok(())
    }

    #[test]
    fn small_panel_refactor_keeps_the_worker_budget_and_solution_bits() {
        // Above the compact dimension limit but below the serial fill
        // cutoff. A full refactor updates both levels.
        let n = 4096 + 2;
        let pattern = CscPattern {
            n,
            col_ptr: (0..=n).map(|j| 2 * j).collect(),
            row_idx: (0..n).flat_map(|j| [j & !1, j | 1]).collect(),
        };
        let values = [2., -0.5, -0.5, 1.].repeat(n / 2);
        let run = |workers| {
            let mut lu = HelixLu::analyze(&pattern, &values, workers).unwrap();
            assert!(lu.levels[0].len() > 1);
            assert_eq!(lu.panel_workers(), 1);
            assert_eq!(lu.solve_workers(), 1);
            assert_eq!(lu.workers, workers);
            lu.factor(&values).unwrap();
            let next = [3., -1., -1., 2.].repeat(n / 2);
            lu.refactor(&next).unwrap();
            let mut x = [1., 3.].repeat(n / 2);
            lu.solve(&mut x, &mut vec![0.; n]);
            assert_eq!(x, [1., 2.].repeat(n / 2));
            factors(&lu)
        };
        assert_eq!(run(1), run(20));
    }

    #[test]
    fn bounded_scatter_refactor_matches_uncached_bits() -> Result<()> {
        // Each block fits separately, but together they exceed the cache.
        // Even the largest column fits the per-column allowance.
        const WIDTH: usize = 192;
        let a = dense_blocks([WIDTH, WIDTH].into_iter());
        let matched: Vec<_> = (0..a.n).collect();
        let build = || {
            let mut plan = Symbolic::build(&a, &matched);
            plan.compact = None; // Exercise panel scatter in both runs.
            plan
        };
        let mut reference = build();
        let entries: usize = reference
            .levels
            .iter_mut()
            .flatten()
            .map(|panel| Arc::get_mut(panel).unwrap().remove_scatter_cache())
            .sum();
        let largest_column = WIDTH * (WIDTH - 1) / 2;
        assert!(entries <= MAX_SCATTER_CACHE_ENTRIES);
        assert!(MAX_SCATTER_CACHE_ENTRIES - entries < largest_column);

        let mut uncached = HelixLu::from_newton_plan(Arc::new(reference), 1);
        let mut bounded = HelixLu::from_newton_plan(Arc::new(build()), 1);
        let mut values = Vec::new();
        for j in 0..a.n {
            for &i in &a.row_idx[a.column(j)] {
                values.push(if i == j {
                    32.
                } else {
                    -0.003 * ((i + j) % 17 + 1) as f64
                });
            }
        }
        uncached.factor(&values)?;
        bounded.factor(&values)?;
        for value in &mut values {
            *value += 0.001;
        }
        assert_eq!(uncached.refactor(&values)?, RefactorStatus::Reused);
        assert_eq!(bounded.refactor(&values)?, RefactorStatus::Reused);
        assert_eq!(factors(&bounded), factors(&uncached));
        let mut x = vec![1.; a.n];
        let mut y = x.clone();
        let mut work = vec![0.; a.n];
        bounded.solve(&mut x, &mut work);
        uncached.solve(&mut y, &mut work);
        assert!(x.iter().zip(y).all(|(a, b)| a.to_bits() == b.to_bits()));
        Ok(())
    }

    #[test]
    fn parallel_scatter_and_threshold_refactors_match_serial_bits() -> Result<()> {
        // Keep n above the u32 compact limit so this exercises panel scatter.
        // The first predecessor skips row 3, while the next scatters into
        // eight consecutive slots.
        const BLOCK: usize = 10;
        const PANELS: usize = 26;
        let n = BLOCK * WIDTH * PANELS;
        let mut a = CscPattern {
            n,
            col_ptr: vec![0],
            row_idx: Vec::new(),
        };
        let mut values = Vec::new();
        for j in 0..n {
            let first = j / BLOCK * BLOCK;
            for i in (first..first + BLOCK).rev() {
                if j == first && i == first + 3 {
                    continue;
                }
                a.row_idx.push(i);
                values.push(if i == j {
                    64.
                } else if j == first && i == first + 1 {
                    -43.
                } else {
                    -0.013 * ((i + j) % 17) as f64
                });
            }
            a.col_ptr.push(values.len());
        }
        let mut serial = HelixLu::analyze_pattern(&a, None, 1)?;
        let mut parallel = HelixLu::analyze_pattern(&a, None, 20)?;
        assert!(!parallel.is_compact());
        assert_eq!(parallel.panel_workers(), 20);
        assert_eq!(parallel.levels[0].len(), PANELS);
        // Use the independent compact product schedule as a scatter oracle.
        let block = CscPattern {
            n: BLOCK,
            col_ptr: a.col_ptr[..=BLOCK].to_vec(),
            row_idx: a.row_idx[..a.col_ptr[BLOCK]].to_vec(),
        };
        let mut compact = HelixLu::analyze_pattern(&block, None, 1)?;
        assert!(compact.is_compact());
        compact.factor(&values[..a.col_ptr[BLOCK]])?;
        serial.factor(&values)?;
        parallel.factor(&values)?;

        // The rounded ratio at equality is just below 0.1. Testing the
        // ratio instead of multiplying the threshold would repivot early.
        let limit = 0.1_f64 * 43.;
        for diag in [limit.next_up(), limit, limit.next_down()] {
            values[a.col_ptr[1] - 1] = diag;
            let expected = if diag < limit {
                RefactorStatus::Repivoted
            } else {
                RefactorStatus::Reused
            };
            assert_eq!(compact.refactor(&values[..a.col_ptr[BLOCK]])?, expected);
            assert_eq!(serial.refactor(&values)?, expected);
            assert_eq!(parallel.refactor(&values)?, expected);
            assert_eq!(serial.stats(), parallel.stats());
            if expected == RefactorStatus::Reused {
                assert_eq!(
                    serial.stats().min_pivot_ratio.to_bits(),
                    (diag / 43.).to_bits()
                );
                assert_eq!(factors(&serial), factors(&parallel));
                for k in 0..BLOCK {
                    let bits = |lu: &HelixLu| {
                        lu.column(k)
                            .values
                            .iter()
                            .map(|v| v.to_bits())
                            .collect::<Vec<_>>()
                    };
                    assert_eq!(bits(&compact), bits(&parallel));
                }
            }
            let solve = |lu: &HelixLu| {
                let mut rhs = [1., -0., 2., -3., 0.25].repeat(n / 5);
                lu.solve(&mut rhs, &mut vec![0.; n]);
                rhs.into_iter().map(f64::to_bits).collect::<Vec<_>>()
            };
            assert_eq!(solve(&serial), solve(&parallel));
        }
        Ok(())
    }

    #[test]
    fn subtree_refactor_and_solve_match_serial_pivot_order_at_one_and_twenty_threads() -> Result<()>
    {
        // Four-node branches share a hub. One-way coupling into and out of
        // the block exercises both mappings of the reordered solve storage.
        let hub = 4 * 2560 + 1;
        let n = hub + 2;
        let mut pattern = CscPattern {
            n,
            col_ptr: vec![0],
            row_idx: vec![],
        };
        let mut values = Vec::new();
        for j in 0..n {
            let mut rows = vec![j];
            if j == hub {
                rows.extend((4..hub).step_by(4));
            } else if j == hub + 1 {
                rows.push(1);
            } else if j != 0 {
                if j == 1 {
                    rows.push(0);
                }
                if j % 4 != 1 {
                    rows.push(j - 1);
                }
                rows.push(if j % 4 == 0 { hub } else { j + 1 });
                if j % 4 == 2 {
                    rows.push(j + 2);
                }
            }
            rows.sort_unstable();
            for i in rows {
                pattern.row_idx.push(i);
                values.push(if i == j {
                    if j == hub {
                        1024.
                    } else {
                        5.1
                    }
                } else {
                    -0.007 * ((i + j) % 19) as f64
                });
            }
            pattern.col_ptr.push(values.len());
        }
        let mut one = HelixLu::analyze_pattern(&pattern, None, 1)?;
        let mut many = HelixLu::analyze_pattern(&pattern, None, 20)?;
        let plan = &one.symbolic;
        let branches = plan.branches.as_ref().unwrap();
        // The 10,240 branch nodes pack into groups of 640.
        assert_eq!(branches.levels.len(), 16);
        assert!(branches.levels.iter().any(|&d| d > 1));
        assert_eq!(plan.off_count, 2);
        // Flatten the same symbolic columns for an independent serial
        // reference with no branch grouping or reordered RHS storage.
        let (l, u) = plan.static_sizes;
        let compact = CompactPattern::new(&plan.perm, l + u - plan.perm.len(), |k| {
            let (l, p) = plan.position[k];
            let panel = &plan.levels[l][p / WIDTH];
            (panel.column(p % WIDTH), panel.sources(p % WIDTH))
        })
        .unwrap();
        let mut reference = HelixLu::from_newton_plan(plan.clone(), 1);
        reference.compact = Some(Box::new(Compact::new(&Arc::new(compact))));
        for step in 0..3 {
            if step == 1 {
                for v in &mut values {
                    *v *= 1.03125;
                }
            } else if step == 2 {
                values[pattern.col_ptr[17]] += 0.031;
            }
            reference.factor(&values)?;
            assert!(!reference.fallback);
            let rhs: Vec<_> = (0..n).map(|i| [1., -0., 0.7, -3.1, 0.][i % 5]).collect();
            let solve = |lu: &HelixLu| {
                let mut x = rhs.clone();
                lu.solve(&mut x, &mut vec![0.; n]);
                x.into_iter().map(f64::to_bits).collect::<Vec<_>>()
            };
            let expected = solve(&reference);
            for lu in [&mut one, &mut many] {
                match step {
                    0 => lu.factor(&values)?,
                    1 => assert_eq!(lu.refactor(&values)?, RefactorStatus::Reused),
                    _ => lu.update(step, Some(&[17]), |s| values[s])?,
                }
                assert!(!lu.fallback);
                for k in 0..n {
                    assert!(
                        lu.column(k).values.iter().map(|x| x.to_bits()).eq(reference
                            .column(k)
                            .values
                            .iter()
                            .map(|x| x.to_bits())),
                        "step {step} column {k}"
                    );
                }
                assert_eq!(solve(lu), expected);
            }
        }
        Ok(())
    }

    #[test]
    fn parallel_levels_partial_reach_and_btf_rhs_agree_bit_for_bit() {
        // Repeat the arrowhead and its one-way coupling to exceed the
        // serial fill cutoff without partitioning a large block into trees.
        const BLOCK: usize = 1024;
        let n = 22 * BLOCK;
        let mut a = CscPattern {
            n,
            col_ptr: vec![0],
            row_idx: Vec::new(),
        };
        let mut v = Vec::new();
        for j in 0..n {
            let first = j / BLOCK * BLOCK;
            let hub = first + BLOCK - 2;
            let rows: Vec<_> = if j < hub {
                vec![j, hub]
            } else if j == hub {
                (first..=hub).collect()
            } else {
                vec![hub, j]
            };
            for i in rows {
                a.row_idx.push(i);
                v.push(if i == j {
                    1024.
                } else {
                    0.125 + 0.01 * (i % 7) as f64
                });
            }
            a.col_ptr.push(v.len());
        }
        let mut serial = HelixLu::analyze(&a, &v, 1).unwrap();
        let mut parallel = HelixLu::analyze(&a, &v, 20).unwrap();
        assert_eq!(parallel.panel_workers(), 20);
        assert!(parallel.levels[0].len() * WIDTH >= 320);
        for step in 0..3 {
            if step == 0 {
                serial.factor(&v).unwrap();
                parallel.factor(&v).unwrap();
            } else {
                let j = step * 19;
                v[a.col_ptr[j] + 1] *= 1.125;
                serial.factor(&v).unwrap();
                parallel.update(step, Some(&[j]), |s| v[s]).unwrap();
                assert!(parallel.stats.updated_columns <= 2 * step as u64);
            }
            assert_eq!(factors(&serial), factors(&parallel));
            for sparse in [false, true] {
                let b: Vec<_> = (0..n)
                    .map(|i| if !sparse || i == n - 1 { 0.75 } else { 0. })
                    .collect();
                let mut x = b.clone();
                let mut y = b.clone();
                serial.solve(&mut x, &mut vec![0.; n]);
                parallel.solve_activity(
                    &b,
                    &mut y,
                    &mut vec![0.; n],
                    &mut super::super::Reach::new(n),
                );
                assert!(x.iter().zip(&y).all(|(a, b)| a.to_bits() == b.to_bits()));
                let mut ax = vec![0.; n];
                for (j, &xj) in x.iter().enumerate() {
                    for s in a.column(j) {
                        ax[a.row_idx[s]] += v[s] * xj;
                    }
                }
                assert!(ax.iter().zip(b).all(|(a, b)| (a - b).abs() < 1e-13));
            }
        }
    }
}
