//! Local Schur complements of passive RC meshes and private OSDI rows after the full Newton stamp.
//! A second structural pass eliminates bounded blocks of retained voltages.
//! The topology and gather lists are shared. Only a workspace owns numerical
//! admittances, elimination records and the reduced factorization.
#![forbid(unsafe_code)]

pub(crate) mod lanczos3d;
#[path = "../condense/reduced.rs"]
pub(super) mod reduced;
#[path = "schur_second.rs"]
mod second;

use super::*;
use crate::linear::{
    parallel_jobs, rank_threshold, schur_warning_threshold, workers_for, NewtonPlan, ReducedPlan,
};
use crate::sparse_lu::{match_columns, CscPattern};
use std::sync::atomic::Ordering;

/// Per-workspace counts and optional wall times on the driving thread.
/// Parallel phases include the wait for workers, never the sum of their times.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ReducePhaseStats {
    pub cache_hits: u64,
    pub cache_misses: u64,
    /// Failed Schur builds requiring a full-system solve.
    pub fallbacks: u64,
    pub rhs_reductions: u64,
    pub endpoint_expansions: u64,
    pub gather_b_ns: u64,
    pub rhs_solve_ns: u64,
    pub schur_solve_ns: u64,
    pub assemble_red_ns: u64,
    pub expand_ns: u64,
    /// Interior solves above the residual limit, and those that iterative
    /// refinement brought back under it.
    pub interior_refine_attempts: u64,
    pub interior_refine_recovered: u64,
}

// Specialize away the clock and accumulation on the ordinary solve path.
struct PhaseTimer<const ENABLED: bool>(Option<Instant>);

impl<const ENABLED: bool> PhaseTimer<ENABLED> {
    #[inline]
    fn start() -> Self {
        Self(ENABLED.then(Instant::now))
    }

    #[inline]
    fn record(&mut self, total: &mut u64) {
        if let Some(start) = &mut self.0 {
            let now = Instant::now();
            record_ns(total, now - *start);
            *start = now;
        }
    }
}

fn record_ns(total: &mut u64, elapsed: std::time::Duration) {
    let ns = elapsed.as_nanos().try_into().unwrap_or(u64::MAX);
    *total = total.saturating_add(ns);
}

const MAX_INTERIOR: usize = 8;
const MAX_BOUNDARY: usize = 10;
const MIN_ELIMINATED: usize = 512;
const BLOCKS_PER_CHUNK: usize = 64;
const PAR_MIN_BLOCK_CHUNKS: usize = 4;
const FACTOR_BLOCKS: usize = 256;
const MESH_CACHE_SLOTS: usize = 4;
const RHS_BLOCKS: usize = 256;
const PAR_MIN_VALUES: usize = 2_048;
const VALUE_JOB: usize = 1_024;
const PAR_MIN_ROWS: usize = 512;
const _: () = assert!(FACTOR_BLOCKS.is_multiple_of(BLOCKS_PER_CHUNK * PAR_MIN_BLOCK_CHUNKS));
const _: () = assert!(RHS_BLOCKS.is_multiple_of(BLOCKS_PER_CHUNK));
const _: () = assert!(VALUE_JOB.is_multiple_of(64));
const RESIDUAL_TAU: f64 = 256.0 * f64::EPSILON;
const PIVOT_TAU: f64 = 1024.0 * f64::EPSILON;
const LOCAL: usize = MAX_INTERIOR + MAX_BOUNDARY + 1;
const _: () = {
    assert!(LOCAL * LOCAL == 361);
};

#[derive(Debug)]
struct Branch {
    a: usize,
    b: usize,
    g: f64,
    c: f64,
}

#[derive(Debug, PartialEq, Eq)]
enum Kind {
    Mesh,
    Dense,
}

#[derive(Debug)]
struct Block {
    kind: Kind,
    interior: Vec<usize>,
    boundary: Vec<usize>,
    branches: Vec<Branch>,
    order: Vec<usize>,
    // Full CSC slots in substitution order. Structural zeros have no slot.
    entries: Vec<usize>,
}

impl Block {
    fn is_leaf(&self) -> bool {
        self.kind == Kind::Mesh && self.interior.len() == 1 && self.boundary.len() == 1
    }

    // Pack D by row, E by column and F by row once. Each restamp can
    // load a complete vector directly, including any missing entries.
    fn dense_slots(
        n: usize,
        m: usize,
        entries: impl IntoIterator<Item = (usize, usize, usize)>,
    ) -> Vec<usize> {
        let mut slots = vec![usize::MAX; n * (n + 2 * m)];
        for (i, j, slot) in entries {
            let offset = if i >= n {
                (m + i) * n + j
            } else if j >= n {
                j * n + i
            } else {
                i * n + j
            };
            slots[offset] = slot;
        }
        slots
    }

    fn inputs(&self) -> impl Iterator<Item = usize> + Clone + '_ {
        self.entries.iter().copied().filter(|&s| s != usize::MAX)
    }

    // Passive elimination depends only on local coordinates, branch bits,
    // pivot order and the common step coefficient. Global RHS rows differ.
    fn same_mesh(&self, other: &Self) -> bool {
        self.kind == Kind::Mesh
            && other.kind == Kind::Mesh
            && self.interior.len() == other.interior.len()
            && self.boundary.len() == other.boundary.len()
            && self.order == other.order
            && self.branches.len() == other.branches.len()
            && self.branches.iter().zip(&other.branches).all(|(x, y)| {
                x.a == y.a
                    && x.b == y.b
                    && x.g.to_bits() == y.g.to_bits()
                    && x.c.to_bits() == y.c.to_bits()
            })
    }

    fn local(&self, node: Node) -> usize {
        self.interior.binary_search(&node.0).unwrap_or_else(|_| {
            self.interior.len()
                + if node == GROUND {
                    self.boundary.len()
                } else {
                    self.boundary.binary_search(&node.0).unwrap()
                }
        })
    }

    fn branch(&mut self, p: Node, n: Node) -> &mut Branch {
        let (a, b) = (self.local(p), self.local(n));
        let key = (a.min(b), a.max(b));
        let i = self
            .branches
            .binary_search_by_key(&key, |e| (e.a, e.b))
            .unwrap_or_else(|i| {
                self.branches.insert(
                    i,
                    Branch {
                        a: key.0,
                        b: key.1,
                        g: 0.,
                        c: 0.,
                    },
                );
                i
            });
        &mut self.branches[i]
    }

    // Naturally ordered meshes share a single immutable pivot list.
    const NATURAL: [usize; MAX_INTERIOR] = [0, 1, 2, 3, 4, 5, 6, 7];

    fn pivots(&self) -> &[usize] {
        if self.order.is_empty() {
            &Self::NATURAL[..self.interior.len()]
        } else {
            &self.order
        }
    }

    fn order(&mut self) {
        self.order.clear();
        let mut order = [0; MAX_INTERIOR];
        let mut adj = [0u32; LOCAL];
        for e in &self.branches {
            adj[e.a] |= 1 << e.b;
            adj[e.b] |= 1 << e.a;
        }
        let mut remaining = (1u32 << self.interior.len()) - 1;
        for pivot in &mut order[..self.interior.len()] {
            let k = Output::neighbors(remaining)
                .min_by_key(|&i| (adj[i].count_ones(), i))
                .unwrap();
            *pivot = k;
            remaining &= !(1 << k);
            let neighbors = adj[k];
            for j in Output::neighbors(neighbors) {
                adj[j] = (adj[j] | neighbors) & !(1 << j) & !(1 << k);
            }
        }
        let order = &order[..self.interior.len()];
        if order != &Self::NATURAL[..order.len()] {
            self.order.extend_from_slice(order);
        }
    }
}

// Grow a connected interior while bounding the number of retained
// neighbors. At each step prefer the smallest resulting frontier, breaking
// ties by global row. Freeze the entire frontier before choosing another
// seed so no edge can join interiors owned by different blocks.
fn grow_block(
    neighbors: &[impl AsRef<[usize]>],
    eligible: &mut [bool],
    seed: usize,
    limit: usize,
) -> (Vec<usize>, Vec<usize>) {
    let adjacent = |i: usize| neighbors[i].as_ref();
    assert!(adjacent(seed).len() <= limit);
    let mut group = Vec::with_capacity(MAX_INTERIOR);
    group.push(seed);
    eligible[seed] = false;
    let mut front = adjacent(seed).to_vec();
    while group.len() < MAX_INTERIOR {
        let next = front
            .iter()
            .copied()
            .filter(|&j| eligible[j])
            .map(|j| {
                let mut size = front.len() - 1;
                for i in adjacent(j) {
                    if !front.contains(i) && !group.contains(i) {
                        size += 1;
                    }
                }
                (size, j)
            })
            .min();
        let Some((size, j)) = next else {
            break;
        };
        if size > limit {
            // On a pendant run we can take a fork and its other leaf
            // loads together, provided only one connection remains.
            // Never widen a through path or a second-pass pivot front.
            if limit != 1 || group.len() + size > MAX_INTERIOR {
                break;
            }
            let leaves = adjacent(j)
                .iter()
                .filter(|&&i| eligible[i] && adjacent(i).len() == 1)
                .count();
            if leaves + 1 != size {
                break;
            }
            for &i in adjacent(j) {
                if eligible[i] && adjacent(i).len() == 1 {
                    eligible[i] = false;
                    group.push(i);
                }
            }
        }
        eligible[j] = false;
        group.push(j);
        front.retain(|&i| i != j);
        for &i in adjacent(j) {
            if !group.contains(&i) && !front.contains(&i) {
                front.push(i);
            }
        }
    }
    for &i in &front {
        eligible[i] = false;
    }
    (group, front)
}

// Each output has a unique writer and reads its terms in block order.
#[derive(Debug, Default)]
struct Gather {
    singleton: bool,
    original: Option<usize>,
    terms: Vec<(usize, usize)>,
}

impl Gather {
    // Singleton rows keep the conservative diagonal screen even in
    // interior Newton. Other entries need only the rank threshold.
    fn fast_cancel(&self, value: f64, scale: f64, threshold: f64) -> bool {
        scale != 0. && (self.singleton || !scale.is_finite() || value.abs() <= threshold * scale)
    }

    fn right_hand_side(&self, rhs: &[f64], outputs: &[Output], base: usize) -> f64 {
        let mut value = rhs[self.original.unwrap()];
        for &(id, slot) in &self.terms {
            if let Some(term) = outputs[id - base].transfer[slot] {
                value += term;
            }
        }
        value
    }

    fn schur_value(
        &self,
        values: &[f64],
        outputs: &[Output],
        base: usize,
        cancel: &mut f64,
        limit: f64,
    ) -> Result<f64> {
        let mut v = self.original.map_or(0., |s| values[s]);
        let mut scale = v.abs();
        for &(id, slot) in &self.terms {
            let out = &outputs[id - base];
            let term = out.data[slot];
            v -= term;
            // Deferred dense bounds may still belong to an older stamp.
            scale += if out.scale_offset == 0 || !out.checked_scales {
                term.abs()
            } else {
                out.data[out.scale_offset + slot]
            };
        }
        if !v.is_finite() {
            return Err(error("nonfinite Schur complement entry"));
        }
        // Retain candidates for the widest screen. A checked chord can
        // then tighten the rank policy without regathering clean slots.
        *cancel = if !scale.is_finite() || v.abs() <= limit * scale {
            scale
        } else {
            0.
        };
        Ok(v)
    }
}

// Group disjoint output slices by their producer. A slice that reads
// several batches must wait for the join. Never split an individual sum.
#[derive(Debug)]
struct GatherSchedule {
    // (length, job position) in CSC or kept-row order.
    matrix: Vec<(usize, usize)>,
    rhs: Vec<(usize, usize)>,
    local: Vec<usize>,
    shared_lanes: usize,
}

impl GatherSchedule {
    fn new(matrix: &[Gather], rhs: &[Gather], batches: usize) -> Self {
        let mut local = vec![0; batches];
        let mut shared_lanes = 1;
        let mut spans = |sources: &[Gather], max_len, grain| {
            let mut spans = Vec::<(usize, usize)>::new();
            let mut shared = 0;
            let mut span_work = 0;
            // Word alignment keeps the incremental dirty mask sliceable.
            for (word, part) in sources.chunks(64).enumerate() {
                let mut owner = None;
                for src in part {
                    if let Some(&(first, _)) = src.terms.first() {
                        let batch = first / FACTOR_BLOCKS;
                        if owner.is_some_and(|id| id != batch)
                            || src.terms.last().unwrap().0 / FACTOR_BLOCKS != batch
                        {
                            owner = Some(batches);
                            break;
                        }
                        owner = Some(batch);
                    }
                }
                // Distribute direct-only rows even when one device bank
                // precedes a large untouched boundary.
                let id = owner.unwrap_or_else(|| (word * 64 / max_len) % batches.max(1));
                // High-degree rails can dominate the shared pass. Give
                // a heavy word its own job, but never divide a row sum.
                let work = if id == batches {
                    let terms: usize = part.iter().map(|src| src.terms.len()).sum();
                    let work = part.len().max(terms / 2).min(max_len);
                    shared += work;
                    work
                } else {
                    part.len()
                };
                if let Some((len, _)) = spans
                    .last_mut()
                    .filter(|(_, prev)| *prev == id && span_work + work <= max_len)
                {
                    *len += part.len();
                    span_work += work;
                } else {
                    spans.push((part.len(), id));
                    span_work = work;
                    if id < batches {
                        local[id] += 1;
                    }
                }
            }
            shared_lanes = shared_lanes.max(shared / grain);
            spans
        };
        let mut matrix = spans(matrix, VALUE_JOB, PAR_MIN_VALUES);
        let mut rhs = spans(rhs, PAR_MIN_ROWS, PAR_MIN_ROWS);
        let mut offsets = vec![0; batches + 1];
        for (i, n) in local.iter().enumerate() {
            offsets[i + 1] = offsets[i] + n;
        }
        for (_, id) in matrix.iter_mut().chain(&mut rhs) {
            let next = &mut offsets[*id];
            *id = *next;
            *next += 1;
        }
        Self {
            matrix,
            rhs,
            local,
            shared_lanes,
        }
    }

    fn matrix_jobs<'a>(
        &'a self,
        mut red: &'a mut [f64],
        mut scales: &'a mut [f64],
        counts: &'a mut [CancelCounts],
    ) -> impl Iterator<Item = (usize, GatherJob<'a>)> + 'a {
        let size = red.len();
        self.matrix
            .iter()
            .zip(counts)
            .map(move |(&(len, pos), counts)| {
                let job = GatherJob {
                    start: size - red.len(),
                    part: take_prefix(&mut red, len),
                    bounds: Some((take_prefix(&mut scales, len), counts)),
                };
                (pos, job)
            })
    }
}

// Consume each destination slice once, in storage order. The schedule
// can then hand those slices to factor jobs in any order without locks.
fn take_prefix<'a, T>(tail: &mut &'a mut [T], len: usize) -> &'a mut [T] {
    let (head, rest) = std::mem::take(tail).split_at_mut(len);
    *tail = rest;
    head
}

struct GatherJob<'a> {
    start: usize,
    part: &'a mut [f64],
    bounds: Option<(&'a mut [f64], &'a mut CancelCounts)>,
}

struct GatherInputs<'a> {
    plan: &'a Plan,
    values: &'a [f64],
    rhs: &'a [f64],
    dirty: Option<&'a DirtySlots>,
    fast: bool,
}

impl GatherInputs<'_> {
    fn run(&self, job: &mut GatherJob<'_>, outputs: &[Output], base: usize) -> Result<()> {
        let start = job.start;
        let part = &mut *job.part;
        if let Some((scales, counts)) = &mut job.bounds {
            let limit = schur_warning_threshold(self.plan.index.len());
            let threshold = rank_threshold(self.plan.index.len());
            let sources = &self.plan.values[start..];
            if self.dirty.is_none() {
                **counts = CancelCounts::default();
            }
            // Retire only overwritten candidates. Clean entries keep
            // their warnings without a second pass over the bounds.
            gather_slots(self.dirty, start, part.len(), |i| {
                if self.dirty.is_some() && scales[i] != 0. {
                    counts.strict -= 1;
                    counts.fast -=
                        usize::from(sources[i].fast_cancel(part[i], scales[i], threshold));
                }
                part[i] =
                    sources[i].schur_value(self.values, outputs, base, &mut scales[i], limit)?;
                if scales[i] != 0. {
                    counts.strict += 1;
                    counts.fast +=
                        usize::from(sources[i].fast_cancel(part[i], scales[i], threshold));
                }
                Ok(())
            })
        } else {
            for (v, src) in part.iter_mut().zip(&self.plan.rhs[start..]) {
                *v = src.right_hand_side(self.rhs, outputs, base);
                if self.fast && !v.is_finite() {
                    return Err(error("nonfinite Schur right-hand side"));
                }
            }
            Ok(())
        }
    }
}

// A private row belongs to exactly one device. Every mutable full CSC
// coordinate therefore feeds either one dense block or one kept entry.
#[derive(Clone, Copy, Debug)]
enum StampTarget {
    Dense(usize),
    Boundary(usize),
}

#[derive(Debug)]
struct StampRun {
    start: usize,
    targets: Box<[StampTarget]>,
}

#[derive(Debug)]
struct Scatter {
    kept: std::ops::Range<usize>,
    blocks: Vec<usize>,
    // (chunk row, compact boundary row, output) for one-link loads.
    leaves: Vec<(usize, usize, usize)>,
    // (chunk row, flattened index in the split-block solutions).
    split: Vec<(usize, usize)>,
}

#[derive(Debug)]
pub(super) struct Plan {
    capacitor_stars: bool,
    full: NewtonPlan,
    blocks: Vec<Block>,
    repeat_mesh: Vec<bool>,
    repeat_boundary: Vec<bool>,
    kept: Vec<usize>,
    index: Vec<usize>,
    // Global solution chunks own their kept rows and contained interiors.
    scatter: Vec<Scatter>,
    split_blocks: Vec<usize>,
    matrix: Matrix,
    symbolic: ReducedPlan,
    values: Vec<Gather>,
    schedule: GatherSchedule,
    // At fixed k only kept-kept entries and private device blocks can
    // change. The reverse edges select gathers, never individual terms.
    stamp_runs: Vec<StampRun>,
    dense_blocks: DirtySlots,
    dense_sample: Vec<usize>,
    block_schur_targets: Vec<Vec<usize>>,
    rhs: Vec<Gather>,
    rhs_schedule: GatherSchedule,
    factor_work: usize,
    second: Option<second::Plan>,
}

impl Plan {
    fn blocks(circuit: &Circuit, a: &Matrix, full: &NewtonPlan) -> Vec<Block> {
        let mut blocks = Self::mesh_blocks(circuit, a, full);
        if !circuit.core.layouts.is_empty() {
            Self::device_blocks(circuit, a, full, &mut blocks);
        }
        // Gather in global row order regardless of seed degree or block kind.
        blocks.sort_unstable_by_key(|b| b.interior[0]);
        blocks
    }

    fn mesh_blocks(circuit: &Circuit, a: &Matrix, full: &NewtonPlan) -> Vec<Block> {
        let core = &circuit.core;
        let n = a.dim();
        let mut candidate = vec![false; n];
        for &i in &core.dc_voltage_rows {
            candidate[i] = !core.current_rows[i];
        }
        let mut exclude = |node: Node| {
            if node != GROUND {
                candidate[node.0] = false;
            }
        };
        for layout in core.layouts.iter() {
            for &i in layout.rows() {
                exclude(Node(i));
            }
        }
        for device in &core.devices {
            device.0.nodes().iter().copied().for_each(&mut exclude);
        }
        for d in &core.diodes {
            exclude(d.p);
            exclude(d.n);
        }
        for &i in &core.temperature_rows {
            exclude(Node(i));
        }
        for s in &core.smooth {
            exclude(s.0);
            exclude(s.1);
        }
        for kvl in &core.kvl {
            exclude(kvl.row);
        }
        core.ic_nodes.iter().copied().for_each(&mut exclude);
        for ic in &core.capacitor_ic {
            exclude(ic.p);
            exclude(ic.n);
        }
        for port in &core.norton_ports {
            [port.node, port.return_node, port.ref_node]
                .into_iter()
                .for_each(&mut exclude);
        }
        for line in &core.tlines {
            let s = line.spec;
            [s.p1, s.n1, s.p2, s.n2]
                .into_iter()
                .chain(line.currents)
                .for_each(&mut exclude);
        }
        for tap in &core.delay_taps {
            exclude(tap.a);
            exclude(tap.y);
        }
        for wave in &core.wave_rows {
            wave.iter().copied().for_each(&mut exclude);
        }
        for &(p, q, _) in &core.sources {
            exclude(p);
            exclude(q);
        }
        for &(p, q, i, _) in &core.inductors {
            [p, q, i].into_iter().for_each(&mut exclude);
        }
        for d in circuit.drivers.iter() {
            [d.pad, d.vdd, d.vss].into_iter().for_each(&mut exclude);
        }
        for s in circuit.switches.iter() {
            exclude(s.p);
            exclude(s.n);
            if let Some((p, q)) = s.control {
                exclude(p);
                exclude(q);
            }
        }
        // The CSC already supplies sorted, unique neighbors. Mark the
        // positions covered by passive branches (parallel elements share
        // a bit). A missing edge disqualifies the row in either direction.
        let (pattern, _) = full.slots();
        let column = |i: usize| &pattern.row_idx[pattern.col_ptr[i]..pattern.col_ptr[i + 1]];
        let mut covered = vec![0u32; n];
        let mut grounded = vec![false; n];
        let mut connect = |p: Node, q: Node| {
            if p != q {
                for (i, j) in [(p, q), (q, p)] {
                    if i != GROUND {
                        if j == GROUND {
                            grounded[i.0] = true;
                        } else if column(i.0).len() < LOCAL {
                            let mask = &mut covered[i.0];
                            if let Some(k) = column(i.0).iter().position(|&r| r == j.0) {
                                *mask |= 1 << k;
                            } else {
                                *mask = u32::MAX;
                            }
                        }
                    }
                }
            }
        };
        for &(p, q, c, d, g) in &core.linear_branches {
            if p == c && q == d && g.is_finite() && g > 0. {
                connect(p, q);
            } else {
                [p, q, c, d].into_iter().for_each(&mut exclude);
            }
        }
        for &(p, q, _) in &core.capacitors {
            connect(p, q);
        }
        let candidates = candidate.iter().filter(|&&active| active).count();
        if candidates == 0 {
            return Vec::new();
        }
        let mut edges = vec![0; a.nnz().min(candidates.saturating_mul(LOCAL - 2))];
        let mut tail = edges.as_mut_slice();
        let mut neighbors: Vec<&[usize]> = vec![&[]; n];
        for (i, active) in candidate.iter_mut().enumerate() {
            let col = column(i);
            if !*active
                || col.len() >= LOCAL
                || (!grounded[i] && col.len() <= 1)
                || covered[i].count_ones() as usize + 1 != col.len()
                || !a.row(i).iter().map(|e| e.0).eq(col.iter().copied())
            {
                *active = false;
                continue;
            }
            let Some(diag) = col.iter().position(|&r| r == i) else {
                *active = false;
                continue;
            };
            let adj = take_prefix(&mut tail, col.len() - 1);
            adj[..diag].copy_from_slice(&col[..diag]);
            adj[diag..].copy_from_slice(&col[diag + 1..]);
            neighbors[i] = adj;
        }

        let mut blocks = Vec::new();
        let mut enroll = |mut interior: Vec<usize>, mut boundary: Vec<usize>| {
            // A grounded island needs only local elimination and expansion.
            if (boundary.is_empty() && !interior.iter().any(|&j| grounded[j]))
                || boundary
                    .iter()
                    .any(|&j| a.row(j).binary_search_by_key(&j, |x| x.0).is_err())
            {
                return;
            }
            interior.sort_unstable();
            boundary.sort_unstable();
            // Reserve for a run with one shunt per node and both terminals.
            let branches = Vec::with_capacity(2 * interior.len() + boundary.len());
            blocks.push(Block {
                kind: Kind::Mesh,
                interior,
                boundary,
                branches,
                order: vec![],
                entries: vec![],
            });
        };

        // Keep small connected components intact, including junctions and
        // cycles. Leave only oversized components eligible for subdivision.
        // Keep only a bounded prefix for enrollment. A walk down a long
        // unbuffered run needs at most two pending ends, regardless of length.
        let mut seen = vec![false; n];
        let mut pending = Vec::new();
        for i in 0..n {
            if !candidate[i] || seen[i] {
                continue;
            }
            let mut interior = Vec::new();
            pending.push(i);
            seen[i] = true;
            let mut boundary = Vec::new();
            while let Some(row) = pending.pop() {
                if interior.len() <= MAX_INTERIOR {
                    interior.push(row);
                }
                for &j in neighbors[row] {
                    if !candidate[j] {
                        if interior.len() <= MAX_INTERIOR
                            && boundary.len() <= MAX_BOUNDARY
                            && !boundary.contains(&j)
                        {
                            boundary.push(j);
                        }
                    } else if !seen[j] {
                        seen[j] = true;
                        pending.push(j);
                    }
                }
            }
            if interior.len() <= MAX_INTERIOR && boundary.len() <= MAX_BOUNDARY {
                for &j in &interior {
                    candidate[j] = false;
                }
                enroll(interior, boundary);
            }
        }

        // A run can replace its two end connections with one edge. Stop
        // before a junction would turn that edge into a boundary clique.
        // For the remaining mesh prefer low-degree seeds and bound the
        // dense boundary clique that each local Schur update introduces.
        for degree in 1..=MAX_BOUNDARY {
            for seed in 0..n {
                if candidate[seed] && neighbors[seed].len() == degree {
                    let limit = if degree <= 2 { degree } else { MAX_BOUNDARY };
                    let (interior, boundary) = grow_block(&neighbors, &mut candidate, seed, limit);
                    enroll(interior, boundary);
                }
            }
        }
        let mut owner = vec![None; n];
        for (id, block) in blocks.iter().enumerate() {
            for &j in &block.interior {
                owner[j] = Some(id);
            }
        }

        // Only incidences of eliminated nodes contribute. Boundary-only
        // elements are already present in the original kept submatrix.
        let id = |p: Node, q: Node| {
            let get = |v: Node| owner.get(v.0).copied().flatten();
            get(p).or_else(|| get(q))
        };
        for &(p, q, _, _, g) in &core.linear_branches {
            if p != q {
                if let Some(i) = id(p, q) {
                    blocks[i].branch(p, q).g += g;
                }
            }
        }
        for &(p, q, c) in &core.capacitors {
            if p != q {
                if let Some(i) = id(p, q) {
                    blocks[i].branch(p, q).c += c;
                }
            }
        }
        for block in &mut blocks {
            block.order();
        }
        blocks
    }

    fn device_blocks(circuit: &Circuit, a: &Matrix, full: &NewtonPlan, blocks: &mut Vec<Block>) {
        let core = &circuit.core;
        let mut owners = vec![0usize; a.dim()];
        for layout in core.layouts.iter() {
            // Compact slots are unique even with tied terminals.
            for &row in layout.rows() {
                owners[row] += 1;
            }
        }
        for &row in &core.temperature_rows {
            owners[row] = 0;
        }
        for &node in &core.ic_nodes {
            if node != GROUND {
                owners[node.0] = 0;
            }
        }
        let (pattern, slots) = full.slots();
        for layout in core.layouts.iter() {
            let rows = layout.rows();
            if rows.len() > MAX_INTERIOR + MAX_BOUNDARY {
                continue;
            }
            for row in layout.absolute_storage_rows() {
                owners[row] = 0;
            }
            let mut interior: Vec<_> = layout
                .internal_rows()
                .filter(|&i| {
                    Node(i) != GROUND
                        && owners[i] == 1
                        && a.row(i).iter().all(|&(j, _)| rows.contains(&j))
                        && pattern.row_idx[pattern.col_ptr[i]..pattern.col_ptr[i + 1]]
                            .iter()
                            .all(|j| rows.contains(j))
                })
                .collect();
            let n = interior.len();
            if n == 0 || n > MAX_INTERIOR || rows.len() - n > MAX_BOUNDARY {
                continue;
            }
            interior.sort_unstable();
            let mut boundary: Vec<_> = rows
                .iter()
                .copied()
                .filter(|i| !interior.contains(i))
                .collect();
            boundary.sort_unstable();
            let mut entries = Vec::new();
            for (i, &row) in interior.iter().chain(&boundary).enumerate() {
                let cols = if i < n { rows.len() } else { n };
                for (j, &col) in interior.iter().chain(&boundary).take(cols).enumerate() {
                    if let Ok(k) = a.row(row).binary_search_by_key(&col, |e| e.0) {
                        entries.push((i, j, slots[a.row_slots(row).start + k]));
                    }
                }
            }
            blocks.push(Block {
                kind: Kind::Dense,
                interior,
                entries: Block::dense_slots(n, boundary.len(), entries),
                boundary,
                branches: vec![],
                order: vec![],
            });
        }
    }

    // A degree-bounded capacitor star is a one-interior mesh. Reuse
    // the same checked Schur solve, history RHS moves and back substitution.
    // The plan belongs to this analysis, outside the shared Core caches.
    fn capacitor_stars(a: &Matrix, mesh: &star_mesh::Mesh) -> Option<Arc<Self>> {
        let full = NewtonPlan::analyze(a).ok()?;
        let mut blocks = Vec::with_capacity(mesh.stars.len());
        for star in &mesh.stars {
            let mut block = Block {
                kind: Kind::Mesh,
                interior: vec![star.row],
                boundary: star
                    .legs
                    .iter()
                    .filter(|(p, _)| *p != GROUND)
                    .map(|(p, _)| p.0)
                    .collect(),
                branches: Vec::new(),
                order: Vec::new(),
                entries: Vec::new(),
            };
            for &(node, c) in &star.legs {
                block.branch(Node(star.row), node).c = c;
            }
            blocks.push(block);
        }
        let mut plan = Self::from_blocks(a, &full, blocks, 1)?;
        plan.capacitor_stars = true;
        Some(Arc::new(plan))
    }

    fn build(circuit: &Circuit, a: &Matrix, minimum: usize) -> Option<Arc<Self>> {
        if a.dim() < minimum {
            return None;
        }
        let full = circuit.core.plans.newton_plan.get()?.as_ref().ok()?;
        let blocks = Self::blocks(circuit, a, full);
        let mut plan = Self::from_blocks(a, full, blocks, minimum)?;
        plan.second = second::Plan::build(circuit, &plan);
        Some(Arc::new(plan))
    }

    fn from_blocks(
        a: &Matrix,
        full: &NewtonPlan,
        blocks: Vec<Block>,
        minimum: usize,
    ) -> Option<Self> {
        let eliminated: usize = blocks.iter().map(|b| b.interior.len()).sum();
        // A separator-only plan may have no blocks. An individual block
        // must have an interior, even when it has no boundary.
        if eliminated < minimum || blocks.iter().any(|b| b.interior.is_empty()) {
            return None;
        }
        let mut index = vec![0; a.dim()];
        for b in &blocks {
            for &i in &b.interior {
                index[i] = usize::MAX;
            }
        }
        let mut kept = Vec::with_capacity(a.dim() - eliminated);
        for (i, dst) in index.iter_mut().enumerate() {
            if *dst != usize::MAX {
                *dst = kept.len();
                kept.push(i);
            }
        }
        let mut matrix = Matrix::new(kept.len());
        for (r, &i) in kept.iter().enumerate() {
            for &(j, _) in a.row(i) {
                if index[j] != usize::MAX {
                    matrix.add(r, index[j], 1.);
                }
            }
        }
        for block in &blocks {
            for &i in &block.boundary {
                for &j in &block.boundary {
                    matrix.add(index[i], index[j], 1.);
                }
            }
        }
        matrix.freeze();
        let reduced = ReducedPlan::analyze(&matrix).ok()?;
        let (_, slots) = reduced.slots();
        let (_, original) = full.slots();
        let mut values: Vec<_> = (0..matrix.nnz()).map(|_| Gather::default()).collect();
        let mut rhs = Vec::with_capacity(kept.len());
        for (r, &i) in kept.iter().enumerate() {
            if matrix.row(r).len() == 1 {
                values[slots[matrix.row_slots(r).start]].singleton = true;
            }
            rhs.push(Gather {
                original: Some(i),
                ..Gather::default()
            });
            for s in a.row_slots(i) {
                let c = index[a.column_at(s)];
                if c != usize::MAX {
                    values[slots[matrix.slot(r, c)]].original = Some(original[s]);
                }
            }
        }
        let mut block_schur_targets = vec![Vec::new(); blocks.len()];
        for (id, block) in blocks.iter().enumerate() {
            if block.kind == Kind::Dense {
                block_schur_targets[id].reserve_exact(block.boundary.len().pow(2));
            }
            for (r, &i) in block.boundary.iter().enumerate() {
                rhs[index[i]].terms.push((id, r));
                for (c, &j) in block.boundary.iter().enumerate() {
                    let s = slots[matrix.slot(index[i], index[j])];
                    values[s].terms.push((id, r * block.boundary.len() + c));
                    if block.kind == Kind::Dense {
                        block_schur_targets[id].push(s);
                    }
                }
            }
        }
        // Compare in contiguous CSC order, omitting passive interiors.
        // Split long runs so one changed bit only opens a bounded window.
        let mut inputs: Vec<_> = values
            .iter()
            .enumerate()
            .filter_map(|(dst, src)| Some((src.original?, StampTarget::Boundary(dst))))
            .collect();
        let mut dense_blocks = DirtySlots::new(blocks.len());
        for (id, block) in blocks.iter().enumerate() {
            if block.kind == Kind::Dense {
                dense_blocks.mark(id);
                inputs.extend(block.inputs().map(|s| (s, StampTarget::Dense(id))));
            }
        }
        // A bounded sample selects the bulk path. A miss merely falls
        // through to exact change tracking, never to unchecked reuse.
        const SAMPLE: usize = 24;
        let dense_count = dense_blocks.count();
        let dense_sample = if dense_count >= FACTOR_BLOCKS {
            dense_blocks
                .indices(0, blocks.len())
                .skip(dense_count / (2 * SAMPLE))
                .step_by(dense_count / SAMPLE)
                .take(SAMPLE)
                .collect()
        } else {
            Vec::new()
        };
        // Kept rows and columns retain their original CSC order.
        if dense_count != 0 {
            inputs.sort_unstable_by_key(|&(s, _)| s);
        }
        let stamp_runs = inputs
            .chunk_by(|a, b| a.0 + 1 == b.0)
            .flat_map(|run| run.chunks(64))
            .map(|run| StampRun {
                start: run[0].0,
                targets: run.iter().map(|&(_, target)| target).collect(),
            })
            .collect();
        let mut first = 0;
        let mut scatter: Vec<_> = (0..a.dim())
            .step_by(PAR_MIN_ROWS)
            .map(|start| {
                let end = first + kept[first..].partition_point(|&i| i < start + PAR_MIN_ROWS);
                let rows = first..end;
                first = end;
                Scatter {
                    kept: rows,
                    blocks: Vec::new(),
                    leaves: Vec::new(),
                    split: Vec::new(),
                }
            })
            .collect();
        let mut split_blocks = Vec::new();
        for (id, block) in blocks.iter().enumerate() {
            let chunk = block.interior[0] / PAR_MIN_ROWS;
            if block.is_leaf() {
                scatter[chunk].leaves.push((
                    block.interior[0] % PAR_MIN_ROWS,
                    index[block.boundary[0]],
                    id,
                ));
                continue;
            }
            if block.interior.iter().all(|i| i / PAR_MIN_ROWS == chunk) {
                scatter[chunk].blocks.push(id);
                continue;
            }
            let offset = split_blocks.len() * MAX_INTERIOR;
            split_blocks.push(id);
            for (j, &i) in block.interior.iter().enumerate() {
                scatter[i / PAR_MIN_ROWS]
                    .split
                    .push((i % PAR_MIN_ROWS, offset + j));
            }
        }
        let batches = blocks.len().div_ceil(FACTOR_BLOCKS);
        let schedule = GatherSchedule::new(&values, &rhs, batches);
        // A chord has the same producers but no matrix destinations.
        let rhs_schedule = GatherSchedule::new(&[], &rhs, batches);
        // Budget a lane for roughly 1024 small private blocks, fewer for
        // larger local factorizations. Keep the cache batches independent.
        let factor_work = blocks
            .iter()
            .map(|block| {
                let n = block.interior.len();
                let m = block.boundary.len();
                (n * (n + m).pow(2)).clamp(24, 96)
            })
            .sum();
        // Uniform RC runs often repeat the same local solve many times.
        // Each chunk computes its own first pivot sequence independently.
        let repeat_mesh: Vec<_> = (0..blocks.len())
            .map(|i| !i.is_multiple_of(BLOCKS_PER_CHUNK) && blocks[i].same_mesh(&blocks[i - 1]))
            .collect();
        let repeat_boundary = (0..blocks.len())
            .map(|i| repeat_mesh[i] && blocks[i].boundary == blocks[i - 1].boundary)
            .collect();
        Some(Self {
            capacitor_stars: false,
            full: full.clone(),
            repeat_mesh,
            repeat_boundary,
            index,
            scatter,
            split_blocks,
            stamp_runs,
            dense_blocks,
            dense_sample,
            block_schur_targets,
            blocks,
            kept,
            matrix,
            symbolic: reduced,
            schedule,
            values,
            rhs,
            rhs_schedule,
            factor_work,
            second: None,
        })
    }
}

type Interior = [f64; MAX_INTERIOR];
#[cfg(test)]
type Square = [Interior; MAX_INTERIOR];

#[derive(Debug, Default, Clone)]
struct Rook {
    // Local permutations index at most eight interior rows.
    p: [u8; MAX_INTERIOR],
    q: [u8; MAX_INTERIOR],
}

impl Rook {
    fn factor<const N: usize>(&mut self, d: &mut [[f64; N]; N], n: usize) -> Result<[[f64; N]; N]> {
        let mut a = d.map(|row| row.map(f64::abs));
        if a.iter().any(|row| row.iter().any(|v| !v.is_finite())) {
            return Err(error("nonfinite OSDI interior matrix"));
        }
        if N == 1 {
            // A scalar block keeps its zero-initialized permutations.
            if d[0][0] == 0. {
                return Err(error("invalid OSDI interior pivot"));
            }
            return Ok(a);
        }
        if N == 2 {
            // The second column can win only by exceeding both entries
            // in the first. One more row comparison then ends the search.
            let mut r = usize::from(a[1][0] > a[0][0]);
            let c = usize::from(a[r][1] > a[r][0]);
            if c == 1 && a[1 - r][1] > a[r][1] {
                r = 1 - r;
            }
            self.p[..2].copy_from_slice(&[r as u8, (1 - r) as u8]);
            self.q[..2].copy_from_slice(&[c as u8, (1 - c) as u8]);
            let pivot = d[r][c];
            if pivot == 0. {
                return Err(error("invalid OSDI interior pivot"));
            }
            let upper = d[r][1 - c];
            let lower = d[1 - r][c] / pivot;
            let last = d[1 - r][1 - c] - lower * upper;
            // Neither operand has prior cancellation at the first pivot.
            let term = lower.abs() * upper.abs();
            let last_bound = a[1 - r][1 - c] + (term + term);
            if !last.is_finite() || last == 0. || last.abs() <= PIVOT_TAU * last_bound {
                return Err(error("invalid OSDI interior pivot"));
            }
            d[0][0] = pivot;
            d[0][1] = upper;
            d[1][0] = lower;
            d[1][1] = last;
            a[0][0] = pivot.abs();
            a[0][1] = upper.abs();
            a[1][0] = lower.abs();
            a[1][1] = last_bound;
            return Ok(a);
        }
        self.p = std::array::from_fn(|i| i as u8);
        self.q = self.p;
        for s in 0..n {
            // Scan in ascending order, moving only on strict improvement.
            let (mut r, mut c) = (s, s);
            // A diagonal maximum in both directions wins every tie.
            let diag = d[s][s].abs();
            if d[s + 1..n].iter().any(|row| row[s].abs() > diag)
                || d[s][s + 1..n].iter().any(|v| v.abs() > diag)
            {
                loop {
                    for i in s..n {
                        if d[i][c].abs() > d[r][c].abs() {
                            r = i;
                        }
                    }
                    let prev = c;
                    for j in s..n {
                        if d[r][j].abs() > d[r][c].abs() {
                            c = j;
                        }
                    }
                    if prev == c {
                        break;
                    }
                }
            }
            let p = d[r][c];
            if !p.is_finite() || p == 0. || p.abs() <= PIVOT_TAU * a[r][c] {
                return Err(error("invalid OSDI interior pivot"));
            }
            if r != s {
                self.p.swap(s, r);
                d.swap(s, r);
                a.swap(s, r);
            }
            if c != s {
                self.q.swap(s, c);
                for i in 0..n {
                    d[i].swap(s, c);
                    a[i].swap(s, c);
                }
            }
            for i in s + 1..n {
                let l = d[i][s] / p;
                d[i][s] = l;
                a[i][s] /= p.abs();
                for j in s + 1..n {
                    let term = l * d[s][j];
                    d[i][j] -= term;
                    // Propagate cancellation in either factor without
                    // multiplying two potentially inflated bounds.
                    let t1 = if l != 0. { l.abs() * a[s][j] } else { 0. };
                    let t2 = if d[s][j] != 0. {
                        a[i][s] * d[s][j].abs()
                    } else {
                        0.
                    };
                    a[i][j] += t1 + t2;
                }
            }
        }
        Ok(a)
    }

    #[inline]
    fn solve<const N: usize>(&self, lu: &[f64], n: usize, b: &[f64; N]) -> [f64; N] {
        if N == 1 {
            return [b[0] / lu[0]; N];
        }
        if N == 2 {
            let first = b[self.p[0] as usize];
            // Keep the initial +0 even for a single product of -0.
            let second = (b[self.p[1] as usize] - (0. + lu[2] * first)) / lu[3];
            let first = (first - (0. + lu[1] * second)) / lu[0];
            let mut x = [first; N];
            x[self.q[1] as usize] = second;
            return x;
        }
        let mut y = [0.; N];
        // Subtract each dot product once. Starting each sum at +0 preserves
        // a -0 RHS even when a missing entry multiplies a negative value.
        for i in 0..n {
            let start = i * n;
            let mut sum = 0.;
            for j in 0..i {
                sum += lu[start + j] * y[j];
            }
            y[i] = b[self.p[i] as usize] - sum;
        }
        let mut x = [0.; N];
        for i in (0..n).rev() {
            let start = i * n;
            let mut sum = 0.;
            for j in i + 1..n {
                sum += lu[start + j] * y[j];
            }
            y[i] = (y[i] - sum) / lu[start + i];
            x[self.q[i] as usize] = y[i];
        }
        x
    }

    // Carry the LU majorant through both substitutions so cancellation in
    // a factor or an intermediate solution cannot hide a Schur pivot's scale.
    #[inline]
    fn solve_scaled<const N: usize>(
        &self,
        lu: &[f64],
        lu_scale: &[[f64; N]; N],
        n: usize,
        b: &[f64; N],
    ) -> ([f64; N], [f64; N]) {
        let x = self.solve(lu, n, b);
        if N == 1 {
            return (x, [x[0].abs(); N]);
        }
        if N == 2 {
            let first = b[self.p[0] as usize].abs();
            let second = (b[self.p[1] as usize].abs() + lu_scale[1][0] * first) / lu[3].abs();
            // The last division may overflow even with finite inputs.
            // An absent upper coupling contributes zero in that case.
            let upper = if lu_scale[0][1] == 0. {
                0.
            } else {
                lu_scale[0][1] * second
            };
            let mut sx = [(first + upper) / lu[0].abs(); N];
            sx[self.q[1] as usize] = second;
            return (x, sx);
        }
        let mut sy = [0.; N];
        for i in 0..n {
            let mut sum = 0.;
            for j in 0..i {
                if lu_scale[i][j] != 0. && sy[j] != 0. {
                    sum += lu_scale[i][j] * sy[j];
                }
            }
            sy[i] = b[self.p[i] as usize].abs() + sum;
        }
        let mut sx = [0.; N];
        for i in (0..n).rev() {
            let mut sum = 0.;
            for j in i + 1..n {
                if lu_scale[i][j] != 0. && sy[j] != 0. {
                    sum += lu_scale[i][j] * sy[j];
                }
            }
            sy[i] = (sy[i] + sum) / lu[i * n + i].abs();
            sx[self.q[i] as usize] = sy[i];
        }
        (x, sx)
    }
}

// A cutback and its parent rung can alternate. Keep the other rung's
// five-row factors, including the permutations and Schur bounds. Neither
// the source history nor a solved correction belongs to this cache.
#[derive(Debug, Default)]
struct FiveRowCache {
    key: Vec<u64>,
    alternate_key: Vec<u64>,
    data: Box<[f64]>,
    rook: Rook,
    checked: bool,
}

// The m*m Schur terms come first for direct gather indexing.
// Mesh: terms, n*(n+m) weights. Dense: terms, scales, LU, X, F.
#[derive(Debug)]
struct Output {
    data: Box<[f64]>,
    scale_offset: usize,
    five: Option<Box<FiveRowCache>>,
    // Positive, non-ground mesh weights in local node order. A new
    // coefficient can open a link, so rebuild the mask at each pivot.
    incident: [u32; MAX_INTERIOR],
    rook: Rook,
    mesh_inputs: [u64; MAX_INTERIOR],
    total: [f64; MAX_INTERIOR],
    r: [f64; MAX_INTERIOR],
    checked_scales: bool,
    transfer: [Option<f64>; MAX_BOUNDARY],
    #[cfg(test)]
    eliminations: usize,
    #[cfg(test)]
    rhs_moves: usize,
    #[cfg(test)]
    factorizations: usize,
}

impl Output {
    fn new(block: &Block) -> Self {
        let n = block.interior.len();
        let m = block.boundary.len();
        let dense = block.kind == Kind::Dense;
        let len = m * m + n * (n + m) + if dense { m * (m + n) } else { 0 };
        Self {
            data: vec![0.; len].into_boxed_slice(),
            five: None,
            scale_offset: if dense { m * m } else { 0 },
            incident: [0; MAX_INTERIOR],
            rook: Rook::default(),
            mesh_inputs: [0; MAX_INTERIOR],
            total: [0.; MAX_INTERIOR],
            r: [0.; MAX_INTERIOR],
            checked_scales: true,
            transfer: [None; MAX_BOUNDARY],
            #[cfg(test)]
            eliminations: 0,
            #[cfg(test)]
            rhs_moves: 0,
            #[cfg(test)]
            factorizations: 0,
        }
    }

    fn neighbors(mut edges: u32) -> impl Iterator<Item = usize> {
        std::iter::from_fn(move || {
            if edges == 0 {
                return None;
            }
            let j = edges.trailing_zeros() as usize;
            edges &= edges - 1;
            Some(j)
        })
    }

    #[cfg(test)]
    fn weight(&self, k: usize, j: usize, block: &Block) -> f64 {
        let m = block.boundary.len();
        self.data[m * m + k * (block.interior.len() + m) + j]
    }

    fn eliminate(&mut self, block: &Block, coefficient: f64) -> Result<()> {
        #[cfg(test)]
        {
            self.eliminations += 1;
        }
        let n = block.interior.len();
        let m = block.boundary.len();
        let ground = n + m;
        let (u, weights) = self.data.split_at_mut(m * m);
        // A link can open on a cutback. Keep even inactive cached weights
        // identical to a freshly allocated output.
        weights.fill(0.);
        let mut y = [0.; 361];
        let slot = |i: usize, j: usize| i.min(j) * LOCAL + i.max(j);
        for e in &block.branches {
            let v = e.g + coefficient * e.c;
            if !v.is_finite() || v < 0. {
                return Err(error("invalid passive branch admittance"));
            }
            y[slot(e.a, e.b)] = v;
        }
        // Off-diagonals are assigned below. Only the diagonal accumulates.
        for b in 0..block.boundary.len() {
            u[b * m + b] = 0.;
        }
        let mut remaining = [true; LOCAL];
        for &k in block.pivots() {
            remaining[k] = false;
            let mut total = 0.;
            let mut live = 0;
            for j in 0..=ground {
                if remaining[j] {
                    let g = y[slot(k, j)];
                    total += g;
                    if g > 0. {
                        live |= 1 << j;
                    }
                }
            }
            if !total.is_finite() || total <= 0. {
                return Err(error("invalid passive elimination pivot"));
            }
            self.total[k] = total;
            // Only divide live links. Visit j in ascending order so each
            // pair i < j still uses g_ki * (g_kj / total). Ground is last
            // and participates in fill but never in RHS replay.
            let mut incident = 0;
            for j in Self::neighbors(live) {
                let g = y[slot(k, j)];
                let weight = g / total;
                if weight == 0. {
                    continue;
                }
                for i in Self::neighbors(incident) {
                    y[slot(i, j)] += y[slot(k, i)] * weight;
                }
                if j < ground {
                    incident |= 1 << j;
                    weights[k * ground + j] = weight;
                    if j >= n {
                        let b = j - n;
                        u[b * m + b] += g * weight;
                    }
                }
            }
            self.incident[k] = incident;
        }
        for i in n..ground {
            for j in i + 1..ground {
                let v = y[slot(i, j)];
                u[(i - n) * m + j - n] = v;
                u[(j - n) * m + i - n] = v;
            }
        }
        Ok(())
    }

    // Chords replay exactly the same RHS moves with new pivot right sides.
    // Absent edges must not add a positive zero to a negative zero.
    fn move_rhs(&mut self, block: &Block, rhs: &[f64]) {
        #[cfg(test)]
        {
            self.rhs_moves += 1;
        }
        let n = block.interior.len();
        let m = block.boundary.len();
        for (j, &i) in block.interior.iter().enumerate() {
            self.r[j] = rhs[i];
            self.mesh_inputs[j] = rhs[i].to_bits();
        }
        self.transfer[..m].fill(None);
        let weights = &self.data[m * m..];
        for &k in block.pivots() {
            let row = &weights[k * (n + m)..];
            let b = self.r[k];
            for j in Self::neighbors(self.incident[k]) {
                let term = row[j] * b;
                if j < n {
                    self.r[j] += term;
                } else {
                    let dest = &mut self.transfer[j - n];
                    *dest = Some(dest.map_or(term, |v| v + term));
                }
            }
            // No later pivot writes here. Cache the quotient only after
            // the transfers, leaving expansion's boundary sum unchanged.
            self.r[k] = b / self.total[k];
        }
    }

    // One pivot and one port pack [Schur term, diagonal, port weight].
    // Opening the link must remove the transfer, even for a zero RHS.
    fn leaf_weight(&self) -> Option<f64> {
        (self.incident[0] != 0).then(|| self.data[2])
    }

    #[inline(always)]
    fn mesh_rhs(&mut self, block: &Block, rhs: &[f64], reuse: bool, previous: Option<&Self>) {
        if block.is_leaf() {
            let b = rhs[block.interior[0]];
            if !reuse || self.mesh_inputs[0] != b.to_bits() {
                #[cfg(test)]
                {
                    self.rhs_moves += 1;
                }
                self.mesh_inputs[0] = b.to_bits();
                self.transfer[0] = self.leaf_weight().map(|w| w * b);
                self.r[0] = b / self.total[0];
            }
        } else {
            self.replay_mesh(block, rhs, reuse, previous);
        }
    }

    fn replay_mesh(&mut self, block: &Block, rhs: &[f64], reuse: bool, previous: Option<&Self>) {
        let matches = |out: &Self| {
            block
                .interior
                .iter()
                .zip(&out.mesh_inputs)
                .all(|(&i, &bits)| rhs[i].to_bits() == bits)
        };
        if reuse && matches(self) {
            return;
        }
        // A repeated mesh has the same pivots at this coefficient. Only
        // copy the fixed-size result when it saves several substitutions.
        if block.interior.len() >= 4 {
            if let Some(src) = previous.filter(|out| matches(out)) {
                self.mesh_inputs = src.mesh_inputs;
                self.r = src.r;
                self.transfer = src.transfer;
                return;
            }
        }
        self.move_rhs(block, rhs);
    }

    fn replay_rhs(
        &mut self,
        block: &Block,
        rhs: &[f64],
        reuse_mesh: bool,
        previous: Option<&Self>,
    ) -> Result<&[Option<f64>]> {
        match block.kind {
            Kind::Mesh => self.mesh_rhs(block, rhs, reuse_mesh, previous),
            Kind::Dense => self.dense(block, &[], rhs, None)?,
        }
        Ok(&self.transfer[..block.boundary.len()])
    }

    fn stamp_dense(
        &mut self,
        block: &Block,
        values: &[f64],
        rhs: &[f64],
        k: u64,
        policy: RankPolicy,
    ) -> Result<()> {
        if block.interior.len() != 5 {
            return self.dense(block, values, rhs, Some(policy));
        }
        let cache = self.five.get_or_insert_with(Default::default);
        // The block layout is immutable. Include every present interior
        // and coupling slot, even on a bulk refresh at unchanged k.
        let key = std::iter::once(k).chain(block.inputs().map(|s| values[s].to_bits()));
        if cache.key.first().is_some_and(|&old| old != k) {
            if cache.data.is_empty() {
                cache.data = vec![0.; self.data.len()].into_boxed_slice();
            }
            std::mem::swap(&mut cache.key, &mut cache.alternate_key);
            std::mem::swap(&mut cache.data, &mut self.data);
            std::mem::swap(&mut cache.rook, &mut self.rook);
            std::mem::swap(&mut cache.checked, &mut self.checked_scales);
        }
        if (self.checked_scales || policy == RankPolicy::InteriorNewton)
            && cache.key.iter().copied().eq(key.clone())
        {
            return self.dense_sized::<5>(block, values, rhs, None);
        }
        // Publish only complete factors. An error can leave partial pivots.
        cache.key.clear();
        self.dense_sized::<5>(block, values, rhs, Some(policy))?;
        self.five.as_mut().unwrap().key.extend(key);
        Ok(())
    }

    fn dense(
        &mut self,
        block: &Block,
        values: &[f64],
        rhs: &[f64],
        stamp: Option<RankPolicy>,
    ) -> Result<()> {
        // A private drain and/or source needs only one or two pivots. Size
        // the temporary matrices and substitutions to those active rows.
        match block.interior.len() {
            1 => self.dense_sized::<1>(block, values, rhs, stamp),
            2 => self.dense_sized::<2>(block, values, rhs, stamp),
            3 => self.dense_sized::<3>(block, values, rhs, stamp),
            4 => self.dense_sized::<4>(block, values, rhs, stamp),
            5 => self.dense_sized::<5>(block, values, rhs, stamp),
            _ => self.dense_sized::<MAX_INTERIOR>(block, values, rhs, stamp),
        }
    }

    fn dense_sized<const N: usize>(
        &mut self,
        block: &Block,
        values: &[f64],
        rhs: &[f64],
        stamp: Option<RankPolicy>,
    ) -> Result<()> {
        let n = if N == MAX_INTERIOR {
            block.interior.len()
        } else {
            N
        };
        assert_eq!(block.interior.len(), n);
        let rook = &mut self.rook;
        let m = block.boundary.len();
        let (u, rest) = self.data.split_at_mut(m * m);
        let (scales, rest) = rest.split_at_mut(m * m);
        let (lu, rest) = rest.split_at_mut(n * n);
        let (wb, f) = rest.split_at_mut(n * m);
        let product = |row: &[f64], x: &[f64; N]| {
            let mut sum = 0.;
            for j in 0..n {
                sum += row[j] * x[j];
            }
            sum
        };
        if let Some(policy) = stamp {
            self.checked_scales = policy != RankPolicy::InteriorNewton;
            let (diagonal, rest) = block.entries.split_at(n * n);
            let (e, coupling) = rest.split_at(n * m);
            let load = |slot: usize| if slot == usize::MAX { 0. } else { values[slot] };
            let vector = |slots: &[usize]| -> [f64; N] {
                if N != MAX_INTERIOR {
                    slots.first_chunk::<N>().unwrap().map(load)
                } else {
                    std::array::from_fn(|j| if j < n { load(slots[j]) } else { 0. })
                }
            };
            let mut rows = diagonal.chunks_exact(n);
            let mut d: [[f64; N]; N] = std::array::from_fn(|_| rows.next().map_or([0.; N], vector));
            for (v, &slot) in f.iter_mut().zip(coupling) {
                *v = load(slot);
                if !v.is_finite() {
                    return Err(error("nonfinite OSDI block"));
                }
            }
            #[cfg(test)]
            {
                self.factorizations += 1;
            }
            let lu_scale = rook.factor(&mut d, n)?;
            if n == N {
                lu.copy_from_slice(d.as_flattened());
            } else {
                for (dst, src) in lu.chunks_exact_mut(n).zip(&d) {
                    dst.copy_from_slice(&src[..n]);
                }
            }
            for (c, slots) in e.chunks_exact(n).enumerate() {
                let col = vector(slots);
                if col.iter().any(|v| !v.is_finite()) {
                    return Err(error("nonfinite OSDI block"));
                }
                let x = if self.checked_scales {
                    // Carry substitution and dot-product cancellation into
                    // the checked Schur bounds, excluding absent factors.
                    let (x, sx) = rook.solve_scaled(lu, &lu_scale, n, &col);
                    let mut dst = c;
                    for row in f.chunks_exact(n) {
                        let mut bound = 0.;
                        for j in 0..n {
                            if row[j] != 0. && sx[j] != 0. {
                                bound += row[j].abs() * sx[j];
                            }
                        }
                        scales[dst] = bound;
                        u[dst] = product(row, &x);
                        dst += m;
                    }
                    x
                } else {
                    let x = rook.solve(lu, n, &col);
                    let mut dst = c;
                    for row in f.chunks_exact(n) {
                        u[dst] = product(row, &x);
                        dst += m;
                    }
                    x
                };
                let mut dst = c;
                for &v in &x[..n] {
                    wb[dst] = v;
                    dst += m;
                }
            }
        }
        // A bounds-only refresh leaves the current correction untouched.
        if rhs.is_empty() {
            return Ok(());
        }
        let b = std::array::from_fn(|i| if i < n { rhs[block.interior[i]] } else { 0. });
        let solved = rook.solve(lu, n, &b);
        self.r[..n].copy_from_slice(&solved[..n]);
        for (transfer, row) in self.transfer.iter_mut().zip(f.chunks_exact(n)) {
            // The shared gather adds transfers, so store -w.
            *transfer = Some(-product(row, &solved));
        }
        Ok(())
    }

    #[cfg(test)]
    fn expand(&self, block: &Block, x: &[f64]) -> Interior {
        self.expand_with(block, |i| x[i])
    }

    fn expand_with(&self, block: &Block, value_at: impl Fn(usize) -> f64) -> Interior {
        let mut interior = [0.; MAX_INTERIOR];
        let n = block.interior.len();
        let m = block.boundary.len();
        if block.kind == Kind::Dense {
            if m == 0 {
                return self.r;
            }
            let wb = &self.data[2 * m * m + n * n..][..n * m];
            // Resolve each boundary through the (possibly two-level)
            // compact solution just once, in the original column order.
            if m == 1 {
                let x = value_at(block.boundary[0]);
                for ((v, &r), &weight) in interior.iter_mut().zip(&self.r).zip(wb) {
                    *v = r - (0. + weight * x);
                }
            } else if n == 1 {
                let mut sum = 0.;
                for (&weight, &col) in wb.iter().zip(&block.boundary) {
                    sum += weight * value_at(col);
                }
                interior[0] = self.r[0] - sum;
            } else {
                let mut boundary = [0.; MAX_BOUNDARY];
                for (v, &col) in boundary.iter_mut().zip(&block.boundary) {
                    *v = value_at(col);
                }
                let mut rows = wb;
                for (v, &r) in interior[..n].iter_mut().zip(&self.r) {
                    let (row, rest) = rows.split_at(m);
                    rows = rest;
                    let mut sum = 0.;
                    for (&weight, &x) in row.iter().zip(&boundary) {
                        sum += weight * x;
                    }
                    *v = r - sum;
                }
            }
            return interior;
        }
        // Resolve compact boundary coordinates once. The incident mask
        // still selects only live links, in ascending local column order.
        let mut local = [0.; MAX_INTERIOR + MAX_BOUNDARY];
        for (v, &i) in local[n..].iter_mut().zip(&block.boundary) {
            *v = value_at(i);
        }
        let weights = &self.data[m * m..];
        for &k in block.pivots().iter().rev() {
            // The additive identity must also preserve an all-negative-zero
            // sum, including a pivot with no remaining neighbors.
            let mut sum = -0.;
            let row = &weights[k * (n + m)..];
            for j in Self::neighbors(self.incident[k]) {
                sum += row[j] * local[j];
            }
            local[k] = sum + self.r[k];
        }
        interior[..n].copy_from_slice(&local[..n]);
        interior
    }
}

fn finite_solution(y: &[f64]) -> Result<()> {
    if crate::linear::all_finite(y) {
        Ok(())
    } else {
        Err(error("nonfinite condensed solution"))
    }
}

fn phase_workers(len: usize, minimum: usize, workers: usize) -> usize {
    if len >= minimum {
        workers
    } else {
        1
    }
}

// Preserve sorted CSC rows for match_columns. A frozen slot with a zero
// derivative cannot supply a pivot, even if it never saw cancellation.
fn has_resolved_matching(
    pattern: &CscPattern,
    values: &[f64],
    cancelled: impl Fn(usize) -> bool,
    matching_slots: &mut Vec<usize>,
) -> bool {
    // A matching remains a witness on this frozen pattern as long as
    // each of its edges still resolves. Other edges may change freely.
    let resolved = |k: usize| values[k] != 0. && !cancelled(k);
    if matching_slots.len() == pattern.n && matching_slots.iter().copied().all(resolved) {
        return true;
    }
    let mut col_ptr = Vec::with_capacity(pattern.n + 1);
    let mut row_idx = Vec::with_capacity(pattern.row_idx.len());
    col_ptr.push(0);
    for column in pattern.col_ptr.windows(2) {
        for (offset, &row) in pattern.row_idx[column[0]..column[1]].iter().enumerate() {
            if resolved(column[0] + offset) {
                row_idx.push(row);
            }
        }
        col_ptr.push(row_idx.len());
    }
    let Ok(rows) = match_columns(&CscPattern {
        n: pattern.n,
        col_ptr,
        row_idx,
    }) else {
        return false;
    };
    matching_slots.clear();
    for (col, row) in pattern.col_ptr.windows(2).zip(rows) {
        let offset = pattern.row_idx[col[0]..col[1]].binary_search(&row).unwrap();
        matching_slots.push(col[0] + offset);
    }
    true
}

// Jobs own word-aligned CSC slices. A shared slot is visited once even
// when its original entry and several contributing blocks all changed.
#[derive(Debug, Default)]
pub(super) struct DirtySlots(Vec<u64>);

impl DirtySlots {
    pub(super) fn new(len: usize) -> Self {
        Self(vec![0; len.div_ceil(64)])
    }

    pub(super) fn words(&self) -> &[u64] {
        &self.0
    }

    pub(super) fn words_mut(&mut self) -> &mut [u64] {
        &mut self.0
    }

    pub(super) fn reset_len(&mut self, len: usize) {
        self.0.clear();
        self.0.resize(len.div_ceil(64), 0);
    }

    pub(super) fn clear(&mut self) {
        self.0.fill(0);
    }

    pub(super) fn mark(&mut self, slot: usize) -> bool {
        let word = &mut self.0[slot / 64];
        let mask = 1 << (slot % 64);
        let fresh = *word & mask == 0;
        *word |= mask;
        fresh
    }

    fn mark_all(&mut self, len: usize) {
        self.0.fill(u64::MAX);
        if !len.is_multiple_of(64) {
            *self.0.last_mut().unwrap() = (1 << (len % 64)) - 1;
        }
    }

    fn union_with(&mut self, other: &Self) {
        for (dst, &src) in self.0.iter_mut().zip(&other.0) {
            *dst |= src;
        }
    }

    fn contains(&self, slot: usize) -> bool {
        self.0[slot / 64] & (1 << (slot % 64)) != 0
    }

    fn count(&self) -> usize {
        self.0.iter().map(|bits| bits.count_ones() as usize).sum()
    }

    pub(super) fn cap_lanes(&self, lanes: usize, chunk_size: usize) -> usize {
        assert_eq!(chunk_size % 64, 0);
        if lanes <= 1 {
            return lanes;
        }
        self.0
            .chunks(chunk_size / 64)
            .filter(|chunk| chunk.iter().any(|&word| word != 0))
            .take(lanes)
            .count()
            .max(1)
    }

    pub(super) fn indices(&self, start: usize, len: usize) -> impl Iterator<Item = usize> + '_ {
        assert_eq!(start % 64, 0);
        self.0[start / 64..][..len.div_ceil(64)]
            .iter()
            .copied()
            .enumerate()
            .flat_map(|(word, mut bits)| {
                std::iter::from_fn(move || {
                    if bits == 0 {
                        return None;
                    }
                    let bit = bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    Some(word * 64 + bit)
                })
            })
    }
}

pub(super) fn gather_slots(
    dirty: Option<&DirtySlots>,
    start: usize,
    len: usize,
    visit: impl FnMut(usize) -> Result<()>,
) -> Result<()> {
    match dirty {
        Some(set) => set.indices(start, len).try_for_each(visit),
        None => (0..len).try_for_each(visit),
    }
}

// Pack only the first mesh of each repeated run, in elimination order.
// Each factor job owns its buffers, including on eviction and refill.
#[derive(Debug, Default)]
struct MeshBatch {
    data: Vec<f64>,
    pivots: Vec<(Interior, [u32; MAX_INTERIOR])>,
}

#[derive(Debug, Default, Clone, Copy)]
struct CancelCounts {
    strict: usize,
    fast: usize,
}

#[derive(Debug, Default)]
struct MeshCache {
    keys: [Option<u64>; MESH_CACHE_SLOTS],
    next: usize,
    batches: Vec<[MeshBatch; MESH_CACHE_SLOTS]>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Refresh {
    Unchanged,
    Partial,
    Full,
}

#[derive(Debug)]
pub(super) struct State {
    #[cfg(any(test, feature = "profiling-counters"))]
    pub(super) phase_stats: ReducePhaseStats,
    plan: Arc<Plan>,
    outputs: Vec<Output>,
    split_solution: Vec<Interior>,
    mesh_cache: MeshCache,
    // Distinct full stamps can reduce to identical Schur complements.
    full_values: Vec<f64>,
    dense_dirty: DirtySlots,
    // Union of blocks refactored since the last checked reduction.
    deferred: DirtySlots,
    dirty: DirtySlots,
    cancel_counts: Vec<CancelCounts>,
    has_fast_cancel: bool,
    has_strict_cancel: bool,
    red: Vec<f64>,
    cancel_scales: Vec<f64>,
    matching_slots: Vec<usize>,
    rhs_red: Vec<f64>,
    solution: Vec<f64>,
    lu: Option<ReducedLu>,
    second: Option<second::State>,
    // A new stamp clears chord eligibility immediately, but the last
    // successful reduction can still match once assembly has finished.
    reduction: Option<(u64, RankPolicy)>,
    #[cfg(test)]
    rhs_solves: u64,
    #[cfg(test)]
    rhs_replay_on_helper: AtomicBool,
    #[cfg(test)]
    rank_verifications: usize,
    pub(super) valid: bool,
    rank_warning: bool,
    failures: usize,
}

impl State {
    fn new(plan: Arc<Plan>, workers: usize) -> Result<Self> {
        // If the separator pattern lacks a matching, retain the first
        // complement just as for a rejected second-level pivot.
        let second = plan
            .second
            .as_ref()
            .and_then(|p| second::State::new(p, workers).ok());
        let lu = if second.is_none() {
            Some(ReducedLu::new(&plan.matrix, &plan.symbolic, workers)?)
        } else {
            None
        };
        Ok(Self {
            #[cfg(any(test, feature = "profiling-counters"))]
            phase_stats: ReducePhaseStats::default(),
            outputs: plan.blocks.iter().map(Output::new).collect(),
            split_solution: vec![[0.; MAX_INTERIOR]; plan.split_blocks.len()],
            mesh_cache: MeshCache {
                batches: plan
                    .blocks
                    .chunks(FACTOR_BLOCKS)
                    .map(|_| Default::default())
                    .collect(),
                ..Default::default()
            },
            full_values: vec![0.; plan.full.slots().1.len()],
            dense_dirty: DirtySlots::new(plan.blocks.len()),
            deferred: DirtySlots::new(plan.blocks.len()),
            dirty: DirtySlots::new(plan.values.len()),
            cancel_counts: vec![CancelCounts::default(); plan.schedule.matrix.len()],
            has_fast_cancel: false,
            has_strict_cancel: false,
            red: vec![0.; plan.values.len()],
            cancel_scales: vec![0.; plan.values.len()],
            matching_slots: Vec::new(),
            rhs_red: vec![0.; plan.kept.len()],
            solution: Vec::with_capacity(plan.kept.len()),
            plan,
            lu,
            second,
            reduction: None,
            #[cfg(test)]
            rhs_solves: 0,
            #[cfg(test)]
            rhs_replay_on_helper: AtomicBool::new(false),
            #[cfg(test)]
            rank_verifications: 0,
            valid: false,
            rank_warning: false,
            failures: 0,
        })
    }

    pub(super) fn active(&self) -> bool {
        self.failures < 8
    }

    /// Drain both elimination levels into the workspace totals.
    pub(super) fn flush_lu_updates(&mut self, total: &mut LuUpdates) {
        let second = self.second.as_mut().map(second::State::lu);
        for reduced in self.lu.iter_mut().chain(second) {
            reduced.lu.flush_updates(total);
        }
    }

    /// Shape of the factor that served the last solve, with its level.
    pub(super) fn lu_shape(&mut self) -> Option<(&'static str, crate::sparse_lu::FactorShape)> {
        if let Some(second) = self.second.as_mut().filter(|s| s.active()) {
            return Some(("condense2", second.lu().numeric().shape()?));
        }
        Some(("condense1", self.lu.as_mut()?.numeric().shape()?))
    }

    pub(super) fn reset(&mut self) {
        self.valid = false;
        self.reduction = None;
        if let Some(lu) = &mut self.lu {
            lu.reset();
        }
        if let Some(second) = &mut self.second {
            second.reset();
        }
    }

    fn matches_chord(&mut self, k: f64) -> bool {
        if let Some(second) = self.second.as_mut().filter(|s| s.active()) {
            second.matches_chord(k)
        } else {
            self.lu
                .as_mut()
                .is_some_and(|lu| lu.matches_chord(k, &self.red))
        }
    }

    // The assembler supplies a flat CSC, without a list of writes. Compare
    // runs bitwise (including signed zeros) before touching any block data.
    // Only dirty blocks fan out to Schur gathers, each in original term order.
    fn mark_inputs(&mut self, values: &[f64]) -> bool {
        let mut changed = false;
        // The saved stamp belongs to this exact k. Passive gaps cannot
        // change, so the run comparison is also the stamp equality test.
        for run in &self.plan.stamp_runs {
            let range = run.start..run.start + run.targets.len();
            let old = &mut self.full_values[range.clone()];
            let new = &values[range];
            if crate::sparse_lu::same_stamp(old, new) {
                continue;
            }
            changed = true;
            for ((prev, &v), &target) in old.iter_mut().zip(new).zip(&run.targets) {
                if prev.to_bits() == v.to_bits() {
                    continue;
                }
                *prev = v;
                match target {
                    StampTarget::Dense(id) => {
                        self.dense_dirty.mark(id);
                    }
                    StampTarget::Boundary(dst) => {
                        self.dirty.mark(dst);
                    }
                }
            }
        }
        changed
    }

    fn widespread_changes(&self, values: &[f64]) -> bool {
        let sample = &self.plan.dense_sample;
        if sample.is_empty() {
            return false;
        }
        let mut changed = 0;
        for &id in sample {
            if self.plan.blocks[id]
                .inputs()
                .any(|slot| self.full_values[slot].to_bits() != values[slot].to_bits())
            {
                changed += 1;
                if changed * 2 >= sample.len() {
                    return true;
                }
            }
        }
        false
    }

    // A checked chord already passed same_full_stamp. It only needs the
    // deferred scale work, with no second comparison of the CSC.
    fn refresh_stamp(
        &mut self,
        values: Option<&[f64]>,
        same_k: bool,
        policy: RankPolicy,
    ) -> Refresh {
        self.dirty.clear();
        self.dense_dirty.clear();
        let fast = policy == RankPolicy::InteriorNewton;
        let rebuild = !fast && matches!(self.reduction, Some((_, RankPolicy::InteriorNewton)));
        // A checked pass can owe most blocks even with an identical stamp.
        let bulk_bounds = rebuild
            && !self.plan.dense_sample.is_empty()
            && self.deferred.count() * 2 >= self.plan.dense_blocks.count();
        if !same_k || bulk_bounds || values.is_some_and(|input| self.widespread_changes(input)) {
            // The factor jobs save the complete stamp. Neither level
            // needs per-slot invalidation when all gathers are rebuilt.
            self.deferred.clear();
            if fast {
                self.deferred.0.copy_from_slice(&self.plan.dense_blocks.0);
            }
            return Refresh::Full;
        }
        if values.is_none() && !rebuild {
            return Refresh::Unchanged;
        }
        if rebuild {
            std::mem::swap(&mut self.dense_dirty, &mut self.deferred);
        }
        let mut changed = values.is_some_and(|input| self.mark_inputs(input));
        for id in self.dense_dirty.indices(0, self.plan.blocks.len()) {
            changed = true;
            if fast {
                self.deferred.mark(id);
            }
            for &dst in &self.plan.block_schur_targets[id] {
                self.dirty.mark(dst);
            }
        }
        if changed {
            Refresh::Partial
        } else {
            Refresh::Unchanged
        }
    }

    fn reduce(
        &mut self,
        values: &[f64],
        rhs: &[f64],
        coefficient: Option<(f64, Refresh)>,
        reuse_mesh: bool,
        workers: usize,
        policy: RankPolicy,
    ) -> Result<()> {
        #[cfg(any(test, feature = "profiling-counters"))]
        let mut phase = PhaseTimer::<true>::start();
        let plan = &self.plan;
        self.rank_warning = false;
        // Passive weights depend only on k. A changed device stamp also
        // leaves unrelated private blocks intact, including their scales.
        let replay = coefficient.is_none();
        #[cfg(test)]
        let caller = {
            *self.rhs_replay_on_helper.get_mut() = false;
            std::thread::current().id()
        };
        let lanes = if replay {
            workers_for(workers, self.outputs.len(), 4 * RHS_BLOCKS)
        } else {
            workers_for(workers, plan.factor_work, 96 * FACTOR_BLOCKS)
        };
        if replay && lanes == 1 {
            for (dst, &i) in self.rhs_red.iter_mut().zip(&plan.kept) {
                *dst = rhs[i];
            }
            #[cfg(any(test, feature = "profiling-counters"))]
            phase.record(&mut self.phase_stats.gather_b_ns);
            let mut previous = None;
            for (id, (out, block)) in self.outputs.iter_mut().zip(&plan.blocks).enumerate() {
                let src = if plan.repeat_mesh[id] { previous } else { None };
                for (&i, &term) in block
                    .boundary
                    .iter()
                    .zip(out.replay_rhs(block, rhs, reuse_mesh, src)?)
                {
                    if let Some(term) = term {
                        self.rhs_red[plan.index[i]] += term;
                    }
                }
                previous = Some(&*out);
            }
            if policy == RankPolicy::InteriorNewton {
                finite_solution(&self.rhs_red)?;
            }
            #[cfg(any(test, feature = "profiling-counters"))]
            phase.record(&mut self.phase_stats.rhs_solve_ns);
            return Ok(());
        }
        let full = matches!(coefficient, Some((_, Refresh::Full)));
        let batch = FACTOR_BLOCKS;
        let cache = &mut self.mesh_cache;
        let key = coefficient.map(|(k, _)| k.to_bits());
        let hit = cache.keys.iter().position(|&bits| bits == key);
        let slot = hit.unwrap_or(cache.next);
        let load_mesh = !replay && key != self.reduction.map(|(bits, _)| bits);
        let refill = load_mesh && hit.is_none();
        if refill {
            // Never publish partially overwritten factors on a failed pivot.
            cache.keys[slot] = None;
        }
        let schedule = if replay {
            &plan.rhs_schedule
        } else {
            &plan.schedule
        };
        let input = GatherInputs {
            plan,
            values,
            rhs,
            dirty: (!full).then_some(&self.dirty),
            fast: policy == RankPolicy::InteriorNewton,
        };
        const INLINE: usize = 64;
        let count = schedule.matrix.len() + schedule.rhs.len();
        let mut inline;
        let mut heap;
        let mut remaining = if count <= INLINE {
            inline = [const { None }; INLINE];
            &mut inline[..count]
        } else {
            heap = Vec::with_capacity(count);
            heap.resize_with(count, || None);
            heap.as_mut_slice()
        };
        for (pos, job) in schedule.matrix_jobs(
            &mut self.red,
            &mut self.cancel_scales,
            &mut self.cancel_counts,
        ) {
            remaining[pos] = Some(job);
        }
        let mut right = self.rhs_red.as_mut_slice();
        for &(len, pos) in &schedule.rhs {
            remaining[pos] = Some(GatherJob {
                start: plan.rhs.len() - right.len(),
                part: take_prefix(&mut right, len),
                bounds: None,
            });
        }
        // Share the snapshot bandwidth across the factor workers. Each
        // writes an independent CSC slice, including passive gaps.
        let mut snapshot = if full {
            self.full_values.as_mut_slice()
        } else {
            &mut []
        };
        let width = snapshot.len().div_ceil(schedule.local.len().max(1));
        let chunks = self
            .outputs
            .chunks_mut(batch)
            .zip(&mut cache.batches)
            .enumerate()
            .map(|(chunk, (part, slots))| {
                let local = take_prefix(&mut remaining, schedule.local[chunk]);
                let start = values.len() - snapshot.len();
                let len = width.min(snapshot.len());
                let dst = take_prefix(&mut snapshot, len);
                (chunk, part, slots, local, start, dst)
            });
        // The scheduled path gathers inputs and assembles local terms in
        // the same jobs as the block solves. Charge that fused work once
        // to rhs_solve, leaving shared separator assembly to assemble_red.
        #[cfg(any(test, feature = "profiling-counters"))]
        phase.record(&mut self.phase_stats.gather_b_ns);
        parallel_jobs(chunks, lanes, |(chunk, part, slots, local, start, dst)| {
            #[cfg(test)]
            if replay && std::thread::current().id() != caller {
                self.rhs_replay_on_helper.store(true, Ordering::Relaxed);
            }
            dst.copy_from_slice(&values[start..start + dst.len()]);
            let base = chunk * batch;
            let blocks = &plan.blocks[base..];
            let repeats = &plan.repeat_mesh[base..];
            let saved = &mut slots[slot];
            if refill {
                saved.data.clear();
                saved.pivots.clear();
            }
            let (mut start, mut mesh) = (0, 0);
            let mut previous: Option<&Output> = None;
            for (offset, ((out, block), &repeat)) in
                part.iter_mut().zip(blocks).zip(repeats).enumerate()
            {
                match block.kind {
                    Kind::Dense => {
                        let changed = full || (!replay && self.dense_dirty.contains(base + offset));
                        if changed {
                            out.stamp_dense(block, values, rhs, key.unwrap(), policy)?;
                        } else {
                            out.dense(block, values, rhs, None)?;
                        }
                    }
                    Kind::Mesh => {
                        if load_mesh {
                            if repeat {
                                let src = previous.unwrap();
                                if block.is_leaf() {
                                    out.data[..3].copy_from_slice(&src.data[..3]);
                                    out.total[0] = src.total[0];
                                    out.incident[0] = src.incident[0];
                                } else {
                                    out.data.copy_from_slice(&src.data);
                                    out.total = src.total;
                                    out.incident = src.incident;
                                }
                            } else if hit.is_some() {
                                let end = start + out.data.len();
                                out.data.copy_from_slice(&saved.data[start..end]);
                                (out.total, out.incident) = saved.pivots[mesh];
                                start = end;
                                mesh += 1;
                            } else {
                                out.eliminate(block, coefficient.unwrap().0)?;
                                saved.data.extend_from_slice(&out.data);
                                saved.pivots.push((out.total, out.incident));
                            }
                        }
                        let src = if repeat { previous } else { None };
                        out.mesh_rhs(block, rhs, reuse_mesh && !load_mesh, src);
                    }
                }
                previous = Some(out);
            }
            for job in local {
                input.run(job.as_mut().unwrap(), part, base)?;
            }
            Ok(())
        })?;
        #[cfg(any(test, feature = "profiling-counters"))]
        phase.record(&mut self.phase_stats.rhs_solve_ns);
        // A separator-only plan has no first-level factor jobs.
        if !snapshot.is_empty() {
            snapshot.copy_from_slice(values);
        }
        if refill {
            cache.keys[slot] = key;
            cache.next = (slot + 1) % MESH_CACHE_SLOTS;
        }
        if !remaining.is_empty() {
            let lanes = workers.min(schedule.shared_lanes);
            parallel_jobs(remaining.iter_mut(), lanes, |job| {
                input.run(job.as_mut().unwrap(), &self.outputs, 0)
            })?;
        }
        #[cfg(any(test, feature = "profiling-counters"))]
        phase.record(&mut self.phase_stats.assemble_red_ns);
        if replay {
            return Ok(());
        }
        self.update_cancellation();
        if self.has_fast_cancel || (policy != RankPolicy::InteriorNewton && self.has_strict_cancel)
        {
            self.check_cancellation(rhs.len(), workers, policy)?;
        }
        Ok(())
    }

    fn update_cancellation(&mut self) {
        self.has_strict_cancel = self.cancel_counts.iter().any(|c| c.strict != 0);
        self.has_fast_cancel = self.cancel_counts.iter().any(|c| c.fast != 0);
    }

    // Complete the deferred bounds without solving a Newton correction.
    // A small final residual cannot rule out a lost pivot.
    fn suspect_rank(&mut self, workers: usize) -> Result<bool> {
        if self.has_fast_cancel || self.has_strict_cancel {
            return Ok(true);
        }
        let policy = RankPolicy::NonlinearNewton;
        let refresh = self.refresh_stamp(None, true, policy);
        if refresh != Refresh::Unchanged {
            let full = refresh == Refresh::Full;
            let dirty = if full {
                &self.plan.dense_blocks
            } else {
                &self.dense_dirty
            };
            let lanes = workers_for(workers, dirty.count(), FACTOR_BLOCKS);
            let jobs = self.outputs.chunks_mut(FACTOR_BLOCKS).enumerate();
            parallel_jobs(jobs, lanes, |(chunk, part)| {
                let start = chunk * FACTOR_BLOCKS;
                for i in dirty.indices(start, part.len()) {
                    part[i].stamp_dense(
                        &self.plan.blocks[start + i],
                        &self.full_values,
                        &[],
                        self.reduction.unwrap().0,
                        policy,
                    )?;
                }
                Ok(())
            })?;
            let input = GatherInputs {
                plan: &self.plan,
                values: &self.full_values,
                rhs: &[],
                dirty: (!full).then_some(&self.dirty),
                fast: false,
            };
            let matrix = self.plan.schedule.matrix_jobs(
                &mut self.red,
                &mut self.cancel_scales,
                &mut self.cancel_counts,
            );
            let entries = input
                .dirty
                .map_or(self.plan.values.len(), DirtySlots::count);
            let lanes = workers_for(workers, entries, PAR_MIN_VALUES);
            parallel_jobs(matrix, lanes, |(_, mut job)| {
                input.run(&mut job, &self.outputs, 0)
            })?;
            self.update_cancellation();
            if self.has_fast_cancel || self.has_strict_cancel {
                return Ok(true);
            }
        }
        if let Some(second) = self.second.as_mut().filter(|s| s.active()) {
            let plan = self.plan.second.as_ref().unwrap();
            // Test pivots and separator entries against their propagated
            // bounds, then screen collective dependencies with the same LU
            // test used by a checked solve. Keep a suspect stamp for replay.
            if let Err(err) = second.check_deferred(plan, &self.red, &self.cancel_scales, workers) {
                if second.cancellation_warning() {
                    return Ok(true);
                }
                return Err(err);
            }
            return Ok(second.rank_warning(plan, self.plan.index.len(), policy));
        }
        Ok(self
            .lu
            .as_mut()
            .is_some_and(|lu| lu.numeric().csc_rank_warning()))
    }

    fn check_cancellation(&mut self, dim: usize, workers: usize, policy: RankPolicy) -> Result<()> {
        self.rank_warning = self.cancellation_warning(dim, workers, policy)?;
        if self.rank_warning {
            return Err(error("cancelled Schur complement entry"));
        }
        Ok(())
    }

    fn cancellation_warning(
        &mut self,
        dim: usize,
        lanes: usize,
        policy: RankPolicy,
    ) -> Result<bool> {
        let plan = &self.plan;
        let threshold = rank_threshold(dim);
        let conservative = schur_warning_threshold(dim);
        // Equilibration can promote roundoff to a pivot when an entire
        // row or column cancels. Scan complete rows and columns so
        // CSC chunk boundaries never split a norm.
        let (pattern, slots) = plan.symbolic.slots();
        let scale_at = |k: usize| {
            let scale = self.cancel_scales[k];
            if policy == RankPolicy::InteriorNewton
                && !plan.values[k].fast_cancel(self.red[k], scale, threshold)
            {
                0.
            } else {
                scale
            }
        };
        let cancelled = |k: usize| {
            let scale = scale_at(k);
            scale > 0. && self.red[k].abs() <= threshold * scale
        };
        let lost_coupling = AtomicBool::new(false);
        let lanes = workers_for(lanes, plan.kept.len(), PAR_MIN_ROWS);
        let warning = !all_rows(plan.kept.len(), lanes, |i| {
            let limit = if policy.is_strict() || plan.matrix.row(i).len() == 1 {
                conservative
            } else {
                threshold
            };
            let (mut row_max, mut row_cancel) = (0_f64, 0_f64);
            for s in plan.matrix.row_slots(i) {
                let k = slots[s];
                let magnitude = self.red[k].abs();
                let scale = scale_at(k);
                if !scale.is_finite() {
                    return false;
                }
                if plan.matrix.column_at(s) == i {
                    if magnitude != 0. && magnitude <= limit * scale {
                        return false;
                    }
                } else if cancelled(k) {
                    lost_coupling.store(true, Ordering::Relaxed);
                }
                row_max = row_max.max(magnitude);
                row_cancel = row_cancel.max(scale);
            }
            let (mut col_max, mut col_cancel) = (0_f64, 0_f64);
            let start = pattern.col_ptr[i];
            for (offset, v) in self.red[start..pattern.col_ptr[i + 1]].iter().enumerate() {
                col_max = col_max.max(v.abs());
                col_cancel = col_cancel.max(scale_at(start + offset));
            }
            !(row_cancel > 0. && row_max <= threshold * row_cancel
                || col_cancel > 0. && col_max <= threshold * col_cancel)
        })?;
        // An off-block coupling can keep every row and column nonempty
        // while several columns still compete for too few rows.
        Ok(warning
            || (lost_coupling.into_inner()
                && !has_resolved_matching(pattern, &self.red, cancelled, &mut self.matching_slots)))
    }

    fn expand(
        &mut self,
        a: &Matrix,
        values: &[f64],
        rhs: &[f64],
        y: &mut Vec<f64>,
        workers: usize,
        policy: RankPolicy,
    ) -> Result<()> {
        y.resize(rhs.len(), 0.);
        let plan = &self.plan;
        let blocks = &plan.blocks;
        let second = self.second.as_ref().filter(|s| s.active());
        let value = |row| match second {
            Some(s) => s.value(plan.second.as_ref().unwrap(), row),
            None => self.solution[row],
        };
        // Expansion also depends on the global boundary. Reuse only an
        // adjacent result from this job, with identical RHS bits and ports.
        let outputs = &self.outputs;
        let expander = || {
            let mut next = 0;
            let mut x = [0.; MAX_INTERIOR];
            move |id: usize| {
                if id != next
                    || !plan.repeat_boundary[id]
                    || outputs[id].mesh_inputs != outputs[id - 1].mesh_inputs
                {
                    x = outputs[id].expand_with(&blocks[id], |i| value(plan.index[i]));
                }
                next = id + 1;
                x
            }
        };
        // Interleaved interiors may span eight chunks. Solve each once,
        // before any of the disjoint output slices read its components.
        if !plan.split_blocks.is_empty() {
            let jobs = self
                .split_solution
                .chunks_mut(BLOCKS_PER_CHUNK)
                .zip(plan.split_blocks.chunks(BLOCKS_PER_CHUNK));
            let lanes = workers_for(workers, plan.split_blocks.len(), RHS_BLOCKS);
            parallel_jobs(jobs, lanes, |(dst, ids)| {
                let mut expand = expander();
                for (x, &id) in dst.iter_mut().zip(ids) {
                    *x = expand(id);
                }
                Ok(())
            })?;
        }
        let split = self.split_solution.as_flattened();
        let jobs = y.chunks_mut(PAR_MIN_ROWS).zip(&plan.scatter).enumerate();
        // A scatter row is much cheaper than a residual check.
        let lanes = workers_for(workers, rhs.len(), 2 * PAR_MIN_ROWS);
        parallel_jobs(jobs, lanes, |(chunk, (part, scatter))| {
            let start = chunk * PAR_MIN_ROWS;
            for row in scatter.kept.clone() {
                part[plan.kept[row] - start] = value(row);
            }
            for &(row, col, id) in &scatter.leaves {
                let out = &self.outputs[id];
                let mut sum = -0.;
                if let Some(weight) = out.leaf_weight() {
                    sum += weight * value(col);
                }
                part[row] = sum + out.r[0];
            }
            let mut expand = expander();
            for &id in &scatter.blocks {
                for (&i, v) in blocks[id].interior.iter().zip(expand(id)) {
                    part[i - start] = v;
                }
            }
            for &(row, source) in &scatter.split {
                part[row] = split[source];
            }
            if !policy.is_strict() {
                finite_solution(part)?;
            }
            Ok(())
        })?;
        // Newton checks the full nonlinear KCL on the updated iterate.
        if !policy.is_strict() {
            return Ok(());
        }
        let (pattern, slots) = self.plan.full.slots();
        let lanes = workers_for(workers, rhs.len() - plan.kept.len(), PAR_MIN_ROWS);
        parallel_jobs(blocks.chunks(RHS_BLOCKS), lanes, |part| {
            for block in part {
                for &i in &block.interior {
                    let mut residual = rhs[i];
                    let mut scale = residual.abs();
                    for (offset, s) in a.row_slots(i).enumerate() {
                        let entry = values[slots[s]];
                        // Mesh enrollment guarantees identical sorted indices
                        // in row i and column i. Check the live values too, as
                        // the interior residual never sees a boundary row.
                        if block.kind == Kind::Mesh && entry != values[pattern.col_ptr[i] + offset]
                        {
                            return Err(error("asymmetric passive mesh stamp"));
                        }
                        let term = entry * y[a.column_at(s)];
                        residual -= term;
                        scale += term.abs();
                    }
                    if !y[i].is_finite()
                        || !scale.is_finite()
                        || !residual.is_finite()
                        || residual.abs() > RESIDUAL_TAU * scale
                    {
                        return Err(error("condensed interior residual failed"));
                    }
                }
            }
            Ok(())
        })?;
        Ok(())
    }

    // A successful reduction owns both levels. Checking the live solve
    // path here would update its pointer-based validation cache.
    pub(super) fn checkpoint_matches(&self, bits: u64, values: &[f64]) -> bool {
        self.valid && self.reduction.is_some_and(|(k, _)| k == bits) && self.same_full_stamp(values)
    }

    fn same_full_stamp(&self, values: &[f64]) -> bool {
        crate::sparse_lu::same_stamp(&self.full_values, values)
    }

    fn solve(
        &mut self,
        system: System<'_>,
        y: &mut Vec<f64>,
        policy: RankPolicy,
        timing: &mut NewtonTiming,
        stamp: Option<Stamp<'_>>,
    ) -> Result<Metrics> {
        let System {
            matrix,
            values,
            rhs,
            workers,
        } = system;
        let start = Instant::now();
        #[cfg(test)]
        if stamp.is_none() {
            self.rhs_solves += 1;
        }
        let fast = policy == RankPolicy::InteriorNewton;
        let key = stamp.as_ref().map(|s| s.k.to_bits());
        // A strict chord can be the first checked use of an interior stamp.
        // Rebuild the cancellation bounds before trusting either Schur level.
        let previous = self.reduction.map(|(_, p)| p);
        let rebuild_bounds = !fast && previous == Some(RankPolicy::InteriorNewton);
        let recheck = stamp.is_none() && rebuild_bounds;
        let stamp_bits = if recheck {
            self.reduction.map(|(bits, _)| bits)
        } else {
            key
        };
        let same_k = stamp_bits.is_some() && stamp_bits == self.reduction.map(|(bits, _)| bits);
        let refresh = if stamp_bits.is_some() {
            self.refresh_stamp(key.map(|_| values), same_k, policy)
        } else {
            Refresh::Unchanged
        };
        let same_reduction = stamp_bits.is_none()
            || (refresh == Refresh::Unchanged && (fast || previous == Some(policy)));
        let coefficient = stamp_bits
            .filter(|_| !same_reduction)
            .map(|bits| (f64::from_bits(bits), refresh));
        // Iteration zero starts a new stage even if its k repeats. Chords
        // use the current stage, but must also compare their interior RHS.
        let reuse_mesh = stamp.as_ref().is_none_or(|s| s.iter != 0);
        let reduced = self.reduce(values, rhs, coefficient, reuse_mesh, workers, policy);
        timing.condense_reduce_time += start.elapsed();
        if let Err(err) = reduced {
            // A coupled diagonal in the conservative guard band can still
            // have a resolved reference. Certify it on the original CSC
            // before retaining the reduction. True cancellation, including
            // a lost matching, still requires the full pivoted solve.
            if !self.rank_warning
                || !policy.is_strict()
                || self.cancellation_warning(rhs.len(), workers, RankPolicy::NonlinearNewton)?
            {
                return Err(err);
            }
            #[cfg(test)]
            {
                self.rank_verifications += 1;
            }
            crate::linear::verify_csc_rank(matrix, self.plan.full.slots().1, values)?;
            self.rank_warning = false;
        }
        let mut trial = Trial {
            #[cfg(any(test, feature = "profiling-counters"))]
            phase_stats: &mut self.phase_stats,
            stamp,
            same_reduction,
            changed_schur: (same_k && refresh != Refresh::Full).then_some(&self.dirty),
            policy,
            timing,
        };
        let first = System {
            matrix: &self.plan.matrix,
            values: &self.red,
            rhs: &self.rhs_red,
            workers,
        };
        let mut reduced_dim = self.rhs_red.len();
        let mut result = None;
        if let Some(second) = self
            .second
            .as_mut()
            .filter(|s| s.active() || trial.stamp.is_some())
        {
            match second.solve(&self.plan, &first, &self.cancel_scales, &mut trial) {
                Ok(metrics) => {
                    if (!metrics.reused_factor || recheck)
                        && second.rank_warning(
                            self.plan.second.as_ref().unwrap(),
                            matrix.dim(),
                            policy,
                        )
                    {
                        self.rank_warning = true;
                        return Err(error("unresolved block Schur rank"));
                    }
                    reduced_dim = second.dimension();
                    result = Some(metrics);
                    // Only the second level can serve a chord now. Keep
                    // the one-stage numeric LU for a later refactor.
                    if let Some(lu) = &mut self.lu {
                        lu.valid = false;
                    }
                }
                Err(e) => {
                    trial.timing.condense_fallbacks += 1;
                    // A pivot warning on an unchecked reduction requires
                    // the full stamp. Only checked fresh stamps can fall
                    // back to a one-stage factor here.
                    if fast || trial.stamp.is_none() {
                        self.rank_warning = recheck && second.cancellation_warning();
                        return Err(e);
                    }
                    second.reset();
                }
            }
        }
        let metrics = match result {
            Some(metrics) => metrics,
            None => {
                let lu = match &mut self.lu {
                    Some(lu) => lu,
                    None => {
                        self.lu
                            .insert(ReducedLu::new(first.matrix, &self.plan.symbolic, workers)?)
                    }
                };
                let metrics = lu.solve(first, &mut self.solution, &mut trial)?;
                // Local pivots can all be positive even when a floating
                // mesh has no resolved reference across its separators.
                if (!metrics.reused_factor || recheck) && lu.numeric().csc_rank_warning() {
                    self.rank_warning = true;
                    return Err(error("unresolved passive Schur rank"));
                }
                metrics
            }
        };
        let start = Instant::now();
        let expanded = self.expand(matrix, values, rhs, y, workers, policy);
        let elapsed = start.elapsed();
        timing.condense_expand_time += elapsed;
        #[cfg(any(test, feature = "profiling-counters"))]
        record_ns(&mut self.phase_stats.expand_ns, elapsed);
        expanded?;
        // Only actual RHS reuse preserves stricter bounds. Even with an
        // unchanged first complement, a previously declined second level
        // can now have new, unchecked factors.
        if let Some(bits) =
            stamp_bits.filter(|_| !same_reduction || (fast && !metrics.reused_factor))
        {
            self.reduction = Some((bits, policy));
        }
        timing.condensed_rows = rhs.len() - reduced_dim;
        self.valid = true;
        self.failures = 0;
        Ok(metrics)
    }
}

struct Trial<'a> {
    #[cfg(any(test, feature = "profiling-counters"))]
    phase_stats: &'a mut ReducePhaseStats,
    stamp: Option<Stamp<'a>>,
    same_reduction: bool,
    changed_schur: Option<&'a DirtySlots>,
    policy: RankPolicy,
    timing: &'a mut NewtonTiming,
}

#[derive(Debug)]
struct ReducedLu {
    lu: CachedNewtonLu,
    valid: bool,
}

impl ReducedLu {
    fn new(matrix: &Matrix, symbolic: &ReducedPlan, workers: usize) -> Result<Self> {
        Ok(Self {
            lu: CachedNewtonLu {
                factorization: symbolic.factorization(matrix, workers)?,
                backend: Backend::Sparse,
                frozen_pattern: true,
                updates: Default::default(),
            },
            valid: false,
        })
    }

    fn numeric(&mut self) -> &mut crate::linear::SparseFactor {
        self.lu.factorization.sparse_numeric().unwrap()
    }

    fn reset(&mut self) {
        self.valid = false;
        self.numeric().invalidate_numeric();
    }

    fn matches_chord(&mut self, k: f64, values: &[f64]) -> bool {
        self.valid && self.numeric().matches_chord(k, values)
    }

    fn solve(
        &mut self,
        system: System<'_>,
        y: &mut Vec<f64>,
        trial: &mut Trial<'_>,
    ) -> Result<Metrics> {
        let System {
            matrix,
            values,
            rhs,
            workers,
        } = system;
        let timing = &mut trial.timing;
        let mut reused = true;
        if let Some(stamp) = &mut trial.stamp {
            let Stamp { k, iter, mode, .. } = *stamp;
            let cross = mode == crate::SparseLuMode::CrossStageRefactor;
            let factor = self.lu.factorization.sparse_numeric().unwrap();
            factor.set_workers(workers);
            let before = factor.stats();
            let start = Instant::now();
            reused = cross
                && !stamp.limited
                && trial.same_reduction
                && self.valid
                && if iter == 0 || iter == crate::sparse_lu::REPIVOT_ITER {
                    // Stage entry must reconsider a pivoted fallback.
                    // A forced pivot search applies to all factors.
                    factor.reuse_stage(k, values, iter)
                } else {
                    // Within Newton the pivot order is locked. Even a
                    // pivoted LU can serve another RHS at the same stamp.
                    factor.matches_chord(k, values)
                };
            if cross && !reused {
                let _stage = crate::profiling::Stage::Refactor.enter();
                // Compare the final reduced CSC against the factored input.
                // A changed boundary slot can affect several Schur columns.
                factor.update_jacobian(k, values, iter)?;
                timing.lu_refactor_time += start.elapsed();
            } else if !cross && (iter == 0 || !self.valid) {
                let _stage = crate::profiling::Stage::Factor.enter();
                factor.factor_csc(values)?;
                timing.lu_factor_time += start.elapsed();
            } else if !cross {
                let _stage = crate::profiling::Stage::Refactor.enter();
                factor.refactor_csc(values)?;
                timing.lu_refactor_time += start.elapsed();
            }
            if !reused {
                factor.record_stage(k, values);
            }
            self.lu.record_update(before, stamp.calls, matrix.dim());
        }
        let start = Instant::now();
        let _stage = crate::profiling::Stage::Solve.enter();
        let result = self
            .lu
            .solve_csc(matrix, values, rhs, workers, y, trial.policy);
        let elapsed = start.elapsed();
        timing.lu_solve_time += elapsed;
        #[cfg(any(test, feature = "profiling-counters"))]
        record_ns(&mut trial.phase_stats.schur_solve_ns, elapsed);
        let mut metrics = result?;
        metrics.reused_factor = reused;
        self.valid = true;
        Ok(metrics)
    }
}

pub(super) struct System<'a> {
    pub(super) matrix: &'a Matrix,
    pub(super) values: &'a [f64],
    pub(super) rhs: &'a [f64],
    pub(super) workers: usize,
}

pub(super) struct Stamp<'a> {
    pub(super) k: f64,
    pub(super) iter: usize,
    pub(super) mode: crate::SparseLuMode,
    pub(super) limited: bool,
    pub(super) calls: &'a mut (u64, u64),
}

impl Workspace {
    pub(super) fn drop_condense(&mut self) {
        if let Some(mut state) = self.condense.take() {
            state.flush_lu_updates(&mut self.sparse.lu_updates);
        }
    }

    pub(super) fn prepare_condense(&mut self, circuit: &Circuit, direct: bool) {
        if !circuit.condense || !direct || self.floating.is_some() {
            self.drop_condense();
            return;
        }
        // Worker clones share a core even across simulations with different TRAL settings.
        let cache = if circuit.tral.is_some() {
            &circuit.core.plans.tral_condense_plan
        } else {
            &circuit.core.plans.condense_plan
        };
        let plan = cache.get_or_init(|| Plan::build(circuit, &self.matrix, MIN_ELIMINATED));
        self.bind_condense(plan);
    }

    pub(super) fn prepare_stars(&mut self, mesh: &star_mesh::Mesh) -> bool {
        let plan = mesh
            .transient
            .get_or_init(|| Plan::capacitor_stars(&self.matrix, mesh));
        if plan.is_none() {
            // Keep any ordinary plan bound for prepare_condense to reuse.
            return false;
        }
        self.bind_condense(plan);
        self.stars_active()
    }

    fn bind_condense(&mut self, plan: &Option<Arc<Plan>>) {
        if self
            .condense
            .as_ref()
            .is_some_and(|s| plan.as_ref().is_none_or(|p| !Arc::ptr_eq(p, &s.plan)))
        {
            self.drop_condense();
        }
        let Some(plan) = plan else { return };
        if self.condense.is_none() {
            self.condense = State::new(plan.clone(), self.workers).ok().map(Box::new);
        }
        if let Some(state) = &mut self.condense {
            state.failures = 0;
        }
    }

    pub(super) fn stars_active(&self) -> bool {
        self.condense
            .as_ref()
            .is_some_and(|s| s.plan.capacitor_stars && s.active())
    }

    pub(super) fn condense_active(&self) -> bool {
        self.condense.as_ref().is_some_and(|s| s.active())
    }

    pub(super) fn certify_condensed_rank(&mut self) -> Result<()> {
        let Some(state) = self.condense.as_mut().filter(|s| s.valid) else {
            return Ok(());
        };
        let Some((bits, RankPolicy::InteriorNewton)) = state.reduction else {
            return Ok(());
        };
        match state.suspect_rank(self.workers) {
            Ok(false) => {
                state.reduction = Some((bits, RankPolicy::NonlinearNewton));
                return Ok(());
            }
            Ok(true) => {}
            Err(err) => {
                state.reset();
                return Err(err);
            }
        }
        // The unlimited balance pass can replace the row matrix and RHS.
        // Replay the saved tangent with a homogeneous RHS to check both
        // Schur levels without touching the accepted iterate or its signs.
        let mut scratch = self.newton_scratch.take_iterate();
        let zero = &mut self.newton_scratch.native_rows;
        zero.clear();
        zero.resize(self.matrix.dim(), 0.);
        let values = std::mem::take(&mut state.full_values);
        let system = System {
            matrix: &self.matrix,
            values: &values,
            rhs: zero,
            workers: self.workers,
        };
        let result = state.solve(
            system,
            &mut scratch,
            RankPolicy::NonlinearNewton,
            &mut self.timing,
            None,
        );
        state.full_values = values;
        self.newton_scratch.recycle(scratch);
        if let Err(err) = result {
            state.reset();
            if state.rank_warning {
                // An exact zero in a separator can be harmless. The saved
                // tangent can certify the iterate, but never these factors.
                #[cfg(test)]
                {
                    state.rank_verifications += 1;
                }
                return crate::linear::verify_csc_rank(
                    &self.matrix,
                    state.slots(),
                    &state.full_values,
                );
            }
            return Err(err);
        }
        Ok(())
    }

    pub(super) fn direct_factor_current(&mut self, k: f64) -> bool {
        // A later raw residual evaluation can leave the saved condensed
        // tangent intact. Only direct_solve requires an active CSC RHS.
        if !self.condense_active() && !self.direct_csc {
            return false;
        }
        let values = Self::direct_csc_values(self.native.as_ref(), self.fused.as_ref());
        if let Some(state) = self.condense.as_mut().filter(|s| s.active()) {
            return state.valid && state.same_full_stamp(values) && state.matches_chord(k);
        }
        self.sparse.sparse[0]
            .as_mut()
            .and_then(|lu| lu.factorization.sparse_numeric())
            .is_some_and(|factor| {
                if self.sparse.full_direct_solved {
                    factor.matches_chord(k, values)
                } else {
                    factor.reuse_stage(k, values, 0)
                }
            })
    }

    pub(super) fn direct_solve(
        &mut self,
        k: f64,
        y: &mut Vec<f64>,
        policy: RankPolicy,
    ) -> Option<Result<Metrics>> {
        // A residual-only visit never overwrites the last full stamp.
        // In particular the pivoted backend may solve it even when it
        // cannot certify reuse across stamps.
        if !self.direct_csc || !self.direct_factor_current(k) {
            return None;
        }
        let values = Self::direct_csc_values(self.native.as_ref(), self.fused.as_ref());
        if let Some(state) = self.condense.as_mut().filter(|s| s.active()) {
            let system = System {
                matrix: &self.matrix,
                values,
                rhs: &self.rhs,
                workers: self.workers,
            };
            // Only nonlinear tangents can defer bounds. Even a strict chord
            // rechecks those bounds under the original Newton rank rules.
            let policy = if policy == RankPolicy::InteriorNewton
                || matches!(state.reduction, Some((_, RankPolicy::InteriorNewton)))
            {
                RankPolicy::NonlinearNewton
            } else {
                policy
            };
            let result = state.solve(system, y, policy, &mut self.timing, None);
            if result.is_err() {
                // A declined chord can leave partial reduction scratch.
                // Force a fresh reduction but keep the LU for refactoring.
                state.valid = false;
                state.reduction = None;
            }
            return Some(result);
        }
        let start = Instant::now();
        let _stage = crate::profiling::Stage::Solve.enter();
        let result = self.sparse.sparse[0].as_mut()?.solve_full_csc(
            &self.matrix,
            values,
            &self.rhs,
            self.workers,
            y,
            policy,
        );
        self.timing.lu_solve_time += start.elapsed();
        Some(result)
    }
}

pub(super) enum Iteration {
    Solved(Metrics),
    Fallback,
    VerifyRank,
}

impl State {
    pub(super) fn slots(&self) -> &[usize] {
        self.plan.full.slots().1
    }

    pub(super) fn try_iteration(
        &mut self,
        system: System<'_>,
        stamp: Stamp<'_>,
        y: &mut Vec<f64>,
        policy: RankPolicy,
        timing: &mut NewtonTiming,
    ) -> Iteration {
        // Only nonlinear transient corrections have an independent unlimited
        // KCL check. Stage entry (also rollback), a forced pivot search and
        // recovery after a failed reduction all need checked factors first.
        let policy = if !policy.is_strict()
            && stamp.k.is_finite()
            && stamp.k > 0.
            && stamp.iter != 0
            && stamp.iter != crate::sparse_lu::REPIVOT_ITER
            && self.reduction.is_some_and(|(k, _)| k == stamp.k.to_bits())
            && !self.rank_warning
            // An unlimited homogeneous correction can converge immediately.
            // Its residual alone cannot establish uniqueness.
            && (stamp.limited || system.rhs.iter().any(|&v| v != 0.))
        {
            RankPolicy::InteriorNewton
        } else if policy == RankPolicy::InteriorNewton {
            RankPolicy::NonlinearNewton
        } else {
            policy
        };
        match self.solve(system, y, policy, timing, Some(stamp)) {
            Ok(metrics) => Iteration::Solved(metrics),
            Err(_) => {
                self.reset();
                self.failures += 1;
                timing.condense_fallbacks += 1;
                if self.rank_warning || policy == RankPolicy::InteriorNewton {
                    Iteration::VerifyRank
                } else {
                    Iteration::Fallback
                }
            }
        }
    }
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;
    use crate::{Config, Method, Simulator, SparseLuMode};

    // Two full RHS replay grains and a one-block tail.
    const PARALLEL_CHORD_BLOCKS: usize = 2 * (4 * RHS_BLOCKS) + 1;

    fn assert_chord_dispatch(state: &State, workers: usize) {
        assert_eq!(state.outputs.len(), PARALLEL_CHORD_BLOCKS);
        let used_helper = state.rhs_replay_on_helper.load(Ordering::Relaxed);
        assert_eq!(used_helper, workers > 1, "{workers} workers");
    }

    fn chains(b: &mut CircuitBuilder, input: Node, count: usize) -> Node {
        let probe = b.node("probe");
        for pair in 0..count.div_ceil(2) {
            let a = if pair == 0 { probe } else { b.private_node() };
            b.resistor(input, a, 1024.);
            b.capacitor(a, GROUND, 1e-12);
            if 2 * pair + 1 < count {
                let z = b.private_node();
                b.resistor(a, z, 2048.);
                b.capacitor(z, GROUND, 2e-12);
                b.resistor(z, GROUND, 4096.);
            }
        }
        probe
    }

    fn network(mut b: CircuitBuilder, count: usize, osdi: bool, uic: bool) -> Result<Circuit> {
        let input = b.node("in");
        b.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 0.01)]));
        if osdi {
            b.add_osdi_instance("resistor", &[], &[], &[], &[input, GROUND], 25.)?;
        } else {
            b.diode(input, GROUND, 1e-14, 0.026);
        }
        let probe = chains(&mut b, input, count);
        if uic {
            b.spice_ic(probe, 0.01);
        }
        b.build()
    }

    fn bits(x: &[f64]) -> Vec<u64> {
        x.iter().map(|v| v.to_bits()).collect()
    }

    #[test]
    fn unavailable_star_mesh_keeps_ordinary_condensation() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        let mid = b.node("mid");
        b.capacitor(input, mid, 2e-12);
        b.capacitor(mid, GROUND, 1e-12);
        let mut c = network(b, 512, false, false)?;
        c.condense = true;
        c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
        assert_eq!(c.enable_star_mesh(), 1);
        // Simulate a cached failure of the structural star analysis.
        c.star_mesh.as_ref().unwrap().transient.set(None).unwrap();
        c.stage(1e-10, &c.initial(), 1e10, &[], &Backend::Sparse)?;
        let w = c.workspace.lock().unwrap();
        assert!(w.condense_active());
        assert!(!w.stars_active());
        Ok(())
    }

    #[test]
    fn schur_matching_rechecks_edges_and_rematches_after_cancellation() {
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let mut slots = Vec::new();
        let mut values = [1.; 4];
        assert!(has_resolved_matching(
            &pattern,
            &values,
            |_| false,
            &mut slots
        ));
        assert_eq!(slots, [0, 3]);
        // A cancellation outside the matching needs only two edge checks.
        let checks = std::cell::Cell::new(0);
        assert!(has_resolved_matching(
            &pattern,
            &values,
            |k| {
                checks.set(checks.get() + 1);
                k == 1
            },
            &mut slots
        ));
        assert_eq!(checks.get(), 2);
        assert!(has_resolved_matching(
            &pattern,
            &values,
            |k| k == 0,
            &mut slots
        ));
        assert_eq!(slots, [1, 2]);
        for zero in [0., -0.] {
            values[1] = zero;
            assert!(!has_resolved_matching(
                &pattern,
                &values,
                |k| k == 0,
                &mut slots
            ));
        }
        assert!(has_resolved_matching(
            &pattern,
            &values,
            |_| false,
            &mut slots
        ));
        assert_eq!(slots, [0, 3]);
    }

    #[test]
    fn mesh_restamp_drops_open_boundary_and_replays_signed_zero() -> Result<()> {
        let mut block = Block {
            kind: Kind::Mesh,
            interior: vec![0],
            boundary: vec![1, 2],
            branches: vec![],
            order: vec![],
            entries: vec![],
        };
        block.branch(Node(0), Node(1)).g = 1.;
        block.branch(Node(0), Node(2)).c = 1.;
        block.order();
        let mut out = Output::new(&block);
        for k in [1., 0., 2.] {
            out.eliminate(&block, k)?;
            out.move_rhs(&block, &[-0.; 3]);
            assert_eq!(out.transfer[1].is_some(), k != 0.);
            let x = out.expand(&block, &[0., -0., 3.]);
            let expected: f64 = if k == 0. { -0. } else { 3. * (k / (1. + k)) };
            assert_eq!(x[0].to_bits(), expected.to_bits());
            assert_eq!(out.data[3], k * (k / (1. + k)));
        }
        Ok(())
    }

    #[test]
    fn newton_reuses_unchanged_mesh_rhs_and_matches_fresh_solves_bitwise() -> Result<()> {
        // Two-pivot spokes share a hub. Only the first spoke is a device.
        let hub = 2 * (2 * RHS_BLOCKS + 1);
        let mut a = Matrix::new(hub + 1);
        for i in (0..hub).step_by(2) {
            a.add(i, i, 3.);
            a.add(i, i + 1, -1.);
            a.add(i + 1, i, -1.);
            a.add(i + 1, i + 1, 2.);
            a.add(i + 1, hub, -1.);
            a.add(hub, i + 1, -1.);
        }
        a.add(hub, hub, hub as f64);
        a.freeze();
        let (dense, initial) = dense_plan(&a, 2, 1)?;
        let Plan {
            full, mut blocks, ..
        } = Arc::try_unwrap(dense).unwrap();
        for block in &mut blocks[1..] {
            let i = block.interior[0];
            block.kind = Kind::Mesh;
            block.entries.clear();
            block.branch(Node(i), GROUND).g = 1.;
            block.branch(Node(i), GROUND).c = 1.;
            block.branch(Node(i), Node(i + 1)).g = 1.;
            block.branch(Node(i + 1), Node(hub)).g = 1.;
            block.order();
        }
        let plan = Arc::new(Plan::from_blocks(&a, &full, blocks, 1).unwrap());
        let diag = |i| full.slots().1[a.slot(i, i)];
        for workers in [1, 2] {
            let mut state = State::new(plan.clone(), workers)?;
            let mut values = initial.clone();
            let mut rhs = vec![-0.; a.dim()];
            rhs[2] = 1.25;
            // Both a restamp and an RHS-only solve can hit the mesh cache.
            // A sign change in the tail invalidates just that block.
            for (step, (k, iter, moves, tail_moves)) in [
                (1., 0, 1, 1),
                (1., 1, 1, 1),
                (1., 2, 1, 1),
                (1., 3, 1, 2),
                (1., 0, 2, 3),
                (2., 1, 3, 4),
                (2., 2, 3, 4),
                (1., 2, 4, 5),
            ]
            .into_iter()
            .enumerate()
            {
                rhs[0] = step as f64;
                rhs[hub] = 0.5 - step as f64;
                if step == 1 || step == 6 {
                    values[diag(0)] += 1.;
                }
                if step == 3 {
                    rhs[hub - 1] = 0.;
                }
                for i in (2..hub).step_by(2) {
                    values[diag(i)] = 2. + k;
                }
                let solve = |s: &mut State, iter, workers| -> Result<_> {
                    let mut y = Vec::new();
                    s.solve(
                        System {
                            matrix: &a,
                            values: &values,
                            rhs: &rhs,
                            workers,
                        },
                        &mut y,
                        RankPolicy::Strict,
                        &mut NewtonTiming::default(),
                        Some(Stamp {
                            k,
                            iter,
                            mode: SparseLuMode::CrossStageRefactor,
                            limited: false,
                            calls: &mut (0, 0),
                        }),
                    )?;
                    Ok((bits(&s.red), bits(&s.rhs_red), bits(&y)))
                };
                let mut fresh = State::new(plan.clone(), 1)?;
                assert_eq!(solve(&mut state, iter, workers)?, solve(&mut fresh, 0, 1)?);
                assert_eq!(
                    state.outputs[0].factorizations,
                    [1, 2, 2, 2, 2, 3, 4, 5][step]
                );
                for (id, (out, reference)) in
                    state.outputs.iter().zip(&fresh.outputs).enumerate().skip(1)
                {
                    assert_eq!(
                        out.rhs_moves,
                        if id + 1 == plan.blocks.len() {
                            tail_moves
                        } else {
                            moves
                        }
                    );
                    assert_eq!(bits(&out.r), bits(&reference.r));
                    assert_eq!(
                        out.transfer[0].map(f64::to_bits),
                        reference.transfer[0].map(f64::to_bits)
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn mesh_cache_replays_exact_factors_and_current_rhs_across_cutbacks() -> Result<()> {
        // Interleave a changing private device with repeated RC spokes.
        // Exercise twenty full factor jobs and a single-block tail.
        let hub = 20 * FACTOR_BLOCKS + 1;
        let device = FACTOR_BLOCKS / 2;
        let mut a = Matrix::new(hub + 1);
        for i in 0..hub {
            a.add(i, i, 2.);
            a.add(i, hub, -1.);
            a.add(hub, i, -1.);
        }
        a.add(hub, hub, 2.);
        a.freeze();
        let (dense, mut values) = dense_plan(&a, 1, 1)?;
        let Plan {
            full, mut blocks, ..
        } = Arc::try_unwrap(dense).unwrap();
        for (i, block) in blocks.iter_mut().enumerate() {
            if i != device {
                block.kind = Kind::Mesh;
                block.entries.clear();
                block.branch(Node(i), GROUND).g = 1. + (i / 3 % 2) as f64;
                block.branch(Node(i), Node(hub)).c = 1.;
                block.order();
            }
        }
        let plan = Arc::new(Plan::from_blocks(&a, &full, blocks, 1).unwrap());
        let slot = |i, j| full.slots().1[a.slot(i, j)];
        let mut rhs = vec![-0.; a.dim()];
        let mut serial = State::new(plan.clone(), 1)?;
        let mut wide = State::new(plan.clone(), 20)?;
        // Signed zero coefficients occupy distinct slots. The fifth key
        // evicts 1.0 even though it was revisited twice (FIFO).
        for (step, (k, hit)) in [
            (1_f64, false),
            (-0., false),
            (1., true),
            (2., false),
            (1., true),
            (0., false),
            (-0., true),
            (3., false),
            (1., false),
        ]
        .into_iter()
        .enumerate()
        {
            for i in 0..hub {
                if i == device {
                    values[slot(i, i)] = 2. + step as f64;
                } else {
                    values[slot(i, i)] = 1. + (i / 3 % 2) as f64 + k;
                    values[slot(i, hub)] = -k;
                    values[slot(hub, i)] = -k;
                }
            }
            values[slot(hub, hub)] = 2. + (hub - 1) as f64 * k;
            rhs.fill(-0.);
            if step != 2 {
                rhs[hub - 1] = step as f64 + 1.;
                rhs[device] = 0.25;
            }
            let solve = |state: &mut State, workers| -> Result<_> {
                let mut y = Vec::new();
                state.solve(
                    System {
                        matrix: &a,
                        values: &values,
                        rhs: &rhs,
                        workers,
                    },
                    &mut y,
                    RankPolicy::Strict,
                    &mut NewtonTiming::default(),
                    Some(Stamp {
                        k,
                        iter: 0,
                        mode: SparseLuMode::CrossStageRefactor,
                        limited: false,
                        calls: &mut (0, 0),
                    }),
                )?;
                assert!(state.same_full_stamp(&values));
                Ok((bits(&state.red), bits(&state.rhs_red), bits(&y)))
            };
            let mut fresh = State::new(plan.clone(), 1)?;
            let expected = solve(&mut fresh, 1)?;
            if step == 2 {
                assert_eq!(expected.2, bits(&rhs));
            }
            let count = |s: &State| s.outputs.iter().map(|o| o.eliminations).sum::<usize>();
            assert!(count(&fresh) > 0);
            for (state, workers) in [(&mut serial, 1), (&mut wide, 20)] {
                let before = count(state);
                assert_eq!(solve(state, workers)?, expected, "step {step}, {workers}T");
                assert_eq!(count(state) - before, if hit { 0 } else { count(&fresh) });
                for (out, reference) in state.outputs.iter().zip(&fresh.outputs) {
                    assert_eq!(bits(&out.data), bits(&reference.data));
                    assert_eq!(bits(&out.total), bits(&reference.total));
                    assert_eq!(out.incident, reference.incident);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn mesh_cache_eviction_and_failed_refill_discard_partial_factors() -> Result<()> {
        // At k=0 the second spoke opens after the first has been packed.
        let hub = 20 * FACTOR_BLOCKS + 1;
        let mut a = Matrix::new(hub + 1);
        for i in 0..hub {
            a.add(i, i, 1.);
            a.add(i, hub, -1.);
            a.add(hub, i, -1.);
        }
        a.add(hub, hub, 1.);
        a.freeze();
        let (dense, mut values) = dense_plan(&a, 1, 1)?;
        let Plan {
            full, mut blocks, ..
        } = Arc::try_unwrap(dense).unwrap();
        for (i, block) in blocks.iter_mut().enumerate() {
            block.kind = Kind::Mesh;
            block.entries.clear();
            block.branch(Node(i), Node(hub)).c = 1.;
            if i != 1 {
                block.branch(Node(i), GROUND).g = 1.;
            }
            block.order();
        }
        let plan = Arc::new(Plan::from_blocks(&a, &full, blocks, 1).unwrap());
        let rhs = vec![-0.; a.dim()];
        let mut reduce = |state: &mut State, k: f64, workers| {
            values[full.slots().1[a.slot(hub, hub)]] = 1. + hub as f64 * k;
            state.reduce(
                &values,
                &rhs,
                Some((k, Refresh::Full)),
                false,
                workers,
                RankPolicy::Strict,
            )
        };
        for workers in [1, 20] {
            let mut state = State::new(plan.clone(), workers)?;
            for k in 1..=MESH_CACHE_SLOTS + 1 {
                reduce(&mut state, k as f64, workers)?;
            }
            let cache = &state.mesh_cache;
            assert_eq!(cache.next, 1);
            assert!(!cache.keys.contains(&Some(1_f64.to_bits())));
            assert_eq!(cache.keys[1], Some(2_f64.to_bits()));
            let mut expected = cache.keys;
            expected[1] = None;
            assert!(reduce(&mut state, 0., workers).is_err());
            assert_eq!(state.mesh_cache.keys, expected);
            assert_eq!(state.mesh_cache.next, 1);
            assert_eq!(state.mesh_cache.batches[0][1].pivots.len(), 1);

            // A surviving key hits. The displaced key must be rebuilt.
            let before = state.outputs[0].eliminations;
            reduce(&mut state, 3., workers)?;
            assert_eq!(state.outputs[0].eliminations, before);
            reduce(&mut state, 2., workers)?;
            assert_eq!(state.outputs[0].eliminations, before + 1);
            assert_eq!(state.mesh_cache.keys[1], Some(2_f64.to_bits()));
            let mut fresh = State::new(plan.clone(), 1)?;
            reduce(&mut fresh, 2., 1)?;
            assert_eq!(bits(&state.red), bits(&fresh.red));
            assert_eq!(bits(&state.rhs_red), bits(&[-0.]));
            for (out, reference) in state.outputs.iter().zip(&fresh.outputs) {
                assert_eq!(bits(&out.data), bits(&reference.data));
                assert_eq!(bits(&out.total), bits(&reference.total));
                assert_eq!(out.incident, reference.incident);
            }
        }
        Ok(())
    }

    #[test]
    fn fast_mesh_matches_checked_and_uncondensed_bits() -> Result<()> {
        // Dyadic pivots and a power-of-two separator make the result exact
        // in either elimination order, including the full sparse solve.
        let mut b = CircuitBuilder::new();
        let hub = b.node("hub");
        b.resistor(hub, GROUND, 1. / 1024.);
        let d = b.node("d");
        b.diode(d, GROUND, 1e-14, 0.026);
        b.resistor(d, GROUND, 1.);
        let leaves: Vec<_> = (0..2048).map(|_| b.private_node()).collect();
        for &leaf in &leaves {
            b.resistor(hub, leaf, 1.);
            b.capacitor(leaf, GROUND, 1.);
        }
        let c = b.build()?;
        let mut history = c.initial();
        for &leaf in &leaves {
            history[leaf.0] = 1.;
        }
        let run = |workers, condense, fast| -> Result<_> {
            let mut c = c.worker_clone()?;
            c.condense = condense;
            c.set_osdi_workers(workers);
            c.workspace.lock().unwrap().fast_solve = fast;
            let (x, _) = c.stage(1., &c.initial(), 1., &history, &Backend::Sparse)?;
            assert_eq!(x[hub.0], 0.5);
            assert!(leaves.iter().all(|leaf| x[leaf.0] == 0.75));
            let timing = c.newton_timing();
            assert_eq!(
                timing.condensed_rows,
                if condense { leaves.len() } else { 0 }
            );
            assert_eq!(timing.condense_fallbacks, 0);
            Ok(bits(&x))
        };
        let reference = run(1, false, false)?;
        for workers in [1, 20] {
            for fast in [false, true] {
                assert_eq!(run(workers, false, fast)?, reference);
                assert_eq!(run(workers, true, fast)?, reference);
            }
        }
        Ok(())
    }

    #[test]
    fn parallel_schur_chord_disconnects_and_reconnects_the_tail_block() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let hub = b.node("hub");
        b.resistor(hub, GROUND, 2.);
        // A separate nonlinear row keeps this on the Newton path and
        // prevents dispatch to the specialized star solver.
        let d = b.node("d");
        b.diode(d, GROUND, 1e-14, 0.026);
        b.resistor(d, GROUND, 1.);
        let count = PARALLEL_CHORD_BLOCKS;
        let spokes: Vec<_> = (0..count).map(|_| b.private_node()).collect();
        for &node in &spokes {
            b.resistor(node, GROUND, 1.);
            b.capacitor(node, hub, 1.);
        }
        let tail = spokes.last().unwrap().0;
        let drive = (count + 1) as f64;
        let circuit = b.build()?;
        let run = |workers| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.condense = true;
            c.set_osdi_workers(workers);
            let mut trace = Vec::new();
            for k in [1., 0., 1.] {
                c.stage(1., &c.initial(), k, &[], &Backend::Sparse)?;
                let mut w = c.workspace.lock().unwrap();
                assert_eq!(w.timing.condensed_rows, count);
                assert_eq!(w.timing.condense_fallbacks, 0);
                assert!(w.condense_active());
                let calls = w.lu_calls;
                w.direct_csc = true;
                w.rhs.fill(-0.);
                w.rhs[tail] = drive;
                let mut y = Vec::new();
                w.direct_solve(k, &mut y, RankPolicy::Strict).unwrap()?;
                assert_eq!(w.lu_calls, calls);
                assert_chord_dispatch(w.condense.as_ref().unwrap(), workers);
                // With open capacitors the tail cannot contribute even +0
                // to the hub. At k=1 each spoke contributes 1/2 S and
                // the tail transfers half its RHS, giving exactly 1 V.
                let mut expected = vec![-0.; w.rhs.len()];
                expected[tail] = drive;
                if k == 1. {
                    expected.fill(0.5);
                    expected[d.0] = -0.;
                    expected[hub.0] = 1.;
                    expected[tail] = (drive + 1.) / 2.;
                }
                assert_eq!(y.len(), expected.len());
                for (row, (&value, target)) in y.iter().zip(expected).enumerate() {
                    assert_eq!(value.to_bits(), target.to_bits(), "k={k}, row {row}");
                }
                trace.extend(bits(&y));
            }
            Ok(trace)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn cancelled_coupling_and_grounded_islands_stay_condensed() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let l = b.node("l");
        let r = b.node("r");
        let mid = b.private_node();
        // Elimination subtracts 1/2 from both diagonals and off-diagonals.
        let tiny = 2_f64.powi(-48);
        let shunt = 2_f64.powi(-28);
        b.resistor(l, mid, 1.);
        b.resistor(mid, r, 1.);
        b.vccs(l, GROUND, r, GROUND, 0.5 + tiny);
        b.vccs(r, GROUND, r, GROUND, -0.5 + shunt);
        b.current(GROUND, l, Source::Dc(0.5));
        b.current(r, GROUND, Source::Dc(0.5));
        let d = b.node("d");
        b.diode(d, GROUND, 1e-14, 0.026);
        b.resistor(d, GROUND, 1.);
        // Grounded R-C pairs have no retained terminals. Give their local
        // equations nonzero history so expansion must actually solve them.
        let mut islands = Vec::new();
        for _ in 0..MIN_ELIMINATED / 2 {
            let a = b.private_node();
            let z = b.private_node();
            b.resistor(a, GROUND, 1.);
            b.capacitor(a, z, 1.);
            b.resistor(z, GROUND, 1.);
            islands.push((a, z));
        }
        let cap = b.private_node();
        b.capacitor(cap, GROUND, 2.);
        let c = b.build()?;
        let mut history = c.initial();
        for &(a, z) in &islands {
            history[a.0] = 3.;
            history[z.0] = -3.;
        }
        history[cap.0] = 4.;
        let run = |workers| -> Result<_> {
            let mut c = c.worker_clone()?;
            c.condense = true;
            c.set_osdi_workers(workers);
            let (x, _) = c.stage(1., &c.initial(), 1., &history, &Backend::Sparse)?;
            let w = c.workspace.lock().unwrap();
            assert_eq!(w.timing.condense_fallbacks, 0);
            assert_eq!(w.timing.condensed_rows, 2 * islands.len() + 2);
            let state = w.condense.as_ref().unwrap();
            let plan = &state.plan;
            assert_eq!(plan.kept, [l.0, r.0, d.0]);
            assert!(plan.blocks[1..].iter().all(|b| b.boundary.is_empty()));
            let slots = plan.symbolic.slots().1;
            assert_eq!(state.red[slots[plan.matrix.slot(0, 1)]], tiny);
            assert_eq!(state.red[slots[plan.matrix.slot(1, 1)]], shunt);
            for &(a, z) in &islands {
                assert_eq!([x[a.0], x[z.0]], [1., -1.]);
            }
            assert_eq!(x[cap.0], 2.);
            Ok(bits(&x))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn cancelled_row_or_column_cannot_gain_an_off_diagonal_pivot() -> Result<()> {
        // Bx l 0 I=if(time>0,0,v(l)) makes only the initial DC system nonsingular.
        struct Bx([Node; 2]);
        impl DeviceEval for Bx {
            fn behavioral_source(&self) -> Option<&str> {
                Some("Bx")
            }
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
                s.clear(2);
                if p.time <= 0. {
                    s.f.copy_from_slice(&[p.x[0], -p.x[0]]);
                    s.jf[0] = 1.;
                    s.jf[2] = -1.;
                }
                crate::EvalFlags::default()
            }
        }

        let deck = crate::parse_spice_str("Cancelled row\n.tran 1n 3n", None)?;
        // Eliminating m leaves Sll = 0 and Slr = -2^-50. Transposing
        // G2 puts that same residue in the otherwise zero column instead.
        // Gby gives that row (or column) a resolved entry in another
        // block, but it competes with d for the same pivot.
        for (transpose, bypass) in [(false, false), (true, false), (false, true), (true, true)] {
            let mut b = CircuitBuilder::new();
            let l = b.node("l");
            let m = b.node("m");
            let r = b.node("r");
            let d = b.node("d");
            b.resistor(l, m, 0.04);
            b.resistor(m, r, 0.09090909090909091);
            b.resistor(m, GROUND, 0.25);
            b.vccs(l, GROUND, l, GROUND, -9.375);
            let (out, control) = if transpose { (r, l) } else { (l, r) };
            b.vccs(out, GROUND, control, GROUND, 6.875);
            if bypass {
                let (out, control) = if transpose { (d, l) } else { (l, d) };
                b.vccs(out, GROUND, control, GROUND, 1e-3);
            }
            b.resistor(d, GROUND, 1.);
            b.capacitor(d, GROUND, 1e-12);
            for i in 0..511 {
                let x = b.node(&format!("x{i}"));
                b.resistor(x, d, 1.);
            }
            b.device(Box::new(Bx([l, GROUND])));
            let c = b.build()?;
            let run = |condense, osdi_workers| -> Result<_> {
                let config = Config {
                    condense,
                    osdi_workers,
                    backend: Backend::Sparse,
                    ..deck.transient_config()?
                };
                let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
                let err = sim.advance(3e-9).unwrap_err();
                if condense {
                    assert!(sim.circuit.newton_timing().condense_fallbacks > 0);
                }
                Ok(err)
            };
            let reference = run(false, 1)?;
            assert!(
                reference.to_string().contains("singular sparse pivot"),
                "{reference}"
            );
            for (condense, workers) in [(true, 1), (false, 20), (true, 20)] {
                assert_eq!(run(condense, workers)?, reference);
            }
        }
        Ok(())
    }

    #[test]
    fn floating_hub_cannot_gain_a_schur_pivot() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let hub = b.node("hub");
        for i in 0..512 {
            let leaf = b.private_node();
            b.resistor(hub, leaf, if i % 2 == 0 { 5. } else { 57. });
        }
        let d = b.node("d");
        b.diode(d, GROUND, 1e-14, 0.026);
        b.resistor(d, GROUND, 1.);
        let circuit = b.build()?;
        let mut pivot = circuit.core.g.get(hub.0, hub.0);
        for i in 1..=512 {
            pivot -= circuit.core.g.get(i, i);
        }
        assert_eq!(pivot, 2_f64.powi(-50));
        for workers in [1, 20] {
            let mut c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            c.condense = true;
            let err = c
                .stage(1., &c.initial(), 1., &[], &Backend::Sparse)
                .unwrap_err();
            assert!(err.to_string().contains("singular"), "{err}");
            assert_eq!(c.newton_timing().condense_fallbacks, 1);
        }
        Ok(())
    }

    #[test]
    fn cancelled_hub_with_a_resolved_shunt_uses_the_full_system() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let hub = b.node("hub");
        for _ in 0..512 {
            let leaf = b.private_node();
            b.resistor(hub, leaf, 1.);
        }
        let shunt = 2_f64.powi(-20);
        b.resistor(hub, GROUND, shunt.recip());
        b.current(GROUND, hub, Source::Dc(shunt));
        let d = b.node("d");
        b.diode(d, GROUND, 1e-14, 0.026);
        b.resistor(d, GROUND, 1.);
        let mut c = b.build()?;
        c.condense = true;
        let (x, _) = c.stage(1., &c.initial(), 1., &[], &Backend::Sparse)?;
        assert_eq!(x[hub.0], 1.);
        assert!(c.newton_timing().condense_fallbacks > 0);
        Ok(())
    }

    #[test]
    fn parallel_expand_is_bit_exact_for_interleaved_interiors() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let hub = b.node("hub");
        b.diode(hub, GROUND, 1e-14, 0.026);
        b.resistor(hub, GROUND, 1.);
        // Twenty full chunks and a short tail. Each block's two interior
        // nodes are separated by the other blocks' nodes in the full system.
        let count = 20 * BLOCKS_PER_CHUNK + 1;
        let first: Vec<_> = (0..count).map(|_| b.private_node()).collect();
        for &node in &first {
            let last = b.private_node();
            b.resistor(hub, node, 1.);
            b.resistor(node, last, 2.);
            b.resistor(last, GROUND, 4.);
        }
        let c = b.build()?;
        let w = c.workspace.lock().unwrap();
        let a = &w.matrix;
        c.core
            .plans
            .newton_plan
            .get_or_init(|| NewtonPlan::analyze(a));
        let plan = Plan::build(&c, a, MIN_ELIMINATED).unwrap();
        assert_eq!(plan.blocks.len(), count);
        let slots = plan.full.slots().1;
        let mut values = vec![0.; a.nnz()];
        let mut rhs = vec![-0.; a.dim()];
        for i in 0..a.dim() {
            for s in a.row_slots(i) {
                values[slots[s]] = c.core.g.get(i, a.column_at(s));
            }
        }
        for (i, node) in first[..count - 1].iter().enumerate() {
            rhs[node.0] = (i + 1) as f64;
        }
        let mut state = State::new(plan.clone(), 20)?;
        state.reduce(
            &values,
            &rhs,
            Some((1., Refresh::Full)),
            false,
            1,
            RankPolicy::Strict,
        )?;
        state.solution.push(-0.);
        let mut serial = Vec::new();
        state.expand(a, &values, &rhs, &mut serial, 1, RankPolicy::Strict)?;
        assert!(serial[first[0].0] > 0.);
        for &row in &plan.blocks.last().unwrap().interior {
            assert_eq!(serial[row].to_bits(), (-0_f64).to_bits());
        }
        let mut parallel = vec![f64::NAN; a.dim()];
        state.expand(a, &values, &rhs, &mut parallel, 20, RankPolicy::Strict)?;
        assert_eq!(bits(&serial), bits(&parallel));
        Ok(())
    }

    #[test]
    fn mesh_expansion_checks_reciprocity_and_preserves_negative_zero() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let hub = b.node("hub");
        let leaf = b.private_node();
        b.diode(hub, GROUND, 1e-14, 0.026);
        b.resistor(hub, GROUND, 1.);
        b.resistor(hub, leaf, 1.);
        let c = b.build()?;
        let w = c.workspace.lock().unwrap();
        let a = &w.matrix;
        c.core
            .plans
            .newton_plan
            .get_or_init(|| NewtonPlan::analyze(a));
        let plan = Plan::build(&c, a, 1).unwrap();
        let slots = plan.full.slots().1;
        let mut values = vec![0.; a.nnz()];
        for i in 0..a.dim() {
            for s in a.row_slots(i) {
                values[slots[s]] = c.core.g.get(i, a.column_at(s));
            }
        }
        let mut state = State::new(plan.clone(), 1)?;
        let rhs = [-0.; 2];
        state.reduce(
            &values,
            &rhs,
            Some((1., Refresh::Full)),
            false,
            1,
            RankPolicy::Strict,
        )?;
        state.solution.push(-0.);
        let mut x = vec![];
        state.expand(a, &values, &rhs, &mut x, 1, RankPolicy::Strict)?;
        assert_eq!(bits(&x), bits(&rhs));
        // The interior residual alone is blind to the reverse coupling.
        values[slots[a.slot(hub.0, leaf.0)]] = -2.;
        assert!(state
            .expand(a, &values, &rhs, &mut x, 1, RankPolicy::Strict)
            .is_err());
        state.expand(a, &values, &rhs, &mut x, 1, RankPolicy::InteriorNewton)?;
        assert_eq!(bits(&x), bits(&rhs));
        state.expand(a, &values, &rhs, &mut x, 1, RankPolicy::NonlinearNewton)?;
        assert_eq!(bits(&x), bits(&rhs));
        values[slots[a.slot(hub.0, leaf.0)]] = -1.;
        state.outputs[0].r[0] = f64::INFINITY;
        assert!(state
            .expand(a, &values, &rhs, &mut x, 1, RankPolicy::InteriorNewton)
            .is_err());
        assert!(state
            .expand(a, &values, &rhs, &mut x, 1, RankPolicy::NonlinearNewton)
            .is_err());
        Ok(())
    }

    #[test]
    fn nonlinear_expand_accepts_rounded_correction_but_rejects_nonfinite() -> Result<()> {
        use RankPolicy::{NonlinearNewton, Strict};
        let mut a = Matrix::new(2);
        a.add(0, 0, 2.);
        a.add(1, 1, 1.);
        a.freeze();
        let (plan, values) = dense_plan(&a, 1, 1)?;
        let mut state = State::new(plan, 1)?;
        // Half the smallest subnormal rounds to zero. The correction is
        // correctly rounded, yet its relative linear residual is one.
        let rhs = [f64::from_bits(1), -0.];
        state.reduce(
            &values,
            &rhs,
            Some((1., Refresh::Full)),
            false,
            1,
            NonlinearNewton,
        )?;
        state.solution.push(-0.);
        let mut y = Vec::new();
        state.expand(&a, &values, &rhs, &mut y, 1, NonlinearNewton)?;
        assert_eq!(bits(&y), bits(&[0., -0.]));
        assert_eq!(
            state.expand(&a, &values, &rhs, &mut y, 1, Strict),
            Err(error("condensed interior residual failed"))
        );
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            state.outputs[0].r[0] = bad;
            assert_eq!(
                state.expand(&a, &values, &rhs, &mut y, 1, NonlinearNewton),
                Err(error("nonfinite condensed solution"))
            );
        }
        Ok(())
    }

    fn square<const N: usize>(rows: [[f64; N]; N]) -> Square {
        let mut d = [[0.; MAX_INTERIOR]; MAX_INTERIOR];
        for (dst, row) in d.iter_mut().zip(rows) {
            dst[..N].copy_from_slice(&row);
        }
        d
    }

    fn packed_lu(lu: &Square, n: usize) -> Vec<f64> {
        lu[..n].iter().flat_map(|row| &row[..n]).copied().collect()
    }

    fn check_residual(d: &Square, b: &Interior, x: &Interior, n: usize) {
        let mut max_error = 0_f64;
        let mut scale = 0_f64;
        for i in 0..n {
            let mut dx = 0.;
            let mut row_sum = 0.;
            for (&v, &xi) in d[i][..n].iter().zip(x) {
                dx += v * xi;
                row_sum += (v * xi).abs();
            }
            assert!(dx.is_finite() && row_sum.is_finite());
            max_error = max_error.max((dx - b[i]).abs());
            scale = scale.max(row_sum);
        }
        assert!(
            max_error <= 8. * f64::EPSILON * scale,
            "{max_error:e} vs {scale:e}"
        );
    }

    #[test]
    fn rook_distinct_permutations() -> Result<()> {
        let d = square([[1., 4., 0.5], [2., 1., 8.], [3., 0.25, 1.]]);
        let mut b = [0.; MAX_INTERIOR];
        b[..3].copy_from_slice(&[1., -2., 0.5]);
        let mut lu = d;
        let mut rook = Rook::default();
        rook.factor(&mut lu, 3)?;
        assert_eq!(rook.p[..3], [2, 0, 1]);
        assert_eq!(rook.q[..3], [0, 1, 2]);
        let x = rook.solve(&packed_lu(&lu, 3), 3, &b);
        for (&v, exact) in x.iter().zip([90_f64 / 343., 78. / 343., -118. / 343.]) {
            assert!(v.to_bits().abs_diff(exact.to_bits()) <= 4, "{v} vs {exact}");
        }
        check_residual(&d, &b, &x, 3);
        Ok(())
    }

    #[test]
    fn direct_two_row_pivots_match_full_rook_bitwise() {
        // Include both tie directions, a second-column row change, and
        // singular blocks. Check the majorant as well as the solution.
        let entries = [-3., -1., -0., 0., 1., 2., 3.];
        for mut code in 0..entries.len().pow(4) {
            let mut d: [[f64; 2]; 2] = std::array::from_fn(|_| {
                std::array::from_fn(|_| {
                    let v = entries[code % entries.len()];
                    code /= entries.len();
                    v
                })
            });
            let mut full = square(d);
            let (mut small, mut reference) = (Rook::default(), Rook::default());
            let fast = small.factor(&mut d, 2);
            let wide = reference.factor(&mut full, 2);
            assert_eq!(fast.is_ok(), wide.is_ok());
            let (Ok(scale), Ok(bound)) = (fast, wide) else {
                continue;
            };
            assert_eq!(small.p[..2], reference.p[..2]);
            assert_eq!(small.q[..2], reference.q[..2]);
            let lu = packed_lu(&full, 2);
            assert_eq!(bits(d.as_flattened()), bits(&lu));
            assert_eq!(bits(scale.as_flattened()), bits(&packed_lu(&bound, 2)));
            for b in [[-0., -0.], [0., -0.], [1. / 3., -5.]] {
                let mut rhs = [0.; MAX_INTERIOR];
                rhs[..2].copy_from_slice(&b);
                let (x, sx) = small.solve_scaled(d.as_flattened(), &scale, 2, &b);
                let (y, sy) = reference.solve_scaled(&lu, &bound, 2, &rhs);
                assert_eq!(bits(&x), bits(&y[..2]));
                assert_eq!(bits(&sx), bits(&sy[..2]));
            }
        }
    }

    #[test]
    fn rook_random_unsymmetric() -> Result<()> {
        let mut seed = 0x145a_37c5_4b90_f781_u64;
        let mut draw = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            let sign = if seed & 1 == 0 { 1. } else { -1. };
            sign * 10_f64.powf(15. * (seed >> 11) as f64 / (1u64 << 53) as f64 - 12.)
        };
        let mut different = 0;
        for n in 1..=MAX_INTERIOR {
            for _ in 0..1000 {
                let mut d = [[0.; MAX_INTERIOR]; MAX_INTERIOR];
                let mut b = [0.; MAX_INTERIOR];
                for i in 0..n {
                    for v in &mut d[i][..n] {
                        *v = draw();
                    }
                    b[i] = draw();
                }
                let mut lu = d;
                let mut rook = Rook::default();
                rook.factor(&mut lu, n)?;
                different += usize::from(rook.p != rook.q);
                check_residual(&d, &b, &rook.solve(&packed_lu(&lu, n), n, &b), n);
            }
        }
        assert!(different > 0);
        Ok(())
    }

    fn rook_rows(gap: f64) -> [[f64; 3]; 3] {
        // The search walks columns 0 -> 1 -> 2 before taking the 8.
        // After both permutations the last pivot is gap/4, with a
        // cancellation bound of 3/2 + 3*gap/4 for nonnegative gaps.
        [[1., 2., 0.], [0., 1., 2. + gap], [0., 4., 8.]]
    }

    #[test]
    fn rook_multi_step_search_rejects_unresolved_last_pivot() -> Result<()> {
        let mut rook = Rook::default();
        for gap in [0., 4. * PIVOT_TAU] {
            let mut lu = square(rook_rows(gap));
            assert!(rook.factor(&mut lu, 3).is_err());
            assert_eq!(lu[2][2], gap / 4.);
        }
        let gap = 8. * PIVOT_TAU;
        let d = square(rook_rows(gap));
        let mut lu = d;
        let scale = rook.factor(&mut lu, 3)?;
        assert_eq!(rook.p[..3], [2, 0, 1]);
        assert_eq!(rook.q[..3], [2, 1, 0]);
        assert_eq!(lu[2][2], gap / 4.);
        assert_eq!(scale[2][2], 1.5 + 0.75 * gap);
        let mut b = [0.; MAX_INTERIOR];
        b[..3].copy_from_slice(&[5., 8. + 3. * gap, 32.]);
        let (x, bounds) = rook.solve_scaled(&packed_lu(&lu, 3), &scale, 3, &b);
        assert_eq!(bits(&x[..3]), bits(&[1., 2., 3.]));
        check_residual(&d, &b, &x, 3);
        for i in 0..3 {
            assert!(bounds[i].is_finite() && bounds[i] >= x[i].abs());
        }
        let zero = rook.solve(&packed_lu(&lu, 3), 3, &[-0.; MAX_INTERIOR]);
        assert_eq!(bits(&zero[..3]), bits(&[-0.; 3]));
        Ok(())
    }

    #[test]
    fn rook_guards_and_ties() -> Result<()> {
        let mut rook = Rook::default();
        let mut lu = square([[0., 1.], [2., 0.]]);
        rook.factor(&mut lu, 2)?;
        assert_eq!(rook.p[..2], [1, 0]);
        for v in [1., 1. + f64::EPSILON, f64::NAN, f64::INFINITY] {
            assert!(rook.factor(&mut square([[1., 1.], [1., v]]), 2).is_err());
        }
        rook.factor(&mut square([[1e2, 0.], [0., 1e-12]]), 2)?;
        rook.factor(&mut square([[2., -2.], [-2., 1.]]), 2)?;
        assert_eq!(rook.p[..2], [0, 1]);
        assert_eq!(rook.q[..2], [0, 1]);
        rook.factor(&mut square([[1., 4., -4.], [1., 2., 0.], [0., 0., 1.]]), 3)?;
        assert_eq!((rook.p[0], rook.q[0]), (0, 1));
        Ok(())
    }

    // Each n-row interior shares the final m boundary rows.
    fn dense_plan(a: &Matrix, n: usize, m: usize) -> Result<(Arc<Plan>, Vec<f64>)> {
        let full = NewtonPlan::analyze(a)?;
        let (_, slots) = full.slots();
        let mut values = vec![0.; a.nnz()];
        for i in 0..a.dim() {
            for &(j, v) in a.row(i) {
                values[slots[a.slot(i, j)]] = v;
            }
        }
        let mut blocks = Vec::new();
        for start in (0..a.dim() - m).step_by(n) {
            let interior: Vec<_> = (start..start + n).collect();
            let boundary: Vec<_> = (a.dim() - m..a.dim()).collect();
            let nodes = interior.iter().chain(&boundary);
            let mut entries = Vec::new();
            for (i, &r) in nodes.clone().enumerate() {
                for (j, &c) in nodes.clone().enumerate() {
                    if (i < n || j < n) && a.get(r, c) != 0. {
                        entries.push((i, j, slots[a.slot(r, c)]));
                    }
                }
            }
            blocks.push(Block {
                kind: Kind::Dense,
                interior,
                boundary,
                branches: vec![],
                order: vec![],
                entries: Block::dense_slots(n, m, entries),
            });
        }
        Ok((
            Arc::new(Plan::from_blocks(a, &full, blocks, n).unwrap()),
            values,
        ))
    }

    #[test]
    fn empty_interior_declines_without_disabling_separator_only_plans() -> Result<()> {
        let mut a = Matrix::new(1);
        a.add(0, 0, 1.);
        a.freeze();
        let (plan, _) = dense_plan(&a, 1, 0)?;
        let Plan {
            full, mut blocks, ..
        } = Arc::try_unwrap(plan).unwrap();
        blocks[0].boundary = std::mem::take(&mut blocks[0].interior);
        assert!(Plan::from_blocks(&a, &full, blocks, 0).is_none());
        assert!(Plan::from_blocks(&a, &full, vec![], 0).is_some());
        Ok(())
    }

    fn check_dense_warning<const N: usize>(
        rows: [[f64; N]; N],
        n: usize,
        expected: &[f64],
        expected_scale: f64,
    ) -> Result<()> {
        let mut a = Matrix::new(N);
        for (i, row) in rows.iter().enumerate() {
            for (j, &v) in row.iter().enumerate() {
                a.add(i, j, v);
            }
        }
        a.freeze();
        let m = if expected.len() == 1 { 1 } else { 2 };
        let (plan, values) = dense_plan(&a, n, m)?;
        for (workers, policy) in [1, 20].into_iter().flat_map(|workers| {
            [RankPolicy::Strict, RankPolicy::InteriorNewton].map(|policy| (workers, policy))
        }) {
            let mut state = State::new(plan.clone(), workers)?;
            let result = state.try_iteration(
                System {
                    matrix: &a,
                    values: &values,
                    rhs: &[-0.; N],
                    workers,
                },
                Stamp {
                    k: 1.,
                    iter: 0,
                    mode: SparseLuMode::CrossStageRefactor,
                    limited: false,
                    calls: &mut (0, 0),
                },
                &mut Vec::new(),
                policy,
                &mut NewtonTiming::default(),
            );
            assert_eq!(bits(&state.red), bits(expected));
            assert!(state.rank_warning && matches!(result, Iteration::VerifyRank));
            assert_eq!(state.cancel_scales.iter().sum::<f64>(), expected_scale);
            for out in &state.outputs {
                assert_eq!(bits(&out.r[..n]), bits(&[-0.; N][..n]));
            }
        }
        if expected_scale.is_finite() {
            assert!(crate::linear::verify_csc_rank(&a, plan.full.slots().1, &values).is_err());
        }
        Ok(())
    }

    #[test]
    fn dense_schur_cancellation_cannot_supply_a_pivot() -> Result<()> {
        // In CSC order, the first row's only candidate is the rounding
        // error in 1 - 49 * (1 / 49), here from the final dot product.
        let tiny = 2_f64.powi(-53);
        check_dense_warning(
            [
                [49., 0., 0., 1.],
                [0., 1., 0., 1.],
                [49., -1., 0., 0.],
                [0., 0., 1., 0.],
            ],
            2,
            &[0., 1., tiny, 0.],
            2.,
        )?;
        // Forward substitution, with the residual off and on the diagonal.
        check_dense_warning(
            [
                [49., 0., 0., 49.],
                [1., 1., 0., 1.],
                [0., 1., 0., 0.],
                [0., 0., 1., 0.],
            ],
            2,
            &[0., 1., -tiny, 0.],
            2.,
        )?;
        check_dense_warning(
            [
                [49., 0., 49., 0.],
                [1., 1., 1., 0.],
                [0., 1., 0., 0.],
                [0., 0., 0., 1.],
            ],
            2,
            &[-tiny, 0., 0., 1.],
            2.,
        )?;
        // Backward substitution.
        check_dense_warning(
            [
                [64., 49., 0., 1.],
                [0., 49., 0., 1.],
                [64., 0., 0., 0.],
                [0., 0., 1., 0.],
            ],
            2,
            &[0., 1., -tiny, 0.],
            2.,
        )?;
        // The first pivot cancels U[1,2] before either solve.
        check_dense_warning(
            [
                [49., 0., 49., 0., 0.],
                [1., 2., 1., 0., 0.],
                [0., 0., 1., 0., 1.],
                [0., 2., 0., 0., 0.],
                [0., 0., 0., 1., 0.],
            ],
            3,
            &[0., 1., tiny, 0.],
            3.,
        )?;
        // Add a second block where the same cancellation
        // enters L[2,1] and its scale must be divided by the second pivot.
        check_dense_warning(
            [
                [49., 0., 49., 0., 0., 0., 0., 0.],
                [1., 2., 1., 0., 0., 0., 0., 0.],
                [0., 0., 1., 0., 0., 0., 0., 1.],
                [0., 0., 0., 49., 49., 0., 0., 0.],
                [0., 0., 0., 0., 2., 0., 0., 2.],
                [0., 0., 0., 1., 1., 1., 0., 0.],
                [0., 2., 0., 0., 0., 1., 0., 0.],
                [0., 0., 0., 0., 0., 0., 1., 0.],
            ],
            3,
            &[0., 1., 2. * tiny, 0.],
            6.,
        )
    }

    #[test]
    fn rook_trailing_update_carries_cancelled_upper_entry() -> Result<()> {
        // U[1,3] is roundoff, but its scale must reach U[2,3] through L[2,1].
        check_dense_warning(
            [
                [49., 0., 0., 49., 0.],
                [1., 2., 0., 1., 0.],
                [0., 1., 1., 0., 0.],
                [0., 0., 0., 1., 1.],
                [0., 0., 2., 0., 0.],
            ],
            4,
            &[-2_f64.powi(-53)],
            3.,
        )
    }

    #[test]
    fn rook_trailing_update_carries_cancelled_lower_entry() -> Result<()> {
        // Here L[2,1] carries the cancellation into an off-diagonal Schur entry.
        check_dense_warning(
            [
                [49., 49., 0., 0., 0., 0.],
                [0., 2., 0., 1., 0., 0.],
                [1., 1., 1., 0., 0., 0.],
                [0., 0., 0., 1., 0., 1.],
                [0., 0., 1., 0., 0., 0.],
                [0., 0., 0., 0., 1., 0.],
            ],
            4,
            &[0., 1., -2_f64.powi(-54), 0.],
            1.5,
        )
    }

    #[test]
    fn rook_partial_cancellation_keeps_resolved_pivots() -> Result<()> {
        let d = square([
            [1., 1., 1., 1.],
            [1., 1. + 1e-7, 1. + 1e-7, 1.],
            [1., 1. + 1e-7, 1. + 2e-7, 1.],
            [1., 1., 1., 2.],
        ]);
        let mut lu = d;
        let mut rook = Rook::default();
        rook.factor(&mut lu, 4)?;
        let b = [1., 2., 3., 4., 0., 0., 0., 0.];
        check_residual(&d, &b, &rook.solve(&packed_lu(&lu, 4), 4, &b), 4);
        Ok(())
    }

    #[test]
    fn dense_overflowing_majorant_cannot_hide_cancellation() -> Result<()> {
        // The second solution component is zero with infinite scale. Neither
        // the zero U entry nor the zero F entry should spread that infinity.
        let tiny = f64::MIN_POSITIVE;
        check_dense_warning(
            [
                [1., 0., 0., 4.],
                [1., tiny, 0., 4.],
                [0., 0., 49., 1.],
                [-0.25, 0., 49., 0.],
            ],
            3,
            &[2_f64.powi(-53)],
            2.,
        )?;
        // A nonzero F entry does transmit infinity. Even with two resolved
        // diagonal pivots this off-diagonal scale requires verification.
        check_dense_warning(
            [
                [1., 0., 0., 0., 4.],
                [1., tiny, 0., 0., 4.],
                [0., 0., 49., 0., 1.],
                [-0.25, 1., 49., 1., 0.],
                [0., 0., 0., 0., 1.],
            ],
            3,
            &[1., 0., 2_f64.powi(-53), 1.],
            f64::INFINITY,
        )
    }

    #[test]
    fn rook_parallel_permutations_and_chord_preserve_bits() -> Result<()> {
        let count = PARALLEL_CHORD_BLOCKS;
        let hub = 3 * count;
        let gap = 2_f64.powi(-16);
        let mut a = Matrix::new(hub + 1);
        let mut rhs = vec![1.; a.dim()];
        let mut expected = vec![1.; a.dim()];
        for start in (0..hub).step_by(3) {
            for (i, row) in rook_rows(gap).iter().enumerate() {
                for (j, &v) in row.iter().enumerate() {
                    a.add(start + i, start + j, v);
                }
            }
            a.add(start, hub, 1.);
            a.add(hub, start, -1.);
            let x = (start + 1) as f64;
            expected[start..start + 3].copy_from_slice(&[x, 2., 3.]);
            rhs[start..start + 3].copy_from_slice(&[x + 5., 8. + 3. * gap, 32.]);
            rhs[hub] -= x;
        }
        a.add(hub, hub, 1.);
        a.freeze();
        let (plan, values) = dense_plan(&a, 3, 1)?;
        let zero = vec![-0.; a.dim()];
        let run = |workers| -> Result<_> {
            let mut state = State::new(plan.clone(), workers)?;
            let system = |rhs| System {
                matrix: &a,
                values: &values,
                rhs,
                workers,
            };
            let mut y = Vec::new();
            let mut timing = NewtonTiming::default();
            let stamp = Stamp {
                k: 1.,
                iter: 0,
                mode: SparseLuMode::CrossStageRefactor,
                limited: false,
                calls: &mut (0, 0),
            };
            state.solve(
                system(&rhs),
                &mut y,
                RankPolicy::Strict,
                &mut timing,
                Some(stamp),
            )?;
            assert_eq!(state.red, [1. + count as f64]);
            let solution = bits(&y);
            state.solve(system(&zero), &mut y, RankPolicy::Strict, &mut timing, None)?;
            assert_chord_dispatch(&state, workers);
            Ok((solution, bits(&y)))
        };
        let serial = run(1)?;
        assert_eq!(serial, (bits(&expected), bits(&zero)));
        for workers in [2, 7, 20] {
            assert_eq!(serial, run(workers)?, "{workers} workers");
        }
        Ok(())
    }

    #[test]
    fn dense_parallel_reduction_preserves_bits_and_negative_zero() -> Result<()> {
        let count = 20 * FACTOR_BLOCKS + 1;
        let hub = 2 * count;
        let mut a = Matrix::new(hub + 1);
        let mut rhs = vec![-0.; a.dim()];
        for i in (0..hub).step_by(2) {
            a.add(i, i, 49.);
            a.add(i, hub, 49.);
            a.add(i + 1, i, 1.);
            a.add(i + 1, i + 1, 2.);
            a.add(i + 1, hub, 1.);
            a.add(hub, i + 1, 2.);
            if i + 2 < hub {
                rhs[i] = (i + 1) as f64;
            }
        }
        a.add(hub, hub, 1.);
        a.freeze();
        let (plan, values) = dense_plan(&a, 2, 1)?;
        let run = |workers, policy| -> Result<_> {
            let mut state = State::new(plan.clone(), workers)?;
            // Stale bounds must be neither read nor replaced on a fast stamp.
            for out in &mut state.outputs {
                out.data[out.scale_offset] = f64::NAN;
            }
            state.reduce(
                &values,
                &rhs,
                Some((1., Refresh::Full)),
                false,
                workers,
                policy,
            )?;
            let mut terms = Vec::new();
            for out in &state.outputs {
                let scale = out.data[out.scale_offset];
                if policy == RankPolicy::InteriorNewton {
                    assert!(scale.is_nan());
                } else {
                    assert_eq!(scale, 2.);
                }
                terms.push(out.data[0].to_bits());
                // One Schur term, one scale and a 2x2 LU precede wb.
                terms.extend(out.data[6..8].iter().map(|v| v.to_bits()));
            }
            state.solution.push(-0.);
            let mut y = Vec::new();
            state.expand(&a, &values, &rhs, &mut y, workers, policy)?;
            assert_eq!(bits(&y[hub - 2..]), bits(&[-0.; 3]));
            Ok((terms, bits(&state.red), bits(&state.rhs_red), bits(&y)))
        };
        let serial = run(1, RankPolicy::Strict)?;
        for workers in [1, 2, 7, 20] {
            for policy in [
                RankPolicy::Strict,
                RankPolicy::NonlinearNewton,
                RankPolicy::InteriorNewton,
            ] {
                assert_eq!(
                    run(workers, policy)?,
                    serial,
                    "{workers} workers, {policy:?}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn reduced_refactor_updates_only_the_changed_column() -> Result<()> {
        // Independent separator rows have no fill dependencies. Change a
        // single diagonal in the partial last group and leave the rest idle.
        const N: usize = 129;
        let mut matrix = Matrix::new(N);
        for i in 0..N {
            matrix.add(i, i, 1.);
        }
        matrix.freeze();
        let plan = ReducedPlan::analyze(&matrix)?;
        for workers in [1, 20] {
            let mut lu = ReducedLu::new(&matrix, &plan, workers)?;
            let mut values = [1.; N];
            let mut rhs = [-0.; N];
            rhs[N - 1] = 1.;
            let mut y = Vec::new();
            let mut calls = (0, 0);
            for (iter, d) in [1., 2., 4., 1.].into_iter().enumerate() {
                values[N - 1] = d;
                lu.solve(
                    System {
                        matrix: &matrix,
                        values: &values,
                        rhs: &rhs,
                        workers,
                    },
                    &mut y,
                    &mut Trial {
                        #[cfg(any(test, feature = "profiling-counters"))]
                        phase_stats: &mut ReducePhaseStats::default(),
                        stamp: Some(Stamp {
                            k: 1.,
                            iter,
                            mode: SparseLuMode::CrossStageRefactor,
                            limited: false,
                            calls: &mut calls,
                        }),
                        same_reduction: false,
                        changed_schur: None,
                        policy: RankPolicy::Strict,
                        timing: &mut NewtonTiming::default(),
                    },
                )?;
                let mut expected = rhs;
                expected[N - 1] /= d;
                assert_eq!(bits(&y), bits(&expected));
                assert_eq!(lu.numeric().stats().updated_columns, iter as u64);
            }
            assert_eq!(calls, (1, 3));
        }
        Ok(())
    }

    #[test]
    fn pivoted_condensed_lu_reuses_only_locked_unchanged_iterations() -> Result<()> {
        // Eliminating row 0 leaves a nonsingular off-diagonal pair. Its
        // structural diagonal forces the static schedule to fall back to GP.
        let mut a = Matrix::new(3);
        for (i, j, v) in [
            (0, 0, 2.),
            (0, 1, 1.),
            (1, 1, 1.),
            (1, 2, 3.),
            (2, 1, 2.),
            (2, 2, 1.),
        ] {
            a.add(i, j, v);
        }
        a.freeze();
        let (plan, mut values) = dense_plan(&a, 1, 2)?;
        let slots = plan.full.slots().1;
        values[slots[a.slot(2, 2)]] = 0.;
        let run = |workers| -> Result<_> {
            let mut state = State::new(plan.clone(), workers)?;
            let mut values = values.clone();
            let mut calls = (0, 0);
            let mut y = Vec::new();
            let mut trace = Vec::new();
            for (step, (iter, hit)) in [
                (0, false),
                (1, true),
                (2, false),
                (3, true),
                (4, false),
                (0, false),
                (1, true),
            ]
            .into_iter()
            .enumerate()
            {
                values[slots[a.slot(1, 1)]] = if step < 2 { 0. } else { -0. };
                let b = step as f64 + 1.;
                let before = calls;
                let m = state.solve(
                    System {
                        matrix: &a,
                        values: &values,
                        rhs: &[4., 3. * b, 4.],
                        workers,
                    },
                    &mut y,
                    RankPolicy::Strict,
                    &mut NewtonTiming::default(),
                    Some(Stamp {
                        k: 1.,
                        iter,
                        mode: SparseLuMode::CrossStageRefactor,
                        limited: false,
                        calls: &mut calls,
                    }),
                )?;
                assert_eq!(m.reused_factor, hit, "step {step}");
                assert_eq!(before == calls, hit);
                assert_eq!(bits(&y), bits(&[1., 2., b]));
                trace.extend(bits(&y));
            }
            Ok((trace, calls))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn dirty_gathers_count_jobs_including_a_partial_tail() {
        for size in [VALUE_JOB, PAR_MIN_VALUES] {
            let mut dirty = DirtySlots::new(4 * size + 1);
            assert_eq!(dirty.cap_lanes(20, size), 1);
            for slot in [0, 64, size - 1, size, 4 * size] {
                dirty.mark(slot);
            }
            assert_eq!(dirty.cap_lanes(20, size), 3);
            assert_eq!(dirty.cap_lanes(2, size), 2);
            assert_eq!(dirty.cap_lanes(1, size), 1);
        }
    }

    #[test]
    fn transient_iterations_defer_only_changed_blocks_until_checked() -> Result<()> {
        use crate::sparse_lu::REPIVOT_ITER;
        use RankPolicy::{InteriorNewton, NonlinearNewton, Strict};
        let hub = 3_841;
        let mut a = Matrix::new(hub + 1);
        for i in 0..hub {
            a.add(i, i, 2.);
            a.add(hub, i, -1.);
            a.add(i, hub, -1.);
        }
        a.add(hub, hub, 4096.);
        a.freeze();
        let (plan, initial) = dense_plan(&a, 1, 1)?;
        let slot = |i, j| plan.full.slots().1[a.slot(i, j)];
        let run = |workers| -> Result<_> {
            let mut state = State::new(plan.clone(), workers)?;
            let mut values = initial.clone();
            let mut trace = Vec::new();
            let mut y = Vec::new();
            let mut rhs = vec![-0.; a.dim()];
            rhs[hub] = 1.;
            let mut timing = NewtonTiming::default();
            let mut calls = (0, 0);
            for (step, (k, iter, request, expected)) in [
                (1., 0, InteriorNewton, NonlinearNewton),
                (1., 1, NonlinearNewton, InteriorNewton),
                (1., 2, NonlinearNewton, InteriorNewton),
                (1., 3, NonlinearNewton, InteriorNewton),
                (1., REPIVOT_ITER, NonlinearNewton, NonlinearNewton),
                (1., 5, Strict, Strict),
                (1., 6, NonlinearNewton, NonlinearNewton),
                (0., 0, NonlinearNewton, NonlinearNewton),
                (0., 1, InteriorNewton, NonlinearNewton),
            ]
            .into_iter()
            .enumerate()
            {
                match step {
                    1 => {
                        values[slot(63, 63)] = 4.;
                        values[slot(63, hub)] = 0.;
                    }
                    2 => {
                        values[slot(63, hub)] = -0.;
                        values[slot(hub, hub - 1)] = -0.5;
                    }
                    3 => values[slot(hub, hub)] += 0.25,
                    6 => {
                        rhs[hub] = -0.;
                        values[slot(hub, hub)] += 0.25;
                    }
                    _ => {}
                }
                let result = state.try_iteration(
                    System {
                        matrix: &a,
                        values: &values,
                        rhs: &rhs,
                        workers,
                    },
                    Stamp {
                        k,
                        iter,
                        mode: SparseLuMode::CrossStageRefactor,
                        limited: false,
                        calls: &mut calls,
                    },
                    &mut y,
                    request,
                    &mut timing,
                );
                assert!(matches!(result, Iteration::Solved(_)));
                assert_eq!(state.reduction.unwrap().1, expected);
                assert!(state.same_full_stamp(&values));
                let changed: &[usize] = match step {
                    1 => &[63],
                    2 | 4 => &[63, hub - 1],
                    _ => &[],
                };
                assert!(state
                    .dense_dirty
                    .indices(0, hub)
                    .eq(changed.iter().copied()));
                for (id, out) in state.outputs.iter().enumerate() {
                    assert_eq!(out.checked_scales, !state.deferred.contains(id));
                }
                assert_eq!(state.deferred.count(), [0, 1, 2, 2, 0, 0, 0, 0, 0][step]);
                trace.extend(bits(&y));
            }
            assert_eq!(timing.condense_fallbacks, 0);
            Ok(trace)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn nonlinear_newton_checks_deferred_bounds_without_strict_rank_rebuild() -> Result<()> {
        use RankPolicy::{InteriorNewton, NonlinearNewton, Strict};
        let mut b = CircuitBuilder::new();
        // Exercise parallel block solves, including a signed-zero RHS.
        for _ in 1..20 * FACTOR_BLOCKS {
            let node = b.private_node();
            b.resistor(node, GROUND, 1.);
        }
        let x = b.private_node();
        let a = b.node("a");
        let z = b.node("z");
        b.resistor(x, a, 1.);
        b.resistor(a, z, 1.);
        b.diode(z, GROUND, 1e-14, 0.026);
        let circuit = b.build()?;
        let run = |workers| -> Result<_> {
            let c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            let w = &mut *c.workspace.lock().unwrap();
            // Worker clones preserve the pattern and clear the numeric stamp.
            // Load the resistor conductances before building the test blocks.
            w.rc.restore_base(w.matrix.entries_mut(), false);
            let (plan, mut values) = dense_plan(&w.matrix, 1, 2)?;
            let diag = |node: Node| plan.full.slots().1[w.matrix.slot(node.0, node.0)];
            let (xx, aa) = (diag(x), diag(a));
            values[diag(z)] = 2.;
            w.condense = Some(Box::new(State::new(plan, workers)?));
            w.prepare_fused(&c.core)?;
            w.direct_csc = true;
            w.rhs.fill(-0.);
            w.rhs[z.0] = 1.;
            let mut y = Vec::new();
            let mut trace = Vec::new();
            for iter in 0..=3 {
                // Changing x defers its bounds. Eliminating it always leaves
                // a coupled diagonal inside only the strict guard band.
                values[xx] = if iter % 2 == 0 { 1. } else { 2. };
                values[aa] = values[xx].recip() + 2_f64.powi(-28);
                w.fused.as_mut().unwrap().values.copy_from_slice(&values);
                let state = w.condense.as_mut().unwrap();
                let result = state.try_iteration(
                    System {
                        matrix: &w.matrix,
                        values: &values,
                        rhs: &w.rhs,
                        workers,
                    },
                    Stamp {
                        k: 1.,
                        iter,
                        mode: SparseLuMode::CrossStageRefactor,
                        limited: false,
                        calls: &mut w.lu_calls,
                    },
                    &mut y,
                    NonlinearNewton,
                    &mut w.timing,
                );
                assert!(matches!(result, Iteration::Solved(_)));
                assert_eq!(y[0].to_bits(), (-0_f64).to_bits());
                trace.extend(bits(&y));
                if iter > 0 {
                    assert_eq!(state.reduction.unwrap().1, InteriorNewton);
                    assert_eq!(state.deferred.count(), 1);
                }
                if iter <= 1 {
                    w.certify_condensed_rank()?;
                } else {
                    let policy = if iter == 2 { Strict } else { InteriorNewton };
                    let mut chord = Vec::new();
                    w.direct_solve(1., &mut chord, policy).unwrap()?;
                    assert_eq!(bits(&chord), bits(&y));
                }
                let state = w.condense.as_mut().unwrap();
                assert_eq!(state.reduction.unwrap().1, NonlinearNewton);
                assert_eq!(state.deferred.count(), 0);
                assert!(state.cancellation_warning(y.len(), workers, Strict)?);
                assert!(!state.cancellation_warning(y.len(), workers, NonlinearNewton)?);
                assert_eq!(state.rank_verifications, 0);
            }
            assert_eq!(w.timing.condense_fallbacks, 0);
            Ok(trace)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn fast_gather_retains_strict_only_cancellation_across_dirty_refresh() -> Result<()> {
        // Eliminating row 0 leaves a resolved, coupled diagonal small
        // enough for Strict to require verification.
        let gap = 2_f64.powi(-28);
        let mut a = Matrix::new(3);
        for (i, row) in [[1., 1., 0.], [1., 1. + gap, 1.], [0., 1., 2.]]
            .iter()
            .enumerate()
        {
            for (j, &v) in row.iter().enumerate() {
                a.add(i, j, v);
            }
        }
        a.freeze();
        let (plan, mut values) = dense_plan(&a, 1, 2)?;
        let slots = plan.full.slots().1;
        let mut state = State::new(plan.clone(), 1)?;
        let fast = RankPolicy::InteriorNewton;
        for (i, diag) in [2., 3.].into_iter().enumerate() {
            values[slots[a.slot(2, 2)]] = diag;
            let refresh = state.refresh_stamp(Some(&values), i != 0, fast);
            assert_ne!(refresh, Refresh::Unchanged);
            state.reduce(&values, &[-0.; 3], Some((1., refresh)), false, 1, fast)?;
            assert!(state.has_strict_cancel && !state.has_fast_cancel);
            assert_eq!(state.cancel_scales[0], 2. + gap);
            state.reduction = Some((1_f64.to_bits(), fast));
        }
        assert!(state.cancellation_warning(3, 1, RankPolicy::Strict)?);
        values[slots[a.slot(1, 1)]] = 2.;
        let refresh = state.refresh_stamp(Some(&values), true, fast);
        assert_eq!(refresh, Refresh::Partial);
        state.reduce(&values, &[-0.; 3], Some((1., refresh)), false, 1, fast)?;
        assert!(!state.has_strict_cancel && !state.has_fast_cancel);
        Ok(())
    }

    #[test]
    fn checked_chord_rebuilds_deferred_dense_bounds() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 2.);
        a.add(0, 1, 1.);
        a.add(1, 0, -1.);
        a.add(1, 1, 4.);
        a.freeze();
        let (plan, values) = dense_plan(&a, 1, 1)?;
        let mut state = State::new(plan, 1)?;
        let mut calls = (0, 0);
        let mut timing = NewtonTiming::default();
        let mut y = Vec::new();
        for (iter, policy) in [
            RankPolicy::InteriorNewton,
            RankPolicy::InteriorNewton,
            RankPolicy::Strict,
            RankPolicy::InteriorNewton,
        ]
        .into_iter()
        .enumerate()
        {
            let stamp = (iter == 0 || iter == 3).then_some(Stamp {
                k: 1.,
                iter,
                mode: SparseLuMode::CrossStageRefactor,
                limited: false,
                calls: &mut calls,
            });
            state.solve(
                System {
                    matrix: &a,
                    values: &values,
                    rhs: &[-0.; 2],
                    workers: 1,
                },
                &mut y,
                policy,
                &mut timing,
                stamp,
            )?;
            assert_eq!(bits(&y), bits(&[-0.; 2]));
            let output = &state.outputs[0];
            assert_eq!(output.checked_scales, iter >= 2);
            assert_eq!(state.reduction.unwrap().1 == RankPolicy::Strict, iter >= 2);
            assert_eq!(
                output.data[output.scale_offset],
                if iter >= 2 { 0.5 } else { 0. }
            );
        }
        assert_eq!(calls, (1, 0));
        Ok(())
    }

    #[test]
    fn signed_zero_change_in_eliminated_slot_invalidates_reuse() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 2.);
        a.add(0, 1, 1.);
        a.add(1, 0, -1.);
        a.add(1, 1, 4.);
        a.freeze();
        let (plan, mut values) = dense_plan(&a, 1, 1)?;
        let slot = plan.full.slots().1[a.slot(0, 1)];
        for workers in [1, 20] {
            let mut state = State::new(plan.clone(), workers)?;
            let mut calls = (0, 0);
            let mut y = vec![];
            for (i, zero) in [0., 0., -0., -0.].into_iter().enumerate() {
                // The separator diagonal is 4 for either sign of E.
                values[slot] = zero;
                let before = calls;
                let m = state.solve(
                    System {
                        matrix: &a,
                        values: &values,
                        rhs: &[-0.; 2],
                        workers,
                    },
                    &mut y,
                    RankPolicy::Strict,
                    &mut NewtonTiming::default(),
                    Some(Stamp {
                        k: 1.,
                        iter: 0,
                        mode: SparseLuMode::CrossStageRefactor,
                        limited: false,
                        calls: &mut calls,
                    }),
                )?;
                assert_eq!(state.red, [4.]);
                assert_eq!(m.reused_factor, i % 2 == 1);
                assert_eq!(calls == before, m.reused_factor);
                assert_eq!(bits(&y), bits(&[-0.; 2]));
            }
        }
        Ok(())
    }

    #[test]
    fn five_by_five_condensation_and_chord_are_bit_exact() -> Result<()> {
        let hub = 5 * (4 * BLOCKS_PER_CHUNK + 1);
        let mut a = Matrix::new(hub + 1);
        let mut expected = vec![1.; a.dim()];
        for start in (0..hub).step_by(5) {
            for (i, value) in expected.iter_mut().enumerate().skip(start).take(5) {
                a.add(i, i, 8.);
                if i > start {
                    a.add(i, i - 1, -2.);
                }
                *value = (i % 5 + 1) as f64;
            }
            a.add(start, hub, -1.);
            a.add(hub, start, -1.);
        }
        a.add(hub, hub, 512.);
        a.freeze();
        let rhs = a.product(&expected);
        let (plan, values) = dense_plan(&a, 5, 1)?;
        let run = |workers| -> Result<_> {
            let mut state = State::new(plan.clone(), workers)?;
            let mut y = Vec::new();
            let mut timing = NewtonTiming::default();
            let system = |rhs| System {
                matrix: &a,
                values: &values,
                rhs,
                workers,
            };
            let stamp = Stamp {
                k: 1.,
                iter: 0,
                mode: SparseLuMode::CrossStageRefactor,
                limited: false,
                calls: &mut (0, 0),
            };
            state.solve(
                system(&rhs),
                &mut y,
                RankPolicy::Strict,
                &mut timing,
                Some(stamp),
            )?;
            assert_eq!(timing.condensed_rows, hub);
            let solution = bits(&y);
            let zero = vec![-0.; a.dim()];
            state.solve(system(&zero), &mut y, RankPolicy::Strict, &mut timing, None)?;
            Ok((solution, bits(&y)))
        };
        let serial = run(1)?;
        assert_eq!(serial, (bits(&expected), bits(&vec![-0.; a.dim()])));
        for workers in [4, 20] {
            assert_eq!(run(workers)?, serial);
        }
        Ok(())
    }

    #[test]
    fn small_private_blocks_match_full_width_on_restamp_and_chord() -> Result<()> {
        for n in 1..=5 {
            let mut block = Block {
                kind: Kind::Dense,
                interior: (0..n).collect(),
                boundary: (n..n + 3).collect(),
                branches: vec![],
                order: vec![],
                entries: vec![],
            };
            let mut values = vec![];
            let mut entries = vec![];
            for i in 0..n + 3 {
                for j in 0..n + 3 {
                    if (i < n || j < n) && (i < n && j < n || i != j + 2) {
                        entries.push((i, j, values.len()));
                        // The two-row case needs both row and column swaps.
                        values.push(if i < n.min(2) && j < n.min(2) {
                            [[-1., 2.], [3., 9.]][i][j]
                        } else if i == j {
                            5.
                        } else {
                            (i as f64 - j as f64) / 7.
                        });
                    }
                }
            }
            block.entries = Block::dense_slots(n, 3, entries);
            let mut small = Output::new(&block);
            let mut full = Output::new(&block);
            assert!(std::mem::size_of::<Output>() <= 512);
            assert_eq!(small.data.len(), n * n + 2 * n * 3 + 2 * 3 * 3);
            for (stamp, rhs) in [
                (true, [1., -3., 2., 0.5, -0.]),
                (false, [-0.; 5]),
                (true, [0., -0., -0., 0., 1.]),
            ] {
                let input = if stamp { values.as_slice() } else { &[] };
                small.dense(&block, input, &rhs, stamp.then_some(RankPolicy::Strict))?;
                full.dense_sized::<MAX_INTERIOR>(
                    &block,
                    input,
                    &rhs,
                    stamp.then_some(RankPolicy::Strict),
                )?;
                let trace = |out: &Output| {
                    let mut result = bits(&out.data);
                    result.extend(bits(&out.r));
                    for term in &out.transfer[..block.boundary.len()] {
                        result.push(term.unwrap().to_bits());
                    }
                    result.extend(bits(&out.expand(&block, &[-0.; 8])));
                    result
                };
                assert_eq!(trace(&small), trace(&full));
                if n == 1 {
                    assert_eq!(small.rook.p, [0; MAX_INTERIOR]);
                    assert_eq!(small.rook.q, [0; MAX_INTERIOR]);
                }
                values[0] = 16.;
            }
            values[0] = f64::NAN;
            assert!(small
                .dense(&block, &values, &[0.; 5], Some(RankPolicy::Strict))
                .is_err());
        }
        Ok(())
    }

    #[test]
    fn five_row_rungs_replay_only_matching_factors_and_always_solve_rhs() -> Result<()> {
        let mut a = Matrix::new(6);
        for i in 0..5 {
            a.add(i, i, 2. + i as f64);
            a.add(i, 5, -1.);
            a.add(5, i, -0.25);
        }
        a.add(5, 5, 8.);
        a.freeze();
        let (plan, mut values) = dense_plan(&a, 5, 1)?;
        let block = &plan.blocks[0];
        let mut out = Output::new(block);
        let slot = |i, j| plan.full.slots().1[a.slot(i, j)];
        for (step, (k, expected)) in [(1., 1), (2., 2), (1., 2), (1., 3), (2., 3), (1., 4)]
            .into_iter()
            .enumerate()
        {
            let k: f64 = k;
            values[slot(0, 0)] = k;
            values[slot(5, 1)] = match step {
                3 => -0.,
                5 => 0.,
                _ => -0.25,
            };
            let rhs = [step as f64, -0., 1., -1., 0.3, 0.];
            out.stamp_dense(block, &values, &rhs, k.to_bits(), RankPolicy::Strict)?;
            assert_eq!(out.factorizations, expected);
            let mut fresh = Output::new(block);
            fresh.dense(block, &values, &rhs, Some(RankPolicy::Strict))?;
            assert_eq!(bits(&out.data), bits(&fresh.data));
            assert_eq!(bits(&out.r), bits(&fresh.r));
            assert_eq!(
                out.transfer.map(|x| x.map(f64::to_bits)),
                fresh.transfer.map(|x| x.map(f64::to_bits))
            );
        }
        let mut out = Output::new(block);
        for policy in [RankPolicy::InteriorNewton, RankPolicy::Strict] {
            out.stamp_dense(block, &values, &[0.; 6], 1_f64.to_bits(), policy)?;
        }
        assert_eq!(out.factorizations, 2);
        assert!(out.checked_scales);
        values[slot(0, 0)] = 0.;
        assert!(out
            .stamp_dense(
                block,
                &values,
                &[0.; 6],
                1_f64.to_bits(),
                RankPolicy::Strict
            )
            .is_err());
        assert!(out.five.as_ref().unwrap().key.is_empty());
        Ok(())
    }

    #[test]
    fn dense_restamp_reuses_only_identical_checked_inputs_bitwise() -> Result<()> {
        use RankPolicy::{InteriorNewton, Strict};
        // Reuse is decided once by the stamp tracker, before dispatch.
        let mut a = Matrix::new(4);
        for (i, j, value) in [
            (0, 0, -1.),
            (0, 1, 2.),
            (1, 0, 3.),
            (1, 1, 9.),
            (0, 2, 1.),
            (1, 3, 4.),
            (2, 1, 3.),
            (3, 0, -1.),
            (2, 2, 8.),
            (3, 3, 8.),
        ] {
            a.add(i, j, value);
        }
        a.freeze();
        let (plan, mut values) = dense_plan(&a, 2, 2)?;
        let slot = |i, j| plan.full.slots().1[a.slot(i, j)];
        let block = &plan.blocks[0];
        values[slot(0, 2)] = 0.;
        let mut state = State::new(plan.clone(), 1)?;
        for (step, (policy, factors)) in [
            (InteriorNewton, 1),
            (InteriorNewton, 1),
            (Strict, 2), // Same values, but the bounds are missing.
            (InteriorNewton, 2),
            (Strict, 3),
            (Strict, 4),
            (Strict, 5),
            (Strict, 5),
        ]
        .into_iter()
        .enumerate()
        {
            match step {
                4 => values[slot(0, 2)] = -0.,
                5 => values[slot(3, 0)] = 0.25,
                6 => values[slot(1, 1)] = 9_f64.next_up(),
                _ => {}
            }
            let rhs = if step == 7 {
                [-0.; 4]
            } else {
                [step as f64, -0.5, 0., 0.]
            };
            let refresh = state.refresh_stamp(Some(&values), step != 0, policy);
            state.reduce(&values, &rhs, Some((1., refresh)), false, 1, policy)?;
            state.reduction = Some((1_f64.to_bits(), policy));
            let out = &state.outputs[0];
            assert_eq!(out.factorizations, factors);
            assert_eq!(out.checked_scales, step >= 2);
            let mut fresh = Output::new(block);
            fresh.dense(
                block,
                &values,
                &rhs,
                Some(if step >= 2 { Strict } else { policy }),
            )?;
            assert_eq!(bits(&out.data), bits(&fresh.data));
            assert_eq!(bits(&out.r), bits(&fresh.r));
            assert_eq!(
                out.transfer.map(|t| t.map(f64::to_bits)),
                fresh.transfer.map(|t| t.map(f64::to_bits))
            );
        }
        let mut singular = values.clone();
        for i in 0..2 {
            for j in 0..2 {
                singular[slot(i, j)] = 0.;
            }
        }
        let out = &mut state.outputs[0];
        for _ in 0..2 {
            assert!(out
                .dense(block, &singular, &[-0.; 4], Some(Strict))
                .is_err());
        }
        out.dense(block, &values, &[-0.; 4], Some(Strict))?;
        assert_eq!(out.factorizations, 8);
        Ok(())
    }

    #[test]
    fn dense_missing_entries_chord_and_signed_zero() -> Result<()> {
        let block = Block {
            kind: Kind::Dense,
            interior: vec![0, 1],
            boundary: vec![2, 3],
            branches: vec![],
            order: vec![],
            entries: Block::dense_slots(
                2,
                2,
                [
                    (0, 0, 0),
                    (0, 2, 4),
                    (1, 1, 2),
                    (1, 2, 5),
                    (1, 3, 6),
                    (2, 1, 3),
                    (3, 0, 1),
                ],
            ),
        };
        let values = [2., -1., 4., 3., 2., 4., 8.];
        let mut out = Output::new(&block);
        out.dense(&block, &values, &[6., 8., 0., 0.], Some(RankPolicy::Strict))?;
        assert_eq!(out.data[..2], [3., 6.]);
        assert_eq!(out.data[2..4], [-1., 0.]);
        assert_eq!(out.transfer[..2], [Some(-6.), Some(3.)]);
        let x = out.expand(&block, &[0., 0., 1., 2.]);
        assert_eq!(x[..2], [2., -3.]);
        // A chord reads no CSC entries. Refresh only F on the next stamp
        // and confirm its replacement is used on the following RHS.
        out.dense(&block, &[], &[4., 12., 0., 0.], None)?;
        assert_eq!(out.transfer[..2], [Some(-9.), Some(2.)]);
        let mut changed = values;
        changed[3] = -2.;
        out.dense(
            &block,
            &changed,
            &[4., 12., 0., 0.],
            Some(RankPolicy::Strict),
        )?;
        out.dense(&block, &[], &[6., 8., 0., 0.], None)?;
        assert_eq!(out.transfer[..2], [Some(4.), Some(3.)]);
        out.dense(&block, &[], &[-0.; 4], None)?;
        let x = out.expand(&block, &[-0.; 4]);
        assert_eq!(bits(&x[..2]), bits(&[-0.; 2]));
        for term in &out.transfer[..2] {
            assert_eq!((-0. + term.unwrap()).to_bits(), (-0_f64).to_bits());
        }
        Ok(())
    }

    pub(in crate::circuit) fn enrollment(mut b: CircuitBuilder, count: usize) -> Result<()> {
        let input = b.node("in");
        b.voltage(input, GROUND, Source::Dc(1.));
        let add = |b: &mut CircuitBuilder, p| -> Result<Node> {
            let first = Node(b.init.len());
            b.add_osdi_instance("series", &[], &[], &[], &[p, GROUND], 25.)?;
            assert_eq!(b.init.len(), first.0 + count);
            Ok(first)
        };
        let first = add(&mut b, input)?;
        let ic = add(&mut b, input)?;
        b.spice_ic(ic, 0.01);
        let shared = add(&mut b, input)?;
        add(&mut b, shared)?;
        let outside = b.node("outside");
        let row = add(&mut b, input)?;
        let col = add(&mut b, input)?;
        b.vccs(row, GROUND, outside, GROUND, 1.);
        b.vccs(outside, GROUND, col, GROUND, 1.);
        let c = b.build()?;
        let w = c.workspace.lock().unwrap();
        let a = &w.matrix;
        let full = NewtonPlan::analyze(a)?;
        let blocks = Plan::blocks(&c, a, &full);
        assert_eq!(
            blocks.iter().any(|b| b.interior.contains(&first.0)),
            count == 7
        );
        for node in [ic, shared, row, col] {
            let block = blocks
                .iter()
                .find(|b| b.interior.contains(&(node.0 + 1)))
                .unwrap();
            assert_eq!(block.interior.len(), count - 1);
            assert!(block.boundary.contains(&node.0));
        }
        Ok(())
    }

    pub(in crate::circuit) fn devices(
        mut b: CircuitBuilder,
        count: usize,
        mesh: usize,
    ) -> Result<()> {
        let input = b.node("in");
        b.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 0.01)]));
        for _ in 0..count {
            let pad = b.private_node();
            b.add_osdi_instance("series", &[], &[], &[], &[input, pad], 25.)?;
            b.resistor(pad, GROUND, 1024.);
            b.capacitor(pad, GROUND, 1e-12);
        }
        if mesh > 0 {
            chains(&mut b, input, mesh);
        }
        let c = b.build()?;
        for tral in [
            None,
            Some(Default::default()),
            Some(crate::TralConfig {
                certify: true,
                ..Default::default()
            }),
        ] {
            let run = |condense, osdi_workers| -> Result<_> {
                let config = Config {
                    condense,
                    tral,
                    osdi_workers,
                    backend: Backend::Sparse,
                    method: Method::BackwardEuler,
                    initial_step: 5e-12,
                    max_step: 5e-12,
                    adaptive: false,
                    ..Default::default()
                };
                let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
                assert_eq!(sim.circuit.tral.is_some(), tral.is_some());
                sim.step(20e-12)?;
                let mut trace = sim.x.to_vec();
                let mark = sim.snapshot()?;
                for _ in 0..2 {
                    sim.step(20e-12)?;
                    trace.extend_from_slice(&sim.x);
                }
                let timing = sim.circuit.newton_timing();
                let eliminated = if condense { mesh + 2 * count } else { 0 };
                assert_eq!(timing.condensed_rows, eliminated);
                assert_eq!(timing.condense_fallbacks, 0);
                {
                    let w = sim.circuit.workspace.lock().unwrap();
                    assert_eq!(w.condense_active(), eliminated > 0);
                    if let Some(state) = &w.condense {
                        let plan = &state.plan;
                        assert_eq!(plan.matrix.dim(), sim.x.len() - eliminated);
                        assert_eq!(
                            plan.blocks.iter().filter(|b| b.kind == Kind::Dense).count(),
                            count
                        );
                        assert!(plan
                            .blocks
                            .windows(2)
                            .all(|p| p[0].interior[0] < p[1].interior[0]));
                        assert!(timing.chord_solves > 0);
                    }
                }
                if condense && osdi_workers == 1 {
                    let hash = sim.trajectory_hash;
                    sim.restore(&mark)?;
                    for expected in trace[sim.x.len()..].chunks(sim.x.len()) {
                        sim.step(20e-12)?;
                        assert_eq!(bits(&sim.x), bits(expected));
                    }
                    assert_eq!(hash, sim.trajectory_hash);
                }
                Ok(trace)
            };
            let reference = run(false, 1)?;
            let first = run(true, 1)?;
            if tral.is_some() && mesh == 0 {
                assert_eq!(bits(&run(false, 20)?), bits(&reference));
            }
            for (&x, &y) in first.iter().zip(&reference) {
                assert!((x - y).abs() <= 1e-9 * y.abs(), "{x:e} vs {y:e}");
            }

            for workers in [2, 7, 20] {
                assert_eq!(bits(&first), bits(&run(true, workers)?));
            }
        }
        Ok(())
    }

    pub(in crate::circuit) fn compare(b: CircuitBuilder, osdi: bool, uic: bool) -> Result<()> {
        let c = network(b, 600, osdi, uic)?;
        let probe = c.node("probe").unwrap();
        let run = |condense, osdi_workers| -> Result<_> {
            let config = Config {
                condense,
                osdi_workers,
                uic,
                backend: Backend::Sparse,
                method: Method::BackwardEuler,
                initial_step: 5e-12,
                max_step: 5e-12,
                adaptive: false,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            if uic {
                assert_eq!(sim.voltage(probe), 0.01);
            }
            let mut trace = Vec::new();
            for _ in 0..3 {
                sim.step(20e-12)?;
                trace.extend_from_slice(&sim.x);
            }
            assert!(sim.voltage(probe) > 0.);
            let timing = sim.circuit.newton_timing();
            if condense {
                let eliminated = if uic { 599 } else { 600 };
                assert_eq!(timing.condensed_rows, eliminated);
                assert_eq!(timing.condense_fallbacks, 0);
                let plan = c.core.plans.condense_plan.get().unwrap().as_ref().unwrap();
                assert_eq!(plan.matrix.dim(), sim.x.len() - eliminated);
                assert_eq!(plan.kept.contains(&probe.0), uic);
                if osdi {
                    assert!(timing.chord_solves > 0);
                }
            }
            Ok(trace)
        };
        let reference = run(false, 1)?;
        let first = run(true, 1)?;
        for (&x, &y) in first.iter().zip(&reference) {
            assert!((x - y).abs() <= 1e-9 * y.abs(), "{x:e} vs {y:e}");
        }
        for workers in [2, 7, 20] {
            assert_eq!(bits(&first), bits(&run(true, workers)?));
        }
        Ok(())
    }

    #[test]
    fn diode_chains_and_interior_probe() -> Result<()> {
        compare(CircuitBuilder::new(), false, false)
    }

    #[test]
    fn uic_excludes_initial_condition() -> Result<()> {
        compare(CircuitBuilder::new(), false, true)
    }

    #[test]
    fn cutoff_and_dc() -> Result<()> {
        for count in [511, 512] {
            let mut c = network(CircuitBuilder::new(), count, false, false)?;
            let backend = Backend::Sparse;
            let dc = c.dc(1e-10, &backend)?;
            let reference = c.stage(2e-10, &dc, 1e10, &[], &backend)?.0;
            assert!(c.core.plans.condense_plan.get().is_none());
            c.condense = true;
            assert_eq!(bits(&dc), bits(&c.dc(1e-10, &backend)?));
            assert!(c.core.plans.condense_plan.get().is_none());
            let x = c.stage(2e-10, &dc, 1e10, &[], &backend)?.0;
            assert_eq!(
                c.core.plans.condense_plan.get().unwrap().is_some(),
                count == 512
            );
            if count == 511 {
                assert_eq!(bits(&reference), bits(&x));
            } else {
                assert_eq!(c.newton_timing().condensed_rows, count);
            }
        }
        Ok(())
    }

    #[test]
    fn condensed_restamp_reuses_only_a_matching_unlimited_factor() -> Result<()> {
        let c = network(CircuitBuilder::new(), 640, false, false)?;
        let run = |workers, mode| -> Result<_> {
            let mut c = c.worker_clone()?;
            c.condense = true;
            c.set_osdi_workers(workers);
            let guess = c.initial();
            c.stage(0., &guess, 1e10, &[], &Backend::Sparse)?;
            c.reset_replay_caches();
            let mut w = c.workspace.lock().unwrap();
            let mut trace = Vec::new();
            for (step, (iter, k, limited, hit)) in [
                (0, 1e10, false, false),
                (0, 1e10, false, true),
                (1, 1e10, true, false),
                (4, 1e10, false, false),
                (0, 2e10, false, false),
                (1, 2e10, false, true),
            ]
            .into_iter()
            .enumerate()
            {
                let eq = Equation::Transient(k, &[]);
                w.direct_csc = true;
                w.stamp_newton(&c, step as f64 * 1e-11, &guess, eq, None, true);
                assert!(!w.direct_factor_current(k));
                w.limited = limited;
                let before = w.lu_calls;
                let (y, m) =
                    w.solve_iteration(eq, &Backend::Sparse, iter, true, mode, &mut None)?;
                let expected = hit && mode == SparseLuMode::CrossStageRefactor;
                assert_eq!(m.reused_factor, expected, "step {step}");
                assert_eq!(w.lu_calls == before, expected);
                assert_eq!(w.timing.condensed_rows, 640);
                assert_eq!(w.timing.condense_fallbacks, 0);
                trace.push(bits(&y));
            }
            assert_ne!(trace[0], trace[1]);
            Ok(trace)
        };
        let reference = run(1, SparseLuMode::FullFactorPerStage)?;
        for workers in [1, 20] {
            assert_eq!(reference, run(workers, SparseLuMode::CrossStageRefactor)?);
        }
        Ok(())
    }

    #[test]
    fn certified_condensed_chord_solves_the_defect_once() -> Result<()> {
        let c = network(CircuitBuilder::with_mock_resistor()?, 640, true, false)?;
        let run = |osdi_workers, sparse_lu_mode| -> Result<_> {
            let h = 2f64.powi(-38);
            let config = Config {
                condense: true,
                tral: Some(crate::TralConfig {
                    certify: true,
                    ..Default::default()
                }),
                osdi_workers,
                sparse_lu_mode,
                backend: Backend::Sparse,
                method: Method::BackwardEuler,
                initial_step: h,
                max_step: h,
                adaptive: false,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            let mut trace = Vec::new();
            for _ in 0..6 {
                sim.step(8. * h)?;
                trace.extend(bits(&sim.x));
                trace.extend(bits(sim.accepted_charge()));
                trace.push(sim.trajectory_hash);
            }
            let stats = sim.tral_stats();
            assert!(stats.certify_evals > 0 && stats.latent_hits > 0);
            assert_eq!(stats.defect_wakes, 0);
            let w = sim.circuit.workspace.lock().unwrap();
            assert_eq!(w.timing.condensed_rows, 640);
            assert_eq!(w.timing.condense_fallbacks, 0);
            assert!(w.timing.chord_solves > 0);
            assert_eq!(
                w.condense.as_ref().unwrap().rhs_solves,
                w.timing.chord_solves
            );
            Ok((trace, w.lu_calls))
        };
        let (reference, full) = run(1, SparseLuMode::FullFactorPerStage)?;
        for workers in [1, 20] {
            let (trace, calls) = run(workers, SparseLuMode::CrossStageRefactor)?;
            assert_eq!(reference, trace);
            assert!(calls.0 + calls.1 < full.0 + full.1);
        }
        Ok(())
    }

    #[test]
    fn condensed_chord_requires_same_coefficient_and_full_stamp() -> Result<()> {
        let mut c = network(CircuitBuilder::new(), 512, false, false)?;
        c.condense = true;
        let k = 1e10;
        c.stage(1e-10, &c.initial(), k, &[], &Backend::Sparse)?;
        let mut w = c.workspace.lock().unwrap();
        assert!(w.condense_active());
        assert!(w.direct_factor_current(k));
        assert!(!w.direct_factor_current(k.next_up()));
        let values = &mut w.fused.as_mut().unwrap().values;
        values[0] = values[0].next_up();
        assert!(!w.direct_factor_current(k));
        Ok(())
    }

    #[test]
    fn declined_chord_retains_numeric_lu_for_the_next_stamp() -> Result<()> {
        let mut c = network(CircuitBuilder::new(), 512, false, false)?;
        c.condense = true;
        let k = 1e10;
        c.stage(1e-10, &c.initial(), k, &[], &Backend::Sparse)?;
        let mut w = c.workspace.lock().unwrap();
        assert!(w.direct_factor_current(k));
        w.direct_csc = true;
        w.rhs.fill(f64::NAN);
        let mut delta = Vec::new();
        assert!(w
            .direct_solve(k, &mut delta, RankPolicy::InteriorNewton)
            .unwrap()
            .is_err());
        assert!(!w.direct_factor_current(k));
        let state = w.condense.as_mut().unwrap();
        assert!(state.matches_chord(k));
        assert!(state.reduction.is_none());
        Ok(())
    }

    #[test]
    fn zero_total_falls_back_until_next_newton() -> Result<()> {
        let mut c = network(CircuitBuilder::new(), 512, false, false)?;
        c.condense = true;
        let backend = Backend::Sparse;
        let guess = c.initial();
        c.stage(1e-10, &guess, 1e10, &[], &backend)?;
        let mut w = c.workspace.lock().unwrap();
        let mut bad = Plan::build(&c, &w.matrix, MIN_ELIMINATED).unwrap();
        Arc::get_mut(&mut bad).unwrap().blocks[0].branches.clear();
        w.condense = Some(Box::new(State::new(bad, w.workers)?));
        for i in 0..9 {
            let k = if i < 2 { 1e10 } else { 2e10 };
            let eq = Equation::Transient(k, &[]);
            w.direct_csc = true;
            w.stamp_newton(&c, 1e-10, &guess, eq, None, true);
            assert!(!w.direct_factor_current(k) || i == 8);
            let before = w.lu_calls;
            let (_, m) = w.solve_iteration(
                eq,
                &backend,
                i,
                true,
                SparseLuMode::CrossStageRefactor,
                &mut None,
            )?;
            // First full solve, changed coefficient, forced pivot search.
            assert_eq!(m.reused_factor, !matches!(i, 0 | 2 | 4));
            assert_eq!(w.lu_calls == before, m.reused_factor);
            if i == 2 {
                assert_eq!(w.lu_calls.0, before.0);
            }
            assert_eq!(w.timing.condense_fallbacks, (i + 1).min(8) as u64);
            assert_eq!(w.condense_active(), i < 7);
            assert!(!w.condense.as_ref().unwrap().valid);
        }
        w.prepare_condense(&c, true);
        assert!(w.condense_active());
        Ok(())
    }

    #[test]
    fn gear_retry_restores_reduced_factors() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let x = b.node("x");
        b.vccs(x, GROUND, x, GROUND, -1.5);
        b.capacitor(x, GROUND, 1.);
        let input = b.node("in");
        b.diode(input, GROUND, 1e-14, 0.026);
        b.voltage(
            input,
            GROUND,
            Source::Pwl(vec![(0., 0.), (2., 0.), (3., 0.003)]),
        );
        chains(&mut b, input, 600);
        let config = Config {
            condense: true,
            method: Method::Gear2,
            backend: Backend::Sparse,
            initial_step: 1.,
            max_step: 1.,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        sim.step(1.)?;
        assert_eq!(sim.time, 1.);
        let mark = sim.snapshot()?;
        let replay = |sim: &mut Simulator| -> Result<_> {
            let mut hashes = vec![];
            let mut previous_h = 1.;
            let mut last_k = None;
            while sim.time < 2.1 {
                let step = sim.step(2.1)?.0;
                let h = step.end - step.start;
                last_k = Some(if step.method == Method::BackwardEuler {
                    1. / h
                } else {
                    crate::integrate::gear_coefficients(h, previous_h).0
                });
                previous_h = h;
                if step.start == 1. {
                    // The singular Gear stage fails first at the predictor,
                    // then again at the accepted bias before the cutback.
                    assert_eq!(sim.stats.rejection_reasons.newton, 2);
                    assert_eq!(step.end, 1.25);
                }
                hashes.push(sim.trajectory_hash);
            }
            assert_eq!(sim.stats.rejection_reasons.newton, 2);
            assert!(sim
                .circuit
                .workspace
                .lock()
                .unwrap()
                .direct_factor_current(last_k.unwrap()));
            Ok(hashes)
        };
        let first = replay(&mut sim)?;
        sim.restore(&mark)?;
        {
            let w = sim.circuit.workspace.lock().unwrap();
            assert!(!w.condense.as_ref().unwrap().valid);
        }
        assert_eq!(first, replay(&mut sim)?);
        Ok(())
    }

    #[test]
    fn phase_b_cutoffs() {
        for workers in [1, 2, 7, 20] {
            for threshold in [PAR_MIN_BLOCK_CHUNKS, PAR_MIN_VALUES, PAR_MIN_ROWS] {
                assert_eq!(phase_workers(threshold - 1, threshold, workers), 1);
                assert_eq!(phase_workers(threshold, threshold, workers), workers);
            }
        }
    }

    #[test]
    fn pre_step_checkpoint_tracks_config() -> Result<()> {
        let c = network(CircuitBuilder::new(), 2, false, false)?;
        let mut sim = Simulator::new(c, Config::default(), vec![], true)?;
        let default = sim.checkpoint(&[])?;
        sim.config.condense = true;
        let on = sim.checkpoint(&[])?;
        assert_ne!(default.static_params_hash(), on.static_params_hash());
        let tagged = |tag, value| {
            let mut hash = crate::fingerprint::Digest(default.static_params_hash());
            hash.words(&[u64::from_le_bytes(tag), value]);
            hash.0
        };
        assert_eq!(on.static_params_hash(), tagged(*b"CONDENSE", 1));
        for (tag, value) in [(*b"STEPGRID", 8), (*b"CHORDDEP", 2), (*b"TRALCERT", 1)] {
            assert_ne!(on.static_params_hash(), tagged(tag, value));
        }
        assert!(sim.resume(&default).is_err());
        sim.config.condense = false;
        assert!(sim.resume(&on).is_err());
        sim.resume(&default)?;
        Ok(())
    }

    #[test]
    fn eight_node_ladder_exact_rational_and_signed_zero() -> Result<()> {
        let mut block = Block {
            kind: Kind::Mesh,
            interior: (0..8).collect(),
            boundary: vec![8, 9],
            branches: vec![],
            order: vec![],
            entries: vec![],
        };
        let mut prev = Node(8);
        for i in 0..8 {
            block.branch(prev, Node(i)).g = 1.;
            block.branch(Node(i), GROUND).c = 1.;
            prev = Node(i);
        }
        block.branch(prev, Node(9)).g = 1.;
        block.order();
        let mut out = Output::new(&block);
        out.eliminate(&block, 1.)?;
        // D has diagonal 3 and two -1 bands. Integer continuants give
        // the exact endpoint cofactors det(D_7) and 1 over det(D_8).
        let (mut prev, mut det) = (1u64, 3u64);
        for _ in 2..=8 {
            (prev, det) = (det, 3 * det - prev);
        }
        let off = 1. / det as f64;
        let diag = prev as f64 / det as f64;
        assert!(out.data[1].to_bits().abs_diff(off.to_bits()) <= 8);
        assert_eq!(out.data[1].to_bits(), out.data[2].to_bits());
        for i in [0, 3] {
            assert!(out.data[i].to_bits().abs_diff(diag.to_bits()) <= 8);
        }
        for k in 0..8 {
            let weights = (0..10)
                .map(|j| out.weight(k, j, &block))
                .filter(|&w| w != 0.)
                .collect::<Vec<_>>();
            assert_eq!(weights.len(), 2);
            assert!(weights.iter().all(|&w| w > 0. && w <= 1.));
        }
        // Make the first link purely capacitive and use k=0. The
        // nonincident RHS stays negative zero even with a positive RHS
        // on the other side of the open link.
        let e = block.branch(Node(0), Node(1));
        e.g = 0.;
        e.c = 1.;
        out.eliminate(&block, 0.)?;
        let mut rhs = [-0.; 10];
        rhs[0] = 1.;
        out.move_rhs(&block, &rhs);
        assert_eq!(out.r[1].to_bits(), (-0f64).to_bits());
        Ok(())
    }

    #[test]
    fn rc_wheel_schur_matches_exact_modes_and_open_spokes_fail() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let ports = [(); 4].map(|_| b.private_node());
        let rim = [(); 4].map(|_| b.private_node());
        let hub = b.private_node();
        b.diode(ports[0], GROUND, 1e-14, 0.026);
        for i in 0..4 {
            b.current(GROUND, ports[i], Source::Dc(0.));
            b.resistor(ports[i], rim[i], 1.);
            b.resistor(rim[i], GROUND, 1.);
            b.resistor(rim[i], rim[(i + 1) % 4], 1.);
            b.capacitor(rim[i], hub, 1.);
        }
        let c = b.build()?;
        let w = c.workspace.lock().unwrap();
        let a = &w.matrix;
        c.core
            .plans
            .newton_plan
            .get_or_init(|| NewtonPlan::analyze(a));
        let plan = Plan::build(&c, a, 1).unwrap();
        assert_eq!(plan.kept, ports.map(|p| p.0));
        assert_eq!(plan.blocks.len(), 1);
        let block = &plan.blocks[0];
        assert_eq!(block.interior.len(), 5);
        assert!(block.interior.contains(&hub.0));
        assert_eq!(block.boundary, plan.kept);

        // Eliminating the capacitive hub leaves the rim's constant mode
        // unchanged. The two dipoles and the alternating mode gain k.
        // Each port has unit coupling, so the Schur update is the inverse
        // of this circulant rim matrix.
        let mut out = Output::new(block);
        for k in [1., 2., 1.] {
            out.eliminate(block, k)?;
            let dipole = 1. / (4. + k);
            let alternating = 1. / (6. + k);
            for i in 0..ports.len() {
                for j in 0..ports.len() {
                    let expected = match i.abs_diff(j) {
                        0 => 0.5 + 2. * dipole + alternating,
                        2 => 0.5 - 2. * dipole + alternating,
                        _ => 0.5 - alternating,
                    } / 4.;
                    let value = out.data[i * ports.len() + j];
                    assert!((value - expected).abs() < 4. * f64::EPSILON);
                    assert_eq!(value.to_bits(), out.data[j * ports.len() + i].to_bits());
                }
            }
        }
        assert!(out.eliminate(block, 0.).is_err());
        Ok(())
    }

    #[test]
    fn rc_runs_stop_at_a_junction_and_replay_negative_zero() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let junction = b.private_node();
        // The first seed is one hop from the fork. Absorbing it would
        // couple all three arms in a single dense Schur update.
        for length in [1, 3_200, 3_200] {
            let mut prev = junction;
            for _ in 0..length {
                let node = b.private_node();
                b.resistor(prev, node, 1.);
                b.capacitor(node, GROUND, 1.);
                prev = node;
            }
            let end = b.private_node();
            b.resistor(prev, end, 1.);
            b.resistor(end, GROUND, 1.);
            b.spice_ic(end, 0.);
        }
        // Include a nonlinear row to allocate the Newton workspace.
        let d = b.private_node();
        b.diode(d, GROUND, 1e-14, 0.026);
        b.resistor(d, GROUND, 1.);
        let c = b.build()?;
        let w = c.workspace.lock().unwrap();
        let a = &w.matrix;
        c.core
            .plans
            .newton_plan
            .get_or_init(|| NewtonPlan::analyze(a));
        let plan = Plan::build(&c, a, MIN_ELIMINATED).unwrap();
        assert!(plan.kept.contains(&junction.0));
        assert!(plan.blocks.iter().all(|block| {
            block.kind == Kind::Mesh
                && block.boundary.len() == 2
                && block.interior.len() <= MAX_INTERIOR
        }));
        // The retained tree has two directed entries per edge, plus
        // diagonals for every row including the isolated diode.
        assert_eq!(plan.matrix.nnz(), 3 * plan.kept.len() - 4);
        assert!(plan.second.is_some());
        assert!(plan.repeat_mesh.iter().filter(|&&repeat| repeat).count() > BLOCKS_PER_CHUNK);

        let slots = plan.full.slots().1;
        let assemble = |k: f64| {
            let mut values = vec![0.; a.nnz()];
            for i in 0..a.dim() {
                for s in a.row_slots(i) {
                    let j = a.column_at(s);
                    values[slots[s]] = c.core.g.get(i, j) + k * c.core.q.lin.get(i, j);
                }
            }
            values
        };
        let values = assemble(1.);
        let restamp = assemble(2.);
        let rhs = vec![-0.; a.dim()];
        for workers in [1, 20] {
            let mut state = State::new(plan.clone(), workers)?;
            let mut y = Vec::new();
            let mut timing = NewtonTiming::default();
            let stamp = Stamp {
                k: 1.,
                iter: 0,
                mode: SparseLuMode::CrossStageRefactor,
                limited: false,
                calls: &mut (0, 0),
            };
            for trial in [Some(stamp), None] {
                let system = System {
                    matrix: a,
                    values: &values,
                    rhs: &rhs,
                    workers,
                };
                state.solve(system, &mut y, RankPolicy::Strict, &mut timing, trial)?;
                assert_eq!(bits(&y), bits(&rhs));
                assert!(state.second.as_ref().unwrap().active());
                assert_eq!(timing.condense_fallbacks, 0);
            }
            // Compare the copied factors to local elimination even for
            // blocks with a nonzero, position-dependent right hand side.
            let rhs: Vec<_> = (0..a.dim()).map(|i| i as f64 + 1.).collect();
            state.reduce(
                &restamp,
                &rhs,
                Some((2., Refresh::Full)),
                false,
                workers,
                RankPolicy::Strict,
            )?;
            for (out, block) in state.outputs.iter().zip(&plan.blocks) {
                let mut fresh = Output::new(block);
                fresh.eliminate(block, 2.)?;
                fresh.move_rhs(block, &rhs);
                assert_eq!(out.incident, fresh.incident);
                assert_eq!(bits(&out.data), bits(&fresh.data));
                assert_eq!(bits(&out.total), bits(&fresh.total));
                assert_eq!(bits(&out.r), bits(&fresh.r));
                assert_eq!(out.transfer, fresh.transfer);
            }
        }
        Ok(())
    }

    #[test]
    fn partitioned_rc_grid_restamps_and_chords_are_zero_ulp() -> Result<()> {
        // No pendant chains. Every interior grid junction has degree four
        // and the whole grid is a single connected passive component.
        const COLS: usize = 49;
        let mut b = CircuitBuilder::new();
        let grid: Vec<_> = (0..48 * COLS).map(|_| b.private_node()).collect();
        for (i, &v) in grid.iter().enumerate() {
            b.capacitor(v, GROUND, 1.);
            if i % COLS != 0 {
                b.resistor(v, grid[i - 1], 1.);
            }
            if i >= COLS {
                b.resistor(v, grid[i - COLS], 2.);
                b.capacitor(v, grid[i - COLS], 0.25);
            }
        }
        let d = b.private_node();
        b.diode(d, GROUND, 1e-14, 0.026);
        b.resistor(d, GROUND, 1.);
        let c = b.build()?;
        let mut history = c.initial();
        for (i, &node) in grid.iter().enumerate() {
            history[node.0] = 1. + (i % 17) as f64 / 16.;
        }
        let run = |condense, workers| -> Result<_> {
            let mut c = c.worker_clone()?;
            c.condense = condense;
            c.set_osdi_workers(workers);
            let mut trace = Vec::new();
            let mut chords = Vec::new();
            for k in [1., 2., 1.] {
                let (x, _) = c.stage(1., &c.initial(), k, &history, &Backend::Sparse)?;
                let mut w = c.workspace.lock().unwrap();
                if !condense {
                    assert!(w.condense.is_none());
                    assert_eq!(w.timing.condensed_rows, 0);
                } else {
                    let plan = &w.condense.as_ref().unwrap().plan;
                    assert!(plan.blocks.len().div_ceil(BLOCKS_PER_CHUNK) >= PAR_MIN_BLOCK_CHUNKS);
                    assert!(plan.blocks.iter().any(|b| b.boundary.len() > 2));
                    assert!(plan.blocks.iter().all(|b| {
                        b.interior.len() <= MAX_INTERIOR
                            && b.boundary.len() <= MAX_BOUNDARY
                            && b.boundary
                                .iter()
                                .all(|i| plan.kept.binary_search(i).is_ok())
                    }));
                    assert!(w.timing.condensed_rows > grid.len() / 2);
                    assert!(w.direct_factor_current(k));
                    assert!(!w.direct_factor_current(k.next_up()));
                    let calls = w.lu_calls;
                    w.direct_csc = true;
                    w.rhs.fill(-0.);
                    let mut y = Vec::new();
                    w.direct_solve(k, &mut y, RankPolicy::Strict).unwrap()?;
                    assert_eq!(bits(&y), bits(&w.rhs));
                    w.rhs.copy_from_slice(&history);
                    w.direct_solve(k, &mut y, RankPolicy::Strict).unwrap()?;
                    // Newton may have added a residual correction to x.
                    // Compare each path bitwise across worker counts below.
                    for (&v, &target) in y.iter().zip(&x) {
                        assert!((v - target).abs() < 1e-12);
                    }
                    chords.extend(bits(&y));
                    assert_eq!(w.lu_calls, calls);
                    assert_eq!(w.timing.condense_fallbacks, 0);
                }
                trace.extend(x);
            }
            if condense {
                // Opening all shunts leaves an unreferenced grid. A zero
                // RHS must not conceal its singular common mode.
                let err = c
                    .stage(1., &c.initial(), 0., &[], &Backend::Sparse)
                    .unwrap_err();
                assert!(err.to_string().contains("singular"), "{err}");
                let mut w = c.workspace.lock().unwrap();
                assert!(!w.direct_factor_current(1.));
                assert!(!w.direct_factor_current(0.));
            }
            Ok((trace, chords))
        };
        let (reference, _) = run(false, 1)?;
        assert!(c.core.plans.condense_plan.get().is_none());
        let (serial, chords) = run(true, 1)?;
        for (&v, &target) in serial.iter().zip(&reference) {
            assert!((v - target).abs() < 1e-12, "{v} vs {target}");
        }
        let (parallel, parallel_chords) = run(true, 20)?;
        assert_eq!(bits(&serial), bits(&parallel));
        assert_eq!(chords, parallel_chords);
        assert_eq!(bits(&reference), bits(&run(false, 20)?.0));
        Ok(())
    }

    #[test]
    fn parallel_elements_and_dense_schur() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let l = b.node("l");
        let r = b.node("r");
        b.diode(l, GROUND, 1e-14, 0.026);
        b.current(r, GROUND, Source::Dc(0.));
        b.resistor(l, GROUND, 2.);
        b.resistor(r, GROUND, 4.);
        for i in 0..3 {
            let a = b.private_node();
            let z = b.private_node();
            b.resistor(l, a, 1.);
            b.resistor(a, z, 2.);
            b.resistor(z, a, 4.);
            b.capacitor(z, a, 0.25);
            b.capacitor(a, z, 0.125);
            b.capacitor(a, GROUND, 1. + i as f64);
            b.resistor(z, r, 1.);
        }
        let c = b.build()?;
        let w = c.workspace.lock().unwrap();
        let a = &w.matrix;
        c.core
            .plans
            .newton_plan
            .get_or_init(|| NewtonPlan::analyze(a));
        let plan = Plan::build(&c, a, 1).unwrap();
        assert_eq!(plan.kept, [l.0, r.0]);
        for b in &plan.blocks {
            let link = b.branches.iter().find(|e| (e.a, e.b) == (0, 1)).unwrap();
            assert_eq!((link.g, link.c), (0.75, 0.375));
        }
        let n = a.dim();
        assert!(n <= 20);
        let mut dense = vec![vec![0.; n + 1]; n];
        let mut values = vec![0.; a.nnz()];
        let rhs: Vec<_> = (0..n).map(|i| i as f64 - 3.).collect();
        for i in 0..n {
            dense[i][n] = rhs[i];
            for &(j, _) in a.row(i) {
                let v = c.core.g.get(i, j) + 2. * c.core.q.lin.get(i, j);
                values[plan.full.slots().1[a.slot(i, j)]] = v;
                dense[i][j] = v;
            }
        }
        let mut state = State::new(plan.clone(), 1)?;
        state.reduce(
            &values,
            &rhs,
            Some((2., Refresh::Full)),
            false,
            1,
            RankPolicy::Strict,
        )?;
        // Independent nodal elimination of the augmented dense system.
        for k in 2..n {
            let pivot = dense[k].clone();
            for (i, row) in dense.iter_mut().enumerate() {
                if i != k {
                    let ratio = row[k] / pivot[k];
                    for (v, p) in row.iter_mut().zip(&pivot) {
                        *v -= ratio * p;
                    }
                }
            }
        }
        let slots = plan.symbolic.slots().1;
        for (i, row) in dense[..2].iter().enumerate() {
            assert!((row[n] - state.rhs_red[i]).abs() <= 1e-12);
            for (j, &v) in row[..2].iter().enumerate() {
                assert!((v - state.red[slots[plan.matrix.slot(i, j)]]).abs() <= 1e-12);
            }
        }
        let mut y = Vec::new();
        state.solution = vec![1., -2.];
        state.expand(a, &values, &rhs, &mut y, 1, RankPolicy::Strict)?;
        values[plan.full.slots().1[a.slot(2, 2)]] += 1.;
        assert!(state
            .expand(a, &values, &rhs, &mut y, 1, RankPolicy::Strict)
            .is_err());
        Ok(())
    }
}

#[cfg(test)]
mod scale {
    use super::*;
    use crate::sparse_lu::HelixLu;
    use std::time::Duration;

    const STEP: f64 = 1e-10;
    const BIAS: f64 = 0.8;

    // Norton equivalent of a finite-resistance supply or clock driver.
    fn drive(b: &mut CircuitBuilder, node: Node, r: f64, high: f64) {
        b.resistor(node, GROUND, r);
        b.current(
            GROUND,
            node,
            Source::Pwl(vec![(0., BIAS / r), (STEP, high / r)]),
        );
    }

    fn chain(stages: usize, pitch: usize, coupled: bool) -> CircuitBuilder {
        let mut b = CircuitBuilder::new();
        let mut prev = GROUND;
        let mut taps = vec![GROUND; pitch / 8];
        for stage in 0..stages {
            for offset in 0..pitch {
                let v = b.private_node();
                if prev != GROUND {
                    b.resistor(prev, v, 8.);
                }
                b.capacitor(v, GROUND, 2e-15);
                if offset == 0 && (coupled || stage == 0) {
                    drive(&mut b, v, 50., 1.);
                }
                if coupled && offset % 8 == 7 {
                    let other = std::mem::replace(&mut taps[offset / 8], v);
                    if stage > 0 {
                        b.capacitor(v, other, 5e-16);
                    }
                }
                prev = v;
            }
        }
        b
    }

    fn pdn() -> CircuitBuilder {
        let mut b = CircuitBuilder::new();
        let grid: Vec<_> = (0..100 * 100).map(|_| b.private_node()).collect();
        for (i, &v) in grid.iter().enumerate() {
            let (x, y) = (i % 100, i / 100);
            b.capacitor(v, GROUND, 1e-12);
            if x > 0 {
                b.resistor(v, grid[i - 1], 0.05);
            }
            if y > 0 {
                b.resistor(v, grid[i - 100], 0.08);
            }
            if x % 20 == 10 && y % 20 == 10 {
                // 5 x 5 C4 bumps tied to the package supply.
                drive(&mut b, v, 0.02, BIAS);
            } else if x % 5 == 0 && y % 5 == 0 {
                b.current(v, GROUND, Source::Pwl(vec![(0., 0.), (STEP, 0.01)]));
            }
        }
        b
    }

    fn h_tree() -> CircuitBuilder {
        let mut b = CircuitBuilder::new();
        // Alternate horizontal and vertical splits, halving the wire
        // length after each pair. Every root-to-sink path has equal RC.
        let root = b.private_node();
        drive(&mut b, root, 4., 1.);
        let mut level = vec![root];
        for depth in 0..14 {
            let length = (64 >> (depth / 2)) as f64;
            let mut children = Vec::with_capacity(level.len() * 2);
            for parent in level {
                for _ in 0..2 {
                    let v = b.private_node();
                    b.resistor(parent, v, length);
                    b.capacitor(v, GROUND, length * 1e-15);
                    if depth == 13 {
                        b.capacitor(v, GROUND, 4e-15);
                    }
                    children.push(v);
                }
            }
            level = children;
        }
        b
    }

    fn check(
        name: &str,
        mut builder: CircuitBuilder,
        n: usize,
        fill_limit: usize,
        min_eliminated_percent: usize,
    ) -> Result<()> {
        // A reverse-biased clamp enables the nonlinear Newton workspace
        // where transient condensation is used. Keep its row on the boundary.
        builder.diode(GROUND, Node(0), 1e-14, 0.026);
        let circuit = builder.build()?;
        let mut w = circuit.workspace.lock().unwrap();
        assert_eq!(w.matrix.dim(), n);
        // One backward Euler step out of a uniform quiescent state. Keep
        // the history fixed and switch only the independent sources.
        let bias = vec![BIAS; n];
        let history = circuit.core.q.lin.product(&vec![BIAS / STEP; n]);
        let eq = Equation::Transient(STEP.recip(), &history);
        w.stamp(&circuit, 0., &bias, eq);
        let idle = w.rhs.clone();
        w.stamp(&circuit, STEP, &bias, eq);
        let step = w.rhs[0] - idle[0];
        assert_ne!(step, 0.);
        let a = &w.matrix;
        let start = Instant::now();
        let full = circuit
            .core
            .plans
            .newton_plan
            .get_or_init(|| NewtonPlan::analyze(a))
            .as_ref()
            .map_err(Clone::clone)?;
        let plan = Plan::build(&circuit, a, MIN_ELIMINATED).unwrap();
        let (pattern, slots) = full.slots();
        let mut values = vec![0.; a.nnz()];
        for i in 0..n {
            for (s, &(_, value)) in a.row_slots(i).zip(a.row(i)) {
                values[slots[s]] = value;
            }
        }
        let setup = start.elapsed();
        let run = |workers| -> Result<_> {
            let start = Instant::now();
            let mut lu = HelixLu::analyze(pattern, &values, workers)?;
            let mut state = State::new(plan.clone(), workers)?;
            let symbolic = start.elapsed();
            let start = Instant::now();
            lu.factor(&values)?;
            let stats = lu.stats();
            assert_eq!(stats.nnz_off_block, 0);
            let fill = stats.nnz_l + stats.nnz_u - n;
            let mut work = vec![0.; n];
            let mut y = Vec::new();
            let mut timing = NewtonTiming::default();
            let mut trace = Vec::with_capacity(2 * n);
            let mut calls = (0, 0);
            let zero = vec![-0.; n];
            // Check the sign of zero both at first factorization and
            // after replaying two nonzero RHSs through the same storage.
            for (i, rhs) in [&zero, &idle, &w.rhs, &zero].into_iter().enumerate() {
                let mut x = rhs.clone();
                lu.solve(&mut x, &mut work);
                let stamp = (i == 0).then_some(Stamp {
                    k: STEP.recip(),
                    iter: 0,
                    mode: crate::SparseLuMode::CrossStageRefactor,
                    limited: false,
                    calls: &mut calls,
                });
                let system = System {
                    matrix: a,
                    values: &values,
                    rhs,
                    workers,
                };
                let m = state.solve(system, &mut y, RankPolicy::Strict, &mut timing, stamp)?;
                if i == 0 {
                    eprintln!(
                        "{name} {workers}T full {fill}/{} reduced {}/{} rows {}",
                        a.nnz(),
                        m.factor_nnz,
                        m.structural_nnz,
                        n - timing.condensed_rows
                    );
                    assert!((a.nnz()..=fill_limit * a.nnz()).contains(&fill));
                    assert!(
                        (m.structural_nnz..=fill_limit * m.structural_nnz).contains(&m.factor_nnz)
                    );
                    // A dense Schur clique can have a low fill ratio
                    // while costing more than the original factor.
                    assert!(m.factor_nnz < fill);
                    assert!(100 * timing.condensed_rows >= min_eliminated_percent * n);
                }
                assert!(!m.sparse_fallback);
                assert_eq!(timing.condense_fallbacks, 0);
                assert_eq!(m.reused_factor, i != 0);
                assert_eq!(y.len(), n);
                if i == 2 {
                    // A sink causes droop at the corner of the PDN.
                    // A rising drive charges the input of each RC network.
                    assert!((x[0] - BIAS) * step > 0.);
                }
                for (j, (&v, &u)) in x.iter().zip(&y).enumerate() {
                    assert!((v - u).abs() < 1e-9, "{name} row {j}: {v} vs {u}");
                    if i == 1 {
                        assert!((v - BIAS).abs() < 1e-9);
                    }
                    if i == 0 || i == 3 {
                        assert_eq!(v.to_bits(), (-0_f64).to_bits());
                        assert_eq!(u.to_bits(), (-0_f64).to_bits());
                    } else {
                        trace.push((v.to_bits(), u.to_bits()));
                    }
                }
            }
            let numeric = start.elapsed();
            eprintln!(
                "{name} {workers}T setup {setup:?} symbolic {symbolic:?} numeric {numeric:?}"
            );
            // Include cold schedule construction and both factor paths.
            // Leave headroom for other tests sharing the worker pool.
            assert!(setup + symbolic < Duration::from_secs(5));
            assert!(numeric < Duration::from_secs(5));
            Ok(trace)
        };
        let serial = run(1)?;
        let parallel = run(20)?;
        for (row, (x, y)) in serial.iter().zip(parallel).enumerate() {
            assert_eq!(*x, y, "{name} row {} requires 0 ULP", row % n);
        }
        Ok(())
    }

    #[test]
    fn large_rc_unbuffered_chain() -> Result<()> {
        check("unbuffered", chain(16, 3_200, false), 51_200, 1, 95)
    }

    #[test]
    fn large_rc_pitched_chain() -> Result<()> {
        check("pitched", chain(800, 64, true), 51_200, 3, 90)
    }

    #[test]
    fn large_rc_pdn_with_switched_sinks() -> Result<()> {
        check("PDN", pdn(), 10_000, 9, 55)
    }

    #[test]
    fn large_rc_binary_clock_h_tree() -> Result<()> {
        check("H-tree", h_tree(), 32_767, 1, 85)
    }
}
