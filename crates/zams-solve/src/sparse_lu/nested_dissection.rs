//! Opt-in nested dissection of the symmetric structure of a matched matrix.
//! Local numbering always follows the least original column in each aggregate.
use super::super::{check_offsets, HelixLu};
use super::{inverse, AmdScratch, CscPattern, NONE};
use super::{symmetric_fill, OrderingPolicy, OrderingSelection};
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::ops::Range;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, OnceLock};

const LEAF: usize = 64;
const COARSE: usize = 128;
const HUB: usize = 96;
const SEP: usize = 2;

#[derive(Clone, Copy)]
struct Thresholds {
    leaf: usize,
    coarse: usize,
}

impl Thresholds {
    const fn new(leaf: usize, coarse: usize) -> Self {
        // A graph just too large for a leaf must admit a direct split
        // before coarsening. Leaf scratch is sized for the original limit.
        assert!(leaf > 0 && leaf <= LEAF && coarse > leaf);
        Self { leaf, coarse }
    }
}

const STANDARD: Thresholds = Thresholds::new(LEAF, COARSE);
// Only the policy selector uses smaller interiors to leave more of the
// leaf's 128 bits for pinned neighbors. Allow a direct split at 33.
const PEX: Thresholds = Thresholds::new(32, 33);

/// A subtree in pivot coordinates. The separator is the suffix of `range`.
/// The prefix is either a local AMD leaf or two independent child ranges.
/// A fully dense separator can have an empty prefix.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NdBlock {
    pub range: Range<usize>,
    pub separator: Range<usize>,
    /// Indices in `NdEliminationSummary::tree`, ready to fork in parallel.
    pub children: Option<[usize; 2]>,
}

/// Post-order structural schedule. The last block is the root.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NdEliminationSummary {
    /// Original column at each pivot.
    pub perm: Vec<usize>,
    /// Pivot position of each original column.
    pub inv_perm: Vec<usize>,
    pub tree: Vec<NdBlock>,
    /// Dense vertices at the very end of the root separator.
    pub hubs: Range<usize>,
}

// Sorted CSR. On a coarse graph each edge counts original edges and each
// vertex counts original columns. Use integers throughout, including balance.
struct Graph {
    ptr: Vec<usize>,
    edges: Vec<(usize, usize)>,
    mass: Vec<usize>,
}

impl Graph {
    fn new(capacity: usize) -> Self {
        let mut ptr = Vec::with_capacity(capacity + 1);
        ptr.push(0);
        Self {
            ptr,
            edges: Vec::new(),
            mass: Vec::with_capacity(capacity),
        }
    }

    fn symmetric(a: &CscPattern, row: &[usize]) -> Self {
        let mut adj = vec![Vec::new(); a.n];
        for j in 0..a.n {
            for &i in &a.row_idx[a.column(j)] {
                let v = row[i];
                if v != j {
                    adj[v].push(j);
                    adj[j].push(v);
                }
            }
        }
        let mut g = Self::new(a.n);
        g.mass.resize(a.n, 1);
        for mut neighbors in adj {
            neighbors.sort_unstable();
            neighbors.dedup();
            g.edges.extend(neighbors.into_iter().map(|u| (u, 1)));
            g.ptr.push(g.edges.len());
        }
        g
    }

    fn row(&self, v: usize) -> &[(usize, usize)] {
        &self.edges[self.ptr[v]..self.ptr[v + 1]]
    }

    // The graph is the union of the matched pattern and its transpose.
    // Each column must contain every neighbor in that union. Repeated
    // slots mark the same row and cannot mask a missing reverse edge.
    fn is_reciprocal(&self, a: &CscPattern, matched: &[usize]) -> bool {
        let mut seen = vec![NONE; a.n];
        (0..a.n).all(|j| {
            for &i in &a.row_idx[a.column(j)] {
                seen[i] = j;
            }
            self.row(j).iter().all(|&(v, _)| seen[matched[v]] == j)
        })
    }

    fn induced(&self, vertices: &[usize]) -> Self {
        let mut index = vec![NONE; self.mass.len()];
        for (i, &v) in vertices.iter().enumerate() {
            index[v] = i;
        }
        let mut g = Self::new(vertices.len());
        for &v in vertices {
            g.mass.push(self.mass[v]);
            g.edges.extend(
                self.row(v)
                    .iter()
                    .filter_map(|&(u, w)| (index[u] != NONE).then_some((index[u], w))),
            );
            g.ptr.push(g.edges.len());
        }
        g
    }

    fn coarsen(&self) -> (Self, Vec<usize>) {
        let n = self.mass.len();
        let mut mate = vec![NONE; n];
        let mut matches = 0;
        for v in 0..n {
            if mate[v] != NONE {
                continue;
            }
            if let Some(&(u, _)) = self
                .row(v)
                .iter()
                .filter(|&&(u, _)| mate[u] == NONE)
                .min_by_key(|&&(u, w)| (Reverse(w), u))
            {
                mate[v] = u;
                mate[u] = v;
                matches += 1;
            }
        }
        // An edgeless forest or a star of aggregates can stall HEM.
        // Pair remaining singletons in order only when the contraction
        // would otherwise fall below 1/8. This bounds the recursion depth.
        if 8 * matches < n {
            let mut first = NONE;
            for v in 0..n {
                if mate[v] == NONE {
                    if first == NONE {
                        first = v;
                    } else {
                        mate[first] = v;
                        mate[v] = first;
                        first = NONE;
                    }
                }
            }
        }
        let mut owner = vec![NONE; n];
        let mut pairs = Vec::new();
        for (v, &u) in mate.iter().enumerate() {
            if u > v {
                owner[v] = pairs.len();
                if u != NONE {
                    owner[u] = pairs.len();
                }
                pairs.push([v, u]);
            }
        }
        let mut g = Self::new(pairs.len());
        let mut weight = vec![0; pairs.len()];
        let mut touched = Vec::new();
        for (i, pair) in pairs.into_iter().enumerate() {
            let mut size = 0;
            for v in pair.into_iter().filter(|&v| v != NONE) {
                size += self.mass[v];
                for &(u, w) in self.row(v) {
                    let k = owner[u];
                    if k != i {
                        if weight[k] == 0 {
                            touched.push(k);
                        }
                        weight[k] += w;
                    }
                }
            }
            touched.sort_unstable();
            g.edges.extend(
                touched
                    .drain(..)
                    .map(|k| (k, std::mem::take(&mut weight[k]))),
            );
            g.ptr.push(g.edges.len());
            g.mass.push(size);
        }
        (g, owner)
    }

    // George–Liu sweeps. Continue through disconnected components in ID
    // order, so a cut between islands has an empty separator.
    fn peripheral(&self) -> Vec<usize> {
        let n = self.mass.len();
        let degree = |&v: &usize| (self.row(v).len(), v);
        let mut root = (0..n).min_by_key(degree).unwrap();
        let mut seen = vec![false; n];
        let mut queue = Vec::with_capacity(n);
        let mut depth = 0;
        loop {
            queue.clear();
            seen.fill(false);
            let mut height = 0;
            let mut far = root;
            for start in std::iter::once(root).chain(0..n) {
                if seen[start] {
                    continue;
                }
                let mut first = queue.len();
                queue.push(start);
                seen[start] = true;
                while first < queue.len() {
                    let end = queue.len();
                    for i in first..end {
                        for &(u, _) in self.row(queue[i]) {
                            if !std::mem::replace(&mut seen[u], true) {
                                queue.push(u);
                            }
                        }
                    }
                    if start == root {
                        height += 1;
                        if end == queue.len() {
                            far = *queue[first..end]
                                .iter()
                                .min_by_key(|&&v| degree(&v))
                                .unwrap();
                        }
                    }
                    first = end;
                }
            }
            if height <= depth || root == far {
                return queue;
            }
            root = far;
            depth = height;
        }
    }

    fn initial(&self) -> Cut {
        let total: usize = self.mass.iter().sum();
        let mut side = vec![1; self.mass.len()];
        let mut left = 0;
        for v in self.peripheral() {
            if 2 * left + self.mass[v] > total {
                break;
            }
            side[v] = 0;
            left += self.mass[v];
        }
        // Greedily cover the most crossing edges, preferring the lighter
        // boundary and then the lowest ID. Only opposite neighbors change.
        let mut degree = vec![0; side.len()];
        let mut heap = BinaryHeap::new();
        let mut shores = [0; 2];
        for (v, &s) in side.iter().enumerate() {
            degree[v] = self.row(v).iter().filter(|&&(u, _)| side[u] != s).count();
            if degree[v] != 0 {
                shores[s] += self.mass[v];
            }
        }
        let smaller = usize::from(shores[0] > shores[1]);
        for (v, &d) in degree.iter().enumerate() {
            if d != 0 {
                heap.push((d, side[v] == smaller, Reverse(v)));
            }
        }
        while let Some((count, _, Reverse(v))) = heap.pop() {
            if degree[v] != count {
                continue;
            }
            let other = 1 - side[v];
            side[v] = SEP;
            for &(u, _) in self.row(v) {
                if side[u] == other {
                    degree[u] -= 1;
                    if degree[u] != 0 {
                        heap.push((degree[u], side[u] == smaller, Reverse(u)));
                    }
                }
            }
        }
        Cut::new(self, side)
    }

    fn bisect(&self, finest: bool, coarse_limit: usize) -> Cut {
        let mut cut = if self.mass.len() > coarse_limit {
            let (g, owner) = self.coarsen();
            let coarse = g.bisect(false, coarse_limit);
            Cut::new(self, owner.iter().map(|&i| coarse.side[i]).collect())
        } else {
            self.initial()
        };
        cut.refine(self);
        // Aggregation can hide a thin diagonal cut. Compare the projected
        // separator with a fresh peripheral sweep on the original graph.
        if finest && self.mass.len() > coarse_limit {
            let mut fine = self.initial();
            fine.refine(self);
            if fine.score() <= cut.score() {
                return fine;
            }
        }
        cut
    }

    fn split(&self, coarse: usize) -> [Vec<usize>; 3] {
        let mut cut = self.bisect(true, coarse);
        // Large aggregates and wide covers can leave one interior too
        // light. At unit weight, expand the separator into the heavier
        // side, preferring adjacent vertices. A clique is all separator.
        if cut.score().0 != 0 {
            let larger = usize::from(cut.size[1] > cut.size[0]);
            let mut candidates = Vec::new();
            for (v, &s) in cut.side.iter().enumerate() {
                if s == larger {
                    let adjacent = self
                        .row(v)
                        .iter()
                        .filter(|&&(u, _)| cut.side[u] == SEP)
                        .count();
                    candidates.push((Reverse(adjacent), v));
                }
            }
            candidates.sort_unstable();
            for (_, v) in candidates {
                cut.side[v] = SEP;
                cut.size[larger] -= 1;
                cut.size[SEP] += 1;
                if cut.score().0 == 0 {
                    break;
                }
            }
            cut.refine(self);
        }
        debug_assert_eq!(cut.score().0, 0);
        let mut parts: [Vec<usize>; 3] = Default::default();
        for (v, s) in cut.side.into_iter().enumerate() {
            parts[s].push(v);
        }
        parts
    }
}

struct Cut {
    side: Vec<usize>,
    size: [usize; 3],
}

impl Cut {
    fn new(g: &Graph, side: Vec<usize>) -> Self {
        let mut size = [0; 3];
        for (&s, &w) in side.iter().zip(&g.mass) {
            size[s] += w;
        }
        Self { side, size }
    }

    // 2 * larger <= 3 * smaller is exactly a 40/60 split of the interiors.
    fn score(&self) -> (usize, usize, usize) {
        let [a, b, s] = self.size;
        (
            (2 * a.max(b)).saturating_sub(3 * a.min(b)),
            s,
            a.abs_diff(b),
        )
    }

    fn loss(&self, g: &Graph, v: usize, from: usize) -> isize {
        let forced: usize = g
            .row(v)
            .iter()
            .filter_map(|&(u, _)| (self.side[u] == from).then_some(g.mass[u]))
            .sum();
        forced as isize - g.mass[v] as isize
    }

    // One-sided FM. Move a separator vertex to 'to', absorbing all its
    // opposite neighbors into S. A moved vertex stays locked for the pass.
    // Gains only increase, so stale heap entries are cheap to discard.
    fn pass(&mut self, g: &Graph, to: usize) {
        let from = 1 - to;
        let mut heap = BinaryHeap::new();
        let mut losses = vec![0; self.side.len()];
        for (v, &s) in self.side.iter().enumerate() {
            if s == SEP {
                losses[v] = self.loss(g, v, from);
                heap.push(Reverse((losses[v], v)));
            }
        }
        let mut best = self.score();
        let mut undo = Vec::new();
        while let Some(Reverse((loss, v))) = heap.pop() {
            if self.side[v] != SEP || losses[v] != loss {
                continue;
            }
            let forced = (loss + g.mass[v] as isize) as usize;
            if forced == self.size[from]
                || (2 * (self.size[to] + g.mass[v]) > 3 * (self.size[from] - forced))
            {
                continue;
            }
            self.side[v] = to;
            self.size[to] += g.mass[v];
            self.size[SEP] -= g.mass[v];
            undo.push((v, SEP));
            for &(u, _) in g.row(v) {
                if self.side[u] == from {
                    self.side[u] = SEP;
                    self.size[SEP] += g.mass[u];
                    self.size[from] -= g.mass[u];
                    undo.push((u, from));
                    losses[u] = self.loss(g, u, from);
                    heap.push(Reverse((losses[u], u)));
                    for &(w, _) in g.row(u) {
                        if self.side[w] == SEP {
                            losses[w] -= g.mass[u] as isize;
                            heap.push(Reverse((losses[w], w)));
                        }
                    }
                }
            }
            if self.score() < best {
                best = self.score();
                undo.clear();
            } else if undo.len() > 64 {
                break;
            }
        }
        for (v, s) in undo.into_iter().rev() {
            self.size[self.side[v]] -= g.mass[v];
            self.size[s] += g.mass[v];
            self.side[v] = s;
        }
    }

    fn refine(&mut self, g: &Graph) {
        let smaller = usize::from(self.size[0] > self.size[1]);
        self.pass(g, smaller);
        self.pass(g, 1 - smaller);
    }
}

impl NdEliminationSummary {
    /// Up to `workers` independent pivot ranges, in elimination order.
    /// Split the largest remaining subtree first. Execute the separators
    /// above these subtrees after joining their children, in tree order.
    pub fn fork_blocks(&self, workers: usize) -> Vec<Range<usize>> {
        let mut blocks = Vec::new();
        if workers == 0 || self.perm.is_empty() {
            return blocks;
        }
        let mut ready = BinaryHeap::from([(self.perm.len(), Reverse(self.tree.len() - 1))]);
        while let Some((_, Reverse(i))) = ready.pop() {
            let node = &self.tree[i];
            if blocks.len() + ready.len() + 1 < workers {
                if let Some(children) = node.children {
                    for j in children {
                        ready.push((self.tree[j].range.len(), Reverse(j)));
                    }
                    continue;
                }
            }
            blocks.push(node.range.clone());
        }
        blocks.sort_unstable_by_key(|r| r.start);
        blocks
    }

    fn build(a: &CscPattern, row: &[usize]) -> Self {
        Self::from_graph(a, Graph::symmetric(a, row), STANDARD)
    }

    fn from_graph(a: &CscPattern, graph: Graph, limits: Thresholds) -> Self {
        let (hubs, vertices): (Vec<_>, Vec<_>) = (0..a.n).partition(|&v| graph.row(v).len() > HUB);
        let mut result = Self {
            perm: Vec::with_capacity(a.n),
            inv_perm: vec![NONE; a.n],
            tree: Vec::new(),
            hubs: vertices.len()..a.n,
        };
        let g = if hubs.is_empty() {
            graph
        } else {
            graph.induced(&vertices)
        };
        let ids: Vec<_> = (0..vertices.len()).collect();
        let root = result.dissect(&g, &ids, &g, limits);
        for id in &mut result.perm {
            *id = vertices[*id];
        }
        result.perm.extend(hubs);
        result.tree[root].range.end = a.n;
        result.tree[root].separator.end = a.n;
        for (i, &v) in result.perm.iter().enumerate() {
            result.inv_perm[v] = i;
        }
        result
    }

    // Keep ancestor separators pinned when estimating the degree of a
    // leaf pivot. With up to 128 total vertices all fill fits in one word
    // per column. On larger boundaries use the ordinary local AMD kernel.
    fn leaf(&mut self, g: &Graph, ids: &[usize], full: &Graph) {
        let n = ids.len();
        let mut adj = [0u128; LEAF];
        // Reuse the as yet unwritten inverse permutation as the local map.
        let mut local = ids.to_vec();
        for (i, &v) in ids.iter().enumerate() {
            self.inv_perm[v] = i;
        }
        'rows: for (i, &v) in ids.iter().enumerate() {
            for &(u, _) in full.row(v) {
                if self.inv_perm[u] == NONE {
                    self.inv_perm[u] = local.len();
                    local.push(u);
                    if local.len() > 128 {
                        break 'rows;
                    }
                }
                adj[i] |= 1 << self.inv_perm[u];
            }
        }
        for &v in &local {
            self.inv_perm[v] = NONE;
        }
        if local.len() == n || local.len() > 128 {
            let mut rows: Vec<_> = (0..n)
                .map(|i| g.row(i).iter().map(|e| e.0).collect())
                .collect();
            let mut order = Vec::with_capacity(n);
            AmdScratch::small_block(&mut rows, &mut order);
            self.perm.extend(order.into_iter().map(|v| ids[v]));
            return;
        }
        let mut live = (1u128 << n) - 1;
        while live != 0 {
            let k = (0..n)
                .filter(|&i| live & (1 << i) != 0)
                .min_by_key(|&i| adj[i].count_ones())
                .unwrap();
            self.perm.push(ids[k]);
            live &= !(1 << k);
            let mut peers = adj[k] & live;
            while peers != 0 {
                let i = peers.trailing_zeros() as usize;
                adj[i] = (adj[i] | adj[k]) & !((1 << k) | (1 << i));
                peers &= peers - 1;
            }
        }
    }

    fn dissect(&mut self, g: &Graph, ids: &[usize], full: &Graph, limits: Thresholds) -> usize {
        let start = self.perm.len();
        let mut children = None;
        let split;
        if ids.len() <= limits.leaf {
            self.leaf(g, ids, full);
            split = self.perm.len();
        } else {
            let [a, b, s] = g.split(limits.coarse);
            if !a.is_empty() {
                children = Some([a, b].map(|vs| {
                    let local: Vec<_> = vs.iter().map(|&v| ids[v]).collect();
                    self.dissect(&g.induced(&vs), &local, full, limits)
                }));
            }
            split = self.perm.len();
            self.perm.extend(s.iter().map(|&v| ids[v]));
        }
        self.tree.push(NdBlock {
            range: start..self.perm.len(),
            separator: split..self.perm.len(),
            children,
        });
        self.tree.len() - 1
    }
}

impl CscPattern {
    /// Dissect the structure of A + Aᵀ, ignoring self loops and repeated edges.
    /// Vertices with more than 96 distinct neighbors form the dense suffix.
    /// Each child holds 40–60% of the non-separator vertices at its fork.
    pub fn nested_dissection(&self) -> crate::Result<NdEliminationSummary> {
        check_offsets(self.n, &self.col_ptr, self.row_idx.len())?;
        if self.row_idx.iter().any(|&i| i >= self.n) {
            return Err(crate::error("out-of-range CSC row"));
        }
        Ok(NdEliminationSummary::build(
            self,
            &(0..self.n).collect::<Vec<_>>(),
        ))
    }
}

pub(super) fn select_matched(
    a: &CscPattern,
    matched: &[usize],
    policy: OrderingPolicy,
) -> (OrderingSelection, Option<Vec<usize>>) {
    use OrderingPolicy::*;
    let (amd, ends) = super::btf_amd(a, matched);
    if policy == AutoPex && ends.len() != 1 {
        return (OrderingSelection::default(), None);
    }
    let graph = Graph::symmetric(a, &inverse(matched));
    let reciprocal = graph.is_reciprocal(a, matched);
    let nd = NdEliminationSummary::from_graph(a, graph, PEX).perm;
    let fill = |perm: &[usize], blocks: &[usize]| {
        let row = inverse(&perm.iter().map(|&j| matched[j]).collect::<Vec<_>>());
        if reciprocal {
            return symmetric_fill(a, perm, &row);
        }
        // For asymmetric stamps follow actual lower-column reach instead
        // of counting a symmetric envelope. Off-block entries do not propagate.
        let mut lower = vec![Vec::new(); a.n];
        let mut seen = vec![NONE; a.n];
        let mut stack = Vec::new();
        let mut count = 0;
        let mut first = 0;
        for &end in blocks {
            for k in first..end {
                stack.extend(a.column(perm[k]).map(|s| row[a.row_idx[s]]));
                while let Some(i) = stack.pop() {
                    if seen[i] == k {
                        continue;
                    }
                    seen[i] = k;
                    count += 1;
                    if i > k {
                        lower[k].push(i);
                    } else if i >= first && i < k {
                        stack.extend_from_slice(&lower[i]);
                    }
                }
            }
            first = end;
        }
        count
    };
    let amd_nnz = fill(&amd, &ends);
    let nd_nnz = fill(&nd, &[a.n]);
    // Strictly more than ten percent, independent of floating-point rounding.
    let use_nd = policy == NestedDissection || 10 * (nd_nnz as u128) < 9 * (amd_nnz as u128);
    let report = OrderingSelection {
        chosen: if use_nd { NestedDissection } else { AmdDefault },
        amd_nnz: Some(amd_nnz),
        nd_nnz: Some(nd_nnz),
        fill_reduction: (amd_nnz as f64 - nd_nnz as f64) / amd_nnz as f64,
    };
    (report, Some(if use_nd { nd } else { amd }))
}

// HELIX calls btf_amd after matching. Neither that hook nor the plan
// cache has an ordering argument. Give each opt-in analysis a private CSC
// object and a private symbolic slot. Only this exact object can request
// ND, even for simultaneous analyses of identical stamps. No lock is held
// during graph work, symbolic analysis or factorization.
struct Request {
    pattern: CscPattern,
    summary: OnceLock<NdEliminationSummary>,
    policy: Option<OrderingPolicy>,
    selection: OnceLock<OrderingSelection>,
}

static PENDING: Mutex<Vec<Arc<Request>>> = Mutex::new(Vec::new());
static ACTIVE: AtomicBool = AtomicBool::new(false);

struct Registration<'a>(&'a Arc<Request>);

impl Drop for Registration<'_> {
    fn drop(&mut self) {
        let mut pending = PENDING.lock().unwrap();
        pending.retain(|r| !Arc::ptr_eq(r, self.0));
        ACTIVE.store(!pending.is_empty(), Ordering::Relaxed);
    }
}

pub(super) fn requested_order(a: &CscPattern, matched: &[usize]) -> Option<Vec<usize>> {
    // The registering caller also performs the lookup. The mutex publishes
    // the requests, the flag only skips locking on the ordinary path.
    if !ACTIVE.load(Ordering::Relaxed) {
        return None;
    }
    let request = {
        let mut pending = PENDING.lock().unwrap();
        let i = pending.iter().position(|r| std::ptr::eq(&r.pattern, a))?;
        let request = pending.swap_remove(i);
        ACTIVE.store(!pending.is_empty(), Ordering::Relaxed);
        request
    };
    if let Some(policy) = request.policy {
        // The request has been consumed, so the baseline sees ordinary BTF AMD.
        let (report, order) = select_matched(a, matched, policy);
        request.selection.get_or_init(|| report);
        return order;
    }
    let summary = request
        .summary
        .get_or_init(|| NdEliminationSummary::build(a, &inverse(matched)));
    Some(summary.perm.clone())
}

impl HelixLu {
    /// Select on the actual matched structure and use the winning permutation
    /// directly. The ordinary HELIX plan cache remains private to default AMD.
    pub fn analyze_with_ordering(
        a: &CscPattern,
        values: &[f64],
        workers: usize,
        policy: OrderingPolicy,
    ) -> crate::Result<(Self, OrderingSelection)> {
        if policy.bypass(a) {
            let lu = Self::analyze(a, values, workers)?;
            return Ok((lu, OrderingSelection::default()));
        }
        let (lu, request) = Self::analyze_requested(a, values, workers, Some(policy))?;
        let report = request
            .selection
            .into_inner()
            .ok_or_else(|| crate::error("missing HELIX ordering selection"))?;
        Ok((lu, report))
    }

    /// Analyze one matched block with nested dissection. The returned tree is
    /// in column coordinates after row matching. Use original CSC slots for
    /// factorization and original coordinates for solves, as with `analyze`.
    pub fn analyze_nested_dissection(
        a: &CscPattern,
        values: &[f64],
        workers: usize,
    ) -> crate::Result<(Self, NdEliminationSummary)> {
        let (lu, request) = Self::analyze_requested(a, values, workers, None)?;
        let summary = request
            .summary
            .into_inner()
            .filter(|s| s.perm == lu.symbolic.perm)
            .ok_or_else(|| crate::error("missing HELIX nested dissection order"))?;
        Ok((lu, summary))
    }

    fn analyze_requested(
        a: &CscPattern,
        values: &[f64],
        workers: usize,
        policy: Option<OrderingPolicy>,
    ) -> crate::Result<(Self, Request)> {
        let request = Arc::new(Request {
            pattern: a.clone(),
            summary: OnceLock::new(),
            policy,
            selection: OnceLock::new(),
        });
        let registration = Registration(&request);
        PENDING.lock().unwrap().push(Arc::clone(&request));
        ACTIVE.store(true, Ordering::Relaxed);
        let lu = Self::analyze_with(&request.pattern, Some(values), workers, Some(&mut None))?;
        drop(registration);
        let request = Arc::into_inner(request)
            .ok_or_else(|| crate::error("missing HELIX ordering request"))?;
        Ok((lu, request))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linear::{Csc, Matrix};
    use OrderingPolicy::*;

    fn stamp(m: &Matrix) -> (CscPattern, Vec<f64>) {
        let a = CscPattern::from_matrix(m).unwrap().pattern;
        (a, Csc::from(m).values)
    }

    fn fill(lu: &HelixLu) -> Option<usize> {
        let s = lu.stats();
        Some(s.nnz_l + s.nnz_u + s.nnz_off_block - lu.symbolic.perm.len())
    }

    // Grounded traces with lateral, fringe and interlayer coupling.
    fn mesh(w: usize, layers: usize, coupled: bool) -> Matrix {
        let plane = w * w;
        let mut m = Matrix::new(plane * layers);
        for j in 0..m.dim() {
            let (x, y) = (j % w, j / w % w);
            m.add(j, j, 0.5);
            let below = j >= plane;
            for (present, stride, g) in [
                (x > 0, 1, 1.),
                (y > 0, w, 0.25),
                (coupled && y > 0 && x > 0, w + 1, 0.0625),
                (coupled && y > 0 && x + 1 < w, w - 1, 0.0625),
                (coupled && layers == 1 && y > 1, 2 * w, 0.03125),
                (below, plane, 0.25),
                (below && x > 0, plane + 1, 0.0625),
                (below && x + 1 < w, plane - 1, 0.0625),
                (below && y > 0, plane + w, 0.0625),
                (below && y + 1 < w, plane - w, 0.0625),
            ] {
                if present {
                    let i = j - stride;
                    m.add(j, j, g);
                    m.add(i, i, g);
                    m.add(i, j, -g);
                    m.add(j, i, -g);
                }
            }
        }
        m
    }

    #[test]
    fn duplicate_slot_cannot_hide_a_missing_reciprocal() {
        // In matched coordinates column 0 repeats neighbor 1 and column 2
        // lacks neighbor 0. Six off-diagonal slots cover only five edges.
        let matched = [2, 0, 1];
        let a = CscPattern {
            n: 3,
            col_ptr: vec![0, 4, 7, 9],
            row_idx: vec![0, 1, 2, 0, 0, 1, 2, 0, 1],
        };
        let (report, _) = select_matched(&a, &matched, NestedDissection);
        assert_eq!(report.amd_nnz, Some(8));
        assert_eq!(report.nd_nnz, Some(8));
    }

    #[test]
    fn explicit_nd_preserves_original_mesh_fill() {
        for (w, layers, nnz) in [(64, 1, 320_368), (14, 14, 563_380)] {
            let (a, v) = stamp(&mesh(w, layers, true));
            let (mut lu, schedule) = HelixLu::analyze_nested_dissection(&a, &v, 1).unwrap();
            assert_eq!(schedule, a.nested_dissection().unwrap());
            lu.factor(&v).unwrap();
            assert_eq!(fill(&lu), Some(nnz));
        }
    }

    #[test]
    fn auto_pex_counts_match_helix_and_solves_match_across_workers() {
        for (w, layers, gain) in [(64, 1, 0.20), (14, 14, 0.40)] {
            let m = mesh(w, layers, true);
            let (a, v) = stamp(&m);
            let report = a.select_ordering_for_pattern(AutoPex);
            eprintln!("{w}x{w}x{layers} {report:?}");
            assert_eq!(report.chosen, NestedDissection);
            assert!(report.fill_reduction >= gain, "{report:?}");
            let mut amd = HelixLu::analyze(&a, &v, 1).unwrap();
            amd.factor(&v).unwrap();
            assert_eq!(report.amd_nnz, fill(&amd));
            let exact: Vec<_> = (0..a.n)
                .map(|i| (i * 37 % 4093) as f64 / 2048. - 1.)
                .collect();
            let solve = |workers| {
                let (mut lu, choice) =
                    HelixLu::analyze_with_ordering(&a, &v, workers, AutoPex).unwrap();
                assert_eq!(choice, report);
                lu.factor(&v).unwrap();
                assert_eq!(lu.stats().repivots, 0);
                assert_eq!(choice.nd_nnz, fill(&lu));
                let mut x = m.product(&exact);
                lu.solve(&mut x, &mut vec![0.; a.n]);
                assert!(x.iter().zip(&exact).all(|(x, y)| (x - y).abs() < 1e-13));
                (
                    lu.symbolic.perm.clone(),
                    choice.fill_reduction.to_bits(),
                    x.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
                )
            };
            let serial = solve(1);
            assert_eq!(serial, solve(4));
            assert_eq!(serial, solve(8));
        }
    }

    #[test]
    fn auto_pex_rejects_marginal_gain_and_skips_small_trees_and_islands() {
        let mut grid = mesh(16, 1, false);
        grid.add(0, 2, 0.125); // one asymmetric control stamp
        let (a, v) = stamp(&grid);
        let choice = a.select_ordering_for_pattern(AutoPex);
        assert_eq!(choice.chosen, AmdDefault);
        assert!(choice.fill_reduction > 0. && choice.fill_reduction < 0.1);
        let (mut nd, forced) = HelixLu::analyze_with_ordering(&a, &v, 1, NestedDissection).unwrap();
        nd.factor(&v).unwrap();
        assert_eq!(forced.chosen, NestedDissection);
        assert_eq!(choice.nd_nnz, fill(&nd));
        let mut tree = Matrix::new(2049);
        for i in 1..tree.dim() {
            tree.add(i, i / 2, -1.);
            tree.add(i / 2, i, -1.);
        }
        let mut islands = Matrix::new(512);
        for j in 0..512 {
            for k in 0..4 {
                islands.add(j, j / 4 * 4 + k, 1.);
            }
        }
        let small = mesh(15, 1, true);
        let empty = Matrix::new(0);
        for mut m in [empty, Matrix::new(1), small, grid, tree, islands] {
            for j in 0..m.dim() {
                m.add(j, j, 5.);
            }
            let (a, v) = stamp(&m);
            let auto = a.select_ordering_for_pattern(AutoPex);
            assert_eq!(auto.chosen, AmdDefault);
            assert_eq!(auto.nd_nnz.is_some(), a.n == 256);
            let (lu, report) = HelixLu::analyze_with_ordering(&a, &v, 1, AutoPex).unwrap();
            let mut amd = HelixLu::analyze(&a, &v, 1).unwrap();
            assert_eq!(report, auto);
            assert_eq!(lu.symbolic.perm, amd.symbolic.perm);
            if auto.amd_nnz.is_some() {
                amd.factor(&v).unwrap();
                assert_eq!(auto.amd_nnz, fill(&amd));
            }
        }
    }

    #[test]
    fn empty_or_malformed_csc_fails_closed() {
        for n in [0, 1, 512] {
            let (a, _) = stamp(&Matrix::new(n));
            assert_eq!(a.select_ordering_for_pattern(AutoPex), Default::default());
        }
        let (mut a, _) = stamp(&mesh(16, 1, true));
        a.row_idx[0] = a.n;
        assert_eq!(a.select_ordering_for_pattern(AutoPex).chosen, AmdDefault);
        a.col_ptr.pop();
        assert_eq!(a.select_ordering_for_pattern(AutoPex).chosen, AmdDefault);
    }
}
