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

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Cost {
    nnz: usize,
    flops: u128,
}

impl Cost {
    // Strict L column and strict U row lengths. Each multiplier costs one
    // division and each outer product entry a multiply and subtract. Widen
    // before multiplying. The sum is bounded by the square of total fill.
    fn pivot(&mut self, lower: usize, upper: usize) {
        self.nnz += 1 + lower + upper;
        self.flops += lower as u128 * (1 + 2 * upper as u128);
    }

    fn beats(self, amd: Self) -> bool {
        10 * (self.nnz as u128) < 9 * (amd.nnz as u128) && self.flops < amd.flops
    }
}

fn pivot_rows(matched: &[usize], perm: &[usize]) -> Vec<usize> {
    let mut row = vec![0; matched.len()];
    for (k, &j) in perm.iter().enumerate() {
        row[matched[j]] = k;
    }
    row
}

fn symbolic_cost(a: &CscPattern, matched: &[usize], perm: &[usize], reciprocal: bool) -> Cost {
    let row = pivot_rows(matched, perm);
    let mut cost = Cost::default();
    let mut seen = vec![NONE; a.n];
    if reciprocal {
        // Each earlier pivot on the elimination tree path gains one entry
        // in both factors. Count by pivot without storing the filled graph.
        let mut parent = vec![NONE; a.n];
        let mut degree = vec![0; a.n];
        for (k, &j) in perm.iter().enumerate() {
            for &i in &a.row_idx[a.column(j)] {
                let mut p = row[i];
                while p < k && seen[p] != k {
                    seen[p] = k;
                    degree[p] += 1;
                    if parent[p] == NONE {
                        parent[p] = k;
                    }
                    p = parent[p];
                }
            }
        }
        for d in degree {
            cost.pivot(d, d);
        }
    } else {
        // An asymmetric stamp needs actual lower-column reach. Each visit
        // above the diagonal contributes to that earlier pivot's U row.
        let mut lower = vec![Vec::new(); a.n];
        let mut upper = vec![0; a.n];
        let mut stack = Vec::new();
        for (k, &j) in perm.iter().enumerate() {
            stack.extend(a.column(j).map(|s| row[a.row_idx[s]]));
            while let Some(i) = stack.pop() {
                if seen[i] == k {
                    continue;
                }
                seen[i] = k;
                if i > k {
                    lower[k].push(i);
                } else if i < k {
                    upper[i] += 1;
                    stack.extend_from_slice(&lower[i]);
                }
            }
        }
        for (column, u) in lower.iter().zip(upper) {
            cost.pivot(column.len(), u);
        }
    }
    cost
}

fn select_single(
    a: &CscPattern,
    matched: &[usize],
    amd: &[usize],
    policy: OrderingPolicy,
) -> (OrderingSelection, Option<Vec<usize>>) {
    let graph = Graph::symmetric(a, &inverse(matched));
    let reciprocal = graph.is_reciprocal(a, matched);
    let nd = NdEliminationSummary::from_graph(a, graph, PEX).perm;
    if policy == OrderingPolicy::NestedDissection && reciprocal {
        // A forced order needs only the two fill counts for its report.
        let fill = |p: &[usize]| symmetric_fill(a, p, &pivot_rows(matched, p));
        return (report(fill(amd), fill(&nd), true), Some(nd));
    }
    let baseline = symbolic_cost(a, matched, amd, reciprocal);
    let candidate = symbolic_cost(a, matched, &nd, reciprocal);
    let use_nd = policy == OrderingPolicy::NestedDissection || candidate.beats(baseline);
    (
        report(baseline.nnz, candidate.nnz, use_nd),
        use_nd.then_some(nd),
    )
}

fn report(amd_nnz: usize, nd_nnz: usize, use_nd: bool) -> OrderingSelection {
    use OrderingPolicy::*;
    OrderingSelection {
        chosen: if use_nd { NestedDissection } else { AmdDefault },
        amd_nnz: Some(amd_nnz),
        nd_nnz: Some(nd_nnz),
        fill_reduction: (amd_nnz as f64 - nd_nnz as f64) / amd_nnz as f64,
    }
}

// A diagonal block in matched coordinates. Number by original column for
// stable ND ties and retain AMD's permutation in that same numbering.
struct MatchedBlock {
    pattern: CscPattern,
    columns: Vec<usize>,
    amd: Vec<usize>,
}

impl MatchedBlock {
    fn extract(a: &CscPattern, matched: &[usize], block: &[usize], local: &mut [usize]) -> Self {
        let mut columns = block.to_vec();
        columns.sort_unstable();
        for (i, &j) in columns.iter().enumerate() {
            local[matched[j]] = i;
        }
        let mut col_ptr = Vec::with_capacity(block.len() + 1);
        let mut row_idx = Vec::new();
        col_ptr.push(0);
        // Matching can scramble the rows within a column. Reciprocity and
        // symbolic reach mark rows by index and need no local sort.
        for &j in &columns {
            row_idx.extend(
                a.column(j)
                    .map(|s| local[a.row_idx[s]])
                    .filter(|&i| i != NONE),
            );
            col_ptr.push(row_idx.len());
        }
        // Clear only the rows set above, even with many small islands.
        let amd = block
            .iter()
            .map(|&j| std::mem::replace(&mut local[matched[j]], NONE))
            .collect();
        Self {
            pattern: CscPattern {
                n: block.len(),
                col_ptr,
                row_idx,
            },
            columns,
            amd,
        }
    }
}

type BtfOrder = (Vec<usize>, Vec<usize>);

pub(super) fn select_matched(
    a: &CscPattern,
    matched: &[usize],
    policy: OrderingPolicy,
) -> (OrderingSelection, Option<BtfOrder>) {
    use OrderingPolicy::{AutoPex, NestedDissection};
    let (mut order, ends) = super::btf_amd(a, matched);
    if ends.len() == 1 {
        let (report, perm) = select_single(a, matched, &order, policy);
        return (report, perm.map(|p| (p, ends)));
    }

    // Both orders keep the same BTF ranges. HELIX stores each coupling
    // once and only factors the diagonal blocks.
    let mut baseline = Cost {
        nnz: a.row_idx.len(),
        flops: 0,
    };
    let mut local = vec![NONE; a.n];
    let mut trials = Vec::new();
    let mut first = 0;
    for &end in &ends {
        let range = first..end;
        first = end;
        // Singletons and pairs are dense. A pair needs one division
        // and one multiply-subtract, with no additional fill.
        if range.len() <= 2 {
            if range.len() == 2 {
                baseline.flops += 3;
            }
            continue;
        }
        let MatchedBlock {
            pattern: b,
            columns,
            amd,
        } = MatchedBlock::extract(a, matched, &order[range.clone()], &mut local);
        let identity: Vec<_> = (0..b.n).collect();
        let graph = Graph::symmetric(&b, &identity);
        let reciprocal = graph.is_reciprocal(&b, &identity);
        let cost = |p: &[usize]| symbolic_cost(&b, &identity, p, reciprocal);
        let old = cost(&amd);
        baseline.nnz = baseline.nnz - b.row_idx.len() + old.nnz;
        baseline.flops += old.flops;
        if AutoPex.bypass(&b) {
            continue;
        }
        let nd = NdEliminationSummary::from_graph(&b, graph, PEX).perm;
        let new = cost(&nd);
        let chosen = policy == NestedDissection || new.beats(old);
        if chosen {
            for (dst, j) in order[range].iter_mut().zip(nd) {
                *dst = columns[j];
            }
        }
        trials.push((old, new, chosen));
    }
    // With multiple blocks even forced ND only dissects eligible ones.
    if trials.is_empty() {
        return (OrderingSelection::default(), None);
    }
    // Price only the replaced blocks. If every local trial lost, report
    // the rejected forced order as for a single block.
    let local_win = trials.iter().any(|&(_, _, chosen)| chosen);
    let mut candidate = baseline;
    for (old, new, chosen) in trials {
        if chosen || !local_win {
            candidate.nnz = candidate.nnz - old.nnz + new.nnz;
            candidate.flops = candidate.flops - old.flops + new.flops;
        }
    }
    let use_nd = local_win && (policy == NestedDissection || candidate.beats(baseline));
    (
        report(baseline.nnz, candidate.nnz, use_nd),
        use_nd.then_some((order, ends)),
    )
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

pub(super) fn requested_order(a: &CscPattern, matched: &[usize]) -> Option<BtfOrder> {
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
    // The explicit tree spans the whole matched graph and may mix blocks.
    Some((summary.perm.clone(), vec![a.n]))
}

impl HelixLu {
    /// Select on the actual matched structure and use the winning permutation
    /// directly. The ordinary HELIX plan cache remains private to default AMD.
    /// AutoPex requires over 10% less fill and strictly fewer refactor flops
    /// both locally and across all blocks. Both orders retain BTF boundaries
    /// and count each off-block slot once, with no refactor work.
    /// Forced ND applies to any single block, but only to AutoPex-eligible
    /// blocks in a BTF decomposition so small or sparse islands retain AMD.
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

    fn solve_bits(lu: &HelixLu, a: &CscPattern, values: &[f64], exact: &[f64]) -> Vec<u64> {
        let mut rhs = vec![0.; a.n];
        for (j, &x) in exact.iter().enumerate() {
            for s in a.column(j) {
                rhs[a.row_idx[s]] += values[s] * x;
            }
        }
        // The packed serial solve also honors segmented BTF coupling sums.
        let mut data = Vec::new();
        let mut work = vec![0.; a.n];
        let mut serial = vec![0.; a.n];
        lu.pack(&mut data)
            .solve(&data, &rhs, &mut serial, &mut work);
        lu.solve(&mut rhs, &mut work);
        for (i, &x) in rhs.iter().enumerate() {
            assert_eq!(x.to_bits(), serial[i].to_bits(), "row {i}");
            assert!((x - exact[i]).abs() < 1e-13, "row {i}");
        }
        rhs.into_iter().map(f64::to_bits).collect()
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
    fn nonmonotone_matching_preserves_reciprocal_fill_with_unsorted_rows() {
        // Sorted CSC columns describe a singleton and a four-cycle. Matching
        // scrambles the cycle's rows when the coupling to row zero is removed.
        let a = CscPattern {
            n: 5,
            col_ptr: vec![0, 1, 5, 8, 11, 14],
            row_idx: vec![0, 0, 1, 2, 3, 1, 3, 4, 1, 2, 4, 2, 3, 4],
        };
        let matched = [0, 3, 1, 4, 2];
        let block = MatchedBlock::extract(&a, &matched, &[3, 1, 4, 2], &mut [NONE; 5]);
        let b = &block.pattern;
        assert_eq!(&b.row_idx[b.column(0)], &[1, 3, 0]);
        let identity = [0, 1, 2, 3];
        assert!(Graph::symmetric(b, &identity).is_reciprocal(b, &identity));
        // Eliminating the first vertex adds one chord in both directions.
        let fill = symmetric_fill(b, &block.amd, &inverse(&block.amd));
        assert_eq!(fill, 14);
        let reach = symbolic_cost(b, &identity, &block.amd, false);
        assert_eq!(fill, reach.nnz);
        assert_eq!(symbolic_cost(b, &identity, &block.amd, true), reach);
    }

    #[test]
    fn flop_gate_rejects_cheaper_fill_with_more_work() {
        // The second order saves just over 10% of the slots, but its
        // first pivot updates a 2 by 3 rectangle instead of a 1 by 4.
        let a = CscPattern {
            n: 5,
            col_ptr: vec![0, 2, 5, 9, 12, 15],
            row_idx: vec![0, 4, 0, 1, 3, 0, 1, 2, 3, 0, 2, 3, 0, 3, 4],
        };
        let cost = |p: &[usize]| symbolic_cost(&a, &[0, 1, 2, 3, 4], p, false);
        let baseline = cost(&[0, 4, 2, 3, 1]);
        let candidate = cost(&[3, 1, 2, 4, 0]);
        assert_eq!((baseline.nnz, baseline.flops), (19, 25));
        assert_eq!((candidate.nnz, candidate.flops), (17, 26));
        assert!(!candidate.beats(baseline));
        let marginal = cost(&[0, 4, 1, 3, 2]);
        assert_eq!((marginal.nnz, marginal.flops), (18, 22));
        assert!(!candidate.beats(marginal));
        assert!(!cost(&[4, 1, 3, 2, 0]).beats(baseline)); // equal work
        assert!(cost(&[4, 0, 3, 2, 1]).beats(baseline));
    }

    #[test]
    #[cfg(target_pointer_width = "64")]
    fn wide_separator_flops_widen_before_multiplication_and_sum() {
        let mut cost = Cost::default();
        for _ in 0..2 {
            cost.pivot(1 << 31, 1 << 31);
        }
        assert_eq!(cost.flops, (1 << 64) + (1 << 32));
        cost.pivot(1 << 32, 1 << 32);
        assert_eq!(cost.flops, 3 * (1 << 64) + (1 << 33));
    }

    #[test]
    fn interleaved_meshes_ignore_external_edges_in_both_local_orders() {
        let (grid, grid_values) = stamp(&mesh(64, 1, true));
        let identity: Vec<_> = (0..grid.n).collect();
        let (single, order) = select_matched(&grid, &identity, AutoPex);
        assert_eq!(single.chosen, NestedDissection);
        let mut pair = CscPattern {
            n: 2 * grid.n,
            col_ptr: vec![0],
            row_idx: Vec::new(),
        };
        // Even and odd columns are separate meshes. Swap matched rows
        // and couple every odd column to the matched row of column zero.
        let matched: Vec<_> = (0..pair.n).map(|j| j ^ 1).collect();
        let mut values = Vec::new();
        for j in 0..pair.n {
            pair.row_idx.extend(
                grid.column(j / 2)
                    .map(|s| matched[2 * grid.row_idx[s] + j % 2]),
            );
            values.extend_from_slice(&grid_values[grid.column(j / 2)]);
            if j % 2 == 1 {
                pair.row_idx.push(matched[0]);
                values.push(-0.0625);
            }
            pair.col_ptr.push(pair.row_idx.len());
        }
        let factor =
            |policy, workers| HelixLu::factor_with_policy(&pair, &values, workers, policy).unwrap();
        let amd = factor(AmdDefault, 1);
        assert_eq!(amd.stats().nnz_off_block, grid.n);
        assert_eq!(fill(&amd), single.amd_nnz.map(|n| 2 * n + grid.n));
        let nd = factor(NestedDissection, 1);
        let report = nd.ordering_selection();
        assert_eq!(report.chosen, NestedDissection);
        assert_eq!(report.amd_nnz, fill(&amd));
        assert_eq!(report.nd_nnz, fill(&nd));
        assert_eq!(nd.stats().nnz_off_block, grid.n);
        assert_eq!(report.nd_nnz, single.nd_nnz.map(|n| 2 * n + grid.n));
        assert!(report.fill_reduction > 0.1);
        let (order, ends) = order.unwrap();
        assert_eq!(ends, [grid.n]);
        let cost = symbolic_cost(&grid, &identity, &order, true);
        let flops = |lu: &HelixLu| u128::from(lu.symbolic_cost_model().refactor_flops);
        assert_eq!(flops(&nd), 2 * cost.flops);
        assert!(flops(&nd) < flops(&amd));
        eprintln!(
            "coupled meshes {report:?}, flops {} -> {}",
            flops(&amd),
            flops(&nd)
        );
        for side in 0..2 {
            for (k, &j) in order.iter().enumerate() {
                assert_eq!(nd.symbolic.perm[side * grid.n + k], 2 * j + side);
            }
        }

        let exact: Vec<_> = (0..pair.n).map(|i| (i % 37) as f64 / 32. - 0.5).collect();
        let expected = solve_bits(&nd, &pair, &values, &exact);
        for workers in [1, 4, 8] {
            let auto = factor(AutoPex, workers);
            assert_eq!(auto.ordering_selection(), report);
            assert_eq!(auto.symbolic.perm, nd.symbolic.perm);
            assert_eq!(auto.stats().nnz_off_block, grid.n);
            assert_eq!(fill(&auto), report.nd_nnz);
            assert_eq!(flops(&auto), flops(&nd));
            assert_eq!(solve_bits(&auto, &pair, &values, &exact), expected);
        }
    }

    #[test]
    fn dense_couplings_veto_nd_on_global_flops_alone() {
        let (mut a, mut values) = stamp(&mesh(64, 1, true));
        let n = a.n;
        // Each added column already touches every mesh row. A single
        // range adds no coupling slots, but updates every L column again.
        for _ in 0..100 {
            a.row_idx.extend(0..n);
            values.extend(std::iter::repeat_n(-0.0625, n));
            a.row_idx.push(a.n);
            values.push(1.);
            a.n += 1;
            a.col_ptr.push(a.row_idx.len());
        }
        let amd = HelixLu::analyze(&a, &values, 1).unwrap();
        let (nd, forced) =
            HelixLu::analyze_with_ordering(&a, &values, 1, NestedDissection).unwrap();
        assert!(forced.fill_reduction > 0.1);
        let identity: Vec<_> = (0..a.n).collect();
        let single = symbolic_cost(&a, &identity, &nd.symbolic.perm, false);
        assert_eq!(Some(single.nnz), forced.nd_nnz);
        assert!(single.flops > u128::from(amd.symbolic_cost_model().refactor_flops));
        // With the BTF ranges intact these couplings cost no refactor work.
        assert_eq!(nd.plan_metadata().off_block_nnz, 100 * n);
        assert!(nd.symbolic_cost_model().refactor_flops < amd.symbolic_cost_model().refactor_flops);
        let (choice, order) = select_matched(&a, &identity, AutoPex);
        assert_eq!(choice, forced);
        let (perm, ends) = order.unwrap();
        assert_eq!(perm, nd.symbolic.perm);
        assert!(ends.into_iter().eq(n..=a.n));
    }

    #[test]
    fn off_block_slots_do_not_qualify_a_sparse_ring() {
        let mut m = Matrix::new(257);
        m.add(0, 0, 1.);
        for i in 1..=256 {
            let j = 1 + i % 256;
            m.add(i, i, 4.);
            m.add(i, j, -1.);
            m.add(j, i, -1.);
            m.add(0, i, -0.125);
        }
        let (a, _) = stamp(&m);
        assert!(!AutoPex.bypass(&a));
        assert_eq!(a.select_ordering_for_pattern(AutoPex), Default::default());
        assert_eq!(
            a.select_ordering_for_pattern(NestedDissection),
            Default::default()
        );
    }

    #[test]
    fn auto_pex_orders_matched_blocks_independently_and_preserves_solve_bits() {
        let grid = mesh(64, 1, true);
        let mut control = mesh(16, 1, false);
        control.add(0, 2, 0.125);
        let small = mesh(15, 1, true);
        let branch = 1 + grid.dim();
        let mid = branch + 1;
        let tail = mid + control.dim();
        let mut m = Matrix::new(tail + small.dim() + 2);
        for (start, block) in [(1, &grid), (mid, &control), (tail, &small)] {
            for i in 0..block.dim() {
                for &(j, v) in block.row(i) {
                    m.add(start + i, start + j, v);
                }
            }
        }
        // Grounded voltage source, currents controlled by mesh voltages,
        // and two isolated nodes. Matching swaps the source and its branch.
        m.add(0, 0, 0.25);
        m.add(0, branch, 1.);
        m.add(branch, 0, 1.);
        for j in (1..branch).step_by(16) {
            m.add(0, j, -0.0625);
        }
        for j in m.dim() - 2..m.dim() {
            m.add(j, j, 1.);
        }
        let (a, v) = stamp(&m);
        let mut matched: Vec<_> = (0..a.n).collect();
        matched.swap(0, branch);
        let (amd, ends) = super::super::btf_amd(&a, &matched);
        assert_eq!(ends, [1, 2, mid, tail, a.n - 2, a.n - 1, a.n]);
        let (choice, auto) = select_matched(&a, &matched, AutoPex);
        let (auto, auto_ends) = auto.unwrap();
        let (forced, forced_ends) = select_matched(&a, &matched, NestedDissection).1.unwrap();
        assert_eq!(auto_ends, ends);
        assert_eq!(forced_ends, ends);
        assert_eq!(choice.chosen, NestedDissection);
        assert_eq!(a.select_ordering_for_pattern(AutoPex), choice);
        assert_eq!(&auto[..2], &amd[..2]);
        assert_eq!(&auto[mid..], &amd[mid..]);
        assert_eq!(&forced[..mid], &auto[..mid]);
        assert_ne!(&forced[mid..tail], &amd[mid..tail]);
        assert_eq!(&forced[tail..], &amd[tail..]);
        let (isolated, _) = stamp(&grid);
        let identity: Vec<_> = (0..grid.dim()).collect();
        let (mesh_order, _) = select_matched(&isolated, &identity, AutoPex).1.unwrap();
        assert!(auto[2..mid]
            .iter()
            .copied()
            .eq(mesh_order.iter().map(|j| j + 1)));
        let amd_order: Vec<_> = amd[2..mid].iter().map(|j| j - 1).collect();
        let old = symbolic_cost(&isolated, &identity, &amd_order, true);
        let new = symbolic_cost(&isolated, &identity, &mesh_order, true);
        assert!(new.beats(old));

        let mut baseline = HelixLu::analyze(&a, &v, 1).unwrap();
        baseline.factor(&v).unwrap();
        assert_eq!(choice.amd_nnz, fill(&baseline));
        let flops = |lu: &HelixLu| lu.symbolic_cost_model().refactor_flops as u128;
        let exact: Vec<_> = (0..a.n).map(|i| (i % 37) as f64 / 32. - 0.5).collect();
        let solve = |workers| {
            let (mut lu, report) =
                HelixLu::analyze_with_ordering(&a, &v, workers, AutoPex).unwrap();
            assert_eq!(report, choice);
            assert_eq!(lu.symbolic.perm, auto);
            lu.factor(&v).unwrap();
            assert_eq!(lu.stats().repivots, 0);
            assert_eq!(report.nd_nnz, fill(&lu));
            assert_eq!(flops(&baseline) - flops(&lu), old.flops - new.flops);
            assert_eq!(lu.stats().nnz_off_block, baseline.stats().nnz_off_block);
            solve_bits(&lu, &a, &v, &exact)
        };
        let serial = solve(1);
        assert_eq!(serial, solve(4));
        assert_eq!(serial, solve(8));
    }

    #[test]
    fn asymmetric_nd_solves_match_through_pivot_fallback_and_recovery() {
        use crate::sparse_lu::RefactorStatus::Repivoted;

        let mut grid = mesh(16, 1, false);
        grid.add(0, 2, 0.125);
        for coupled in [false, true] {
            let (mut a, mut v) = stamp(&grid);
            if coupled {
                // A dense pair drives the mesh through one off-block slot.
                let n = a.n;
                a.row_idx.extend([0, n, n + 1, n, n + 1]);
                a.col_ptr.extend([v.len() + 3, v.len() + 5]);
                v.extend([-0.125, 4., 1., 1., 4.]);
                a.n += 2;
            }
            let exact: Vec<_> = (0..a.n).map(|i| (i % 37) as f64 / 32. - 0.5).collect();
            let rejected = a.select_ordering_for_pattern(AutoPex);
            assert_eq!(rejected.chosen, AmdDefault);
            let run = |workers| {
                let mut lu =
                    HelixLu::factor_with_policy(&a, &v, workers, NestedDissection).unwrap();
                let report = lu.ordering_selection();
                assert_eq!(report.chosen, NestedDissection);
                assert_eq!(report.nd_nnz, rejected.nd_nnz);
                assert_eq!(report.nd_nnz, fill(&lu));
                assert_eq!(lu.stats().nnz_off_block, usize::from(coupled));
                let initial = solve_bits(&lu, &a, &v, &exact);
                let pivot = a
                    .column(lu.symbolic.perm[0])
                    .find(|&s| a.row_idx[s] == lu.symbolic.row_perm[0])
                    .unwrap();
                let mut changed = v.clone();
                changed[pivot] = 0.;
                assert_eq!(lu.refactor(&changed).unwrap(), Repivoted);
                let pivoted = solve_bits(&lu, &a, &changed, &exact);
                // Keep the pivoted order latched until the next full factor.
                changed[pivot] = -0.25;
                assert_eq!(lu.refactor(&changed).unwrap(), Repivoted);
                assert_eq!(lu.stats().repivots, 1);
                let latched = solve_bits(&lu, &a, &changed, &exact);
                lu.factor(&v).unwrap();
                assert_eq!(fill(&lu), report.nd_nnz);
                assert_eq!(solve_bits(&lu, &a, &v, &exact), initial);
                (initial, pivoted, latched)
            };
            let one = run(1);
            assert_eq!(one, run(4));
            assert_eq!(one, run(8));
        }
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
                (
                    lu.symbolic.perm.clone(),
                    choice.fill_reduction.to_bits(),
                    solve_bits(&lu, &a, &v, &exact),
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
