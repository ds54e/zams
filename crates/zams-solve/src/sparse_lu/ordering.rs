//! Sparse symbolic orderings. All queues break ties by original vertex index.
#![forbid(unsafe_code)]

use super::{inverse, CscPattern, NONE};
use std::cmp::{Ordering, Reverse};
use std::collections::BinaryHeap;

#[path = "nested_dissection.rs"]
mod nested_dissection;
pub use nested_dissection::{NdBlock, NdEliminationSummary};

/// Opt-in ordering for a fixed matched structure.
/// `NestedDissection` and `AutoPex` evaluate the same PEX candidate with
/// smaller leaves and coarse graphs than [`CscPattern::nested_dissection`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum OrderingPolicy {
    #[default]
    AmdDefault,
    NestedDissection,
    AutoPex,
}

impl OrderingPolicy {
    // A matched tree or ring has at most two off-diagonal entries per vertex
    // on average. Bypass even the private HELIX request on this path.
    fn bypass(self, a: &CscPattern) -> bool {
        self == Self::AmdDefault
            || a.n == 0
            || (self == Self::AutoPex && (a.n < 256 || a.row_idx.len() <= a.n.saturating_mul(3)))
    }
}

/// Structural L+U slots, counting the diagonal once and including BTF couplings.
/// Both counts are absent when no comparison was made.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct OrderingSelection {
    pub chosen: OrderingPolicy,
    pub amd_nnz: Option<usize>,
    pub nd_nnz: Option<usize>,
    /// (AMD - ND) / AMD. Zero without a comparison, negative if ND lost.
    pub fill_reduction: f64,
}

/// Work for a full fixed-pivot update and one triangular solve.
/// L and U counts here exclude their diagonals. Each strict U entry
/// updates the strict L column at its row (one multiply and subtract
/// per entry). Normalizing L and solving U each cost one divide per
/// multiplier and pivot respectively. BTF couplings only enter the solve.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SymbolicCostModel {
    pub refactor_flops: u64,
    pub solve_flops: u64,
    /// Ratio of the integer counts, or zero for an empty system.
    pub r_hat: f64,
}

impl SymbolicCostModel {
    pub(super) fn new(n: usize, lower: usize, upper: usize, products: u64) -> Self {
        let refactor_flops = 2 * products + lower as u64;
        let solve_flops = 2 * (lower as u64 + upper as u64) + n as u64;
        Self {
            refactor_flops,
            solve_flops,
            r_hat: refactor_flops as f64 / solve_flops.max(1) as f64,
        }
    }
}

impl CscPattern {
    pub const AMD_DEFAULT: OrderingPolicy = OrderingPolicy::AmdDefault;
    pub const NESTED_DISSECTION: OrderingPolicy = OrderingPolicy::NestedDissection;
    /// Try ND within each BTF block with at least 256 pivots and more than
    /// 3n slots. Require over 10% less fill and fewer refactor flops both
    /// within each selected block and across the full factorization.
    pub const AUTO_PEX: OrderingPolicy = OrderingPolicy::AutoPex;

    /// Use HELIX's structural matching. Invalid or singular CSC falls back to AMD.
    pub fn select_ordering_for_pattern(&self, policy: OrderingPolicy) -> OrderingSelection {
        select_ordering_for_pattern(self, policy)
    }
}

pub fn select_ordering_for_pattern(a: &CscPattern, policy: OrderingPolicy) -> OrderingSelection {
    if policy.bypass(a) || super::check_offsets(a.n, &a.col_ptr, a.row_idx.len()).is_err() {
        return OrderingSelection::default();
    }
    let mut sorted = a.clone();
    for j in 0..a.n {
        let rows = &mut sorted.row_idx[a.column(j)];
        rows.sort_unstable();
        if rows.last().is_some_and(|&i| i >= a.n) || rows.windows(2).any(|p| p[0] == p[1]) {
            return OrderingSelection::default();
        }
    }
    let Ok(matched) = super::match_columns(&sorted) else {
        return OrderingSelection::default();
    };
    nested_dissection::select_matched(a, &matched, policy).0
}

// Each connected reciprocal block has one elimination tree. Each earlier
// pivot reached on the path to the root supplies one U and one L entry.
fn symmetric_fill(a: &CscPattern, perm: &[usize], row: &[usize]) -> usize {
    let mut parent = vec![NONE; a.n];
    let mut seen = vec![NONE; a.n];
    let mut count = a.n;
    for (k, &j) in perm.iter().enumerate() {
        for &i in &a.row_idx[a.column(j)] {
            let mut p = row[i];
            while p < k && seen[p] != k {
                seen[p] = k;
                count += 2;
                if parent[p] == NONE {
                    parent[p] = k;
                }
                p = parent[p];
            }
        }
    }
    count
}

pub(super) fn btf(a: &CscPattern, matched: &[usize]) -> Vec<Vec<usize>> {
    let mut blocks = Vec::new();
    visit_blocks(a, matched, |block| blocks.push(std::mem::take(block)));
    blocks
}

/// Tarjan's stack emits sinks first. A column-to-matched-row edge therefore
/// points into the same block or an earlier block (upper triangular form).
fn visit_blocks(a: &CscPattern, matched: &[usize], mut emit: impl FnMut(&mut Vec<usize>)) {
    let owner = inverse(matched);
    let mut number = vec![NONE; a.n];
    let mut low = vec![0; a.n];
    let mut pending = Vec::new();
    let mut on_stack = vec![false; a.n];
    let mut dfs = Vec::new();
    let mut block = Vec::new();
    let mut time = 0;
    for root in 0..a.n {
        if number[root] != NONE {
            continue;
        }
        dfs.push((root, a.column(root)));
        while let Some((v, edges)) = dfs.last_mut() {
            let v = *v;
            if number[v] == NONE {
                number[v] = time;
                low[v] = time;
                time += 1;
                pending.push(v);
                on_stack[v] = true;
            }
            if let Some(s) = edges.next() {
                let w = owner[a.row_idx[s]];
                if number[w] == NONE {
                    dfs.push((w, a.column(w)));
                } else if on_stack[w] {
                    low[v] = low[v].min(number[w]);
                }
            } else {
                if low[v] == number[v] {
                    block.clear();
                    loop {
                        let w = pending.pop().unwrap();
                        on_stack[w] = false;
                        block.push(w);
                        if w == v {
                            break;
                        }
                    }
                    emit(&mut block);
                }
                dfs.pop();
                if let Some((parent, _)) = dfs.last() {
                    low[*parent] = low[*parent].min(low[v]);
                }
            }
        }
    }
}

type Priority = (usize, usize);

struct DenseLinks {
    start: usize,
    dense_count: usize,
    dense_hash: u64,
}

/// Local to one ordering pass. Keep the row buffers of the largest block
/// even when a smaller block intervenes.
#[derive(Default)]
struct AmdScratch {
    graph: Vec<Vec<usize>>,
    elements: Vec<Vec<usize>>,
    incident: Vec<Vec<usize>>,
    spare: Vec<Vec<usize>>,
    weight: Vec<usize>,
    next: Vec<usize>,
    dense: Vec<usize>,
    dense_links: Vec<DenseLinks>,
    dense_ids: Vec<usize>,
    element_size: Vec<usize>,
    external: Vec<usize>,
    priority: Vec<Priority>,
    marked: Vec<usize>,
    minima: Vec<Key>,
}

fn rows(storage: &mut Vec<Vec<usize>>, n: usize) -> &mut [Vec<usize>] {
    if storage.len() < n {
        storage.resize_with(n, Vec::new);
    }
    // Each pivot drains its edges and incident list. All elements are
    // recycled by the time the last vertex is eliminated.
    debug_assert!(storage[..n].iter().all(Vec::is_empty));
    &mut storage[..n]
}

// Each leaf is one live priority. Propagate a changed minimum only as
// far as it wins. Internal nodes cache the exact (degree, depth, ID) tie.
type Key = (Priority, usize);
const ABSENT: Key = ((NONE, NONE), NONE);

fn build_minima(tree: &mut Vec<Key>, priority: &[Priority], dense: &[usize]) {
    let n = priority.len();
    tree.clear();
    tree.reserve(2 * n);
    tree.resize(n, ABSENT);
    tree.extend(priority.iter().enumerate().map(|(v, &p)| (p, v)));
    for &v in dense {
        tree[n + v] = ABSENT;
    }
    for i in (1..n).rev() {
        tree[i] = tree[2 * i].min(tree[2 * i + 1]);
    }
}

fn update_min(tree: &mut [Key], v: usize, mut key: Key) {
    let mut i = tree.len() / 2 + v;
    while tree[i] != key {
        tree[i] = key;
        if i == 1 {
            break;
        }
        key = key.min(tree[i ^ 1]);
        i /= 2;
    }
}

impl AmdScratch {
    fn dense_limit(n: usize) -> usize {
        (10. * (n as f64).sqrt()) as usize
    }

    /// Symmetrize in local column coordinates, ignoring rows outside the block.
    fn order(
        &mut self,
        a: &CscPattern,
        columns: impl ExactSizeIterator<Item = usize> + Clone,
        matched: &[usize],
        local_row: &[usize],
        order: &mut Vec<usize>,
    ) {
        let n = columns.len();
        // A full path in local coordinates peels both ends at every
        // depth. Require every link, even when columns have repeats.
        if n >= 2048
            && columns.clone().enumerate().all(|(k, j)| {
                let mut linked = k == 0;
                for &row in &a.row_idx[a.column(j)] {
                    let i = local_row[row];
                    if i != NONE && i.abs_diff(k) > 1 {
                        return false;
                    }
                    linked |= i < k;
                }
                linked
            })
        {
            for i in 0..n / 2 {
                order.extend([i, n - 1 - i]);
            }
            if !n.is_multiple_of(2) {
                order.push(n / 2);
            }
            return;
        }
        let graph = rows(&mut self.graph, n);
        let mut off_diagonal = false;
        let mut max_column = 0;
        for (k, j) in columns.enumerate() {
            off_diagonal |= matched[j] != j;
            let start = graph[k].len();
            for &row in &a.row_idx[a.column(j)] {
                let i = local_row[row];
                if i != NONE && i != k {
                    graph[k].push(i);
                    graph[i].push(k);
                }
            }
            max_column = max_column.max(graph[k].len() - start);
        }
        if n <= u64::BITS as usize {
            Self::small_block(graph, order);
            return;
        }

        // Reciprocal stamps contribute only one edge.
        let mut max_degree = 0;
        let mut degree_sum = 0;
        for edges in graph {
            edges.sort_unstable();
            edges.dedup();
            max_degree = max_degree.max(edges.len());
            degree_sum += edges.len();
        }
        // Summing KCL can create dense rows while every column stays sparse.
        // Defer those hubs in quotient AMD just as if the matched rows had
        // been numbered on the diagonal. Keep clique ties for active rails.
        let limit = Self::dense_limit(n);
        let row_hub = max_degree > limit && max_column <= limit;
        if n < 1024 || (off_diagonal && !row_hub && max_degree > 64 && degree_sum >= 6 * n) {
            self.clique_amd(n, order);
        } else {
            self.quotient_amd(n, order);
        }
    }

    // Preserve the historical sum-of-clique-degrees pivot sequence (and
    // solution bits) for small device blocks. One word per neighborhood
    // avoids allocating incident lists or maintaining a priority tree here.
    fn small_block(graph: &mut [Vec<usize>], order: &mut Vec<usize>) {
        let n = graph.len();
        let mut direct = [0u64; 64];
        let mut elements = [0u64; 64];
        let mut degree = [0u32; 64];
        for (j, edges) in graph.iter_mut().enumerate() {
            for i in edges.drain(..) {
                direct[j] |= 1 << i;
            }
            degree[j] = direct[j].count_ones();
        }
        for _ in 0..n {
            let j = (0..n).min_by_key(|&i| degree[i]).unwrap();
            order.push(j);
            let mut peers = direct[j];
            for e in &mut elements[..n] {
                if *e & (1 << j) != 0 {
                    let mut old = std::mem::take(e);
                    peers |= old;
                    let contribution = old.count_ones() - 1;
                    while old != 0 {
                        degree[old.trailing_zeros() as usize] -= contribution;
                        old &= old - 1;
                    }
                }
            }
            degree[j] = u32::MAX;
            peers &= !(1 << j);
            elements[j] = peers;
            while peers != 0 {
                let v = peers.trailing_zeros() as usize;
                peers &= peers - 1;
                degree[v] -= ((direct[v] >> j) & 1) as u32;
                direct[v] &= !(1 << j);
                degree[v] += elements[j].count_ones() - 1;
            }
        }
    }

    /// Each eliminated neighborhood becomes one quotient element. Absorb the
    /// pivot's incident elements. The sum of remaining incident element degrees
    /// bounds the external degree without enumerating fill edges between peers.
    fn clique_amd(&mut self, n: usize, order: &mut Vec<usize>) {
        let Self {
            graph,
            elements,
            incident,
            weight: degree,
            priority,
            next: visited,
            marked,
            minima,
            spare,
            ..
        } = self;
        let graph = &mut graph[..n];
        let elements = rows(elements, n);
        let incident = rows(incident, n);
        degree.clear();
        degree.reserve(n);
        priority.clear();
        priority.reserve(n);
        marked.clear();
        marked.resize(n, NONE);
        // On large blocks prefer independent pivots at equal degree. Otherwise
        // sequential node IDs can put an entire RC run on one dependency path.
        let wide = n >= 2048;
        if wide {
            visited.clear();
            visited.resize(n, NONE);
        }
        let mut stamp = 0;
        for edges in graph.iter() {
            degree.push(edges.len());
            priority.push((edges.len(), 0));
        }
        build_minima(minima, priority, &[]);
        for _ in 0..n {
            let (d, j) = minima[1];
            update_min(minima, j, ABSENT);
            degree[j] = NONE;
            order.push(j);
            let mut peers = spare.pop().unwrap_or_default();
            for v in graph[j].drain(..) {
                if degree[v] != NONE {
                    degree[v] -= 1;
                    marked[v] = j;
                    peers.push(v);
                }
            }
            for e in incident[j].drain(..) {
                let old = &mut elements[e];
                if old.is_empty() {
                    continue;
                }
                let size = old.len();
                for v in old.drain(..) {
                    if degree[v] == NONE {
                        continue;
                    }
                    degree[v] -= size - 1;
                    if marked[v] != j {
                        marked[v] = j;
                        peers.push(v);
                    }
                }
                // Other vertices can still name e. Leave an empty slot there.
                spare.push(std::mem::take(old));
            }
            for &v in &peers {
                if peers.len() > 1 {
                    degree[v] += peers.len() - 1;
                    incident[v].push(j);
                }
            }
            elements[j] = peers;
            for &v in &elements[j] {
                let mut rank = degree[v];
                // Overlapping cliques double-count nearby taps. Count distinct
                // neighbors for sparse rows only, so a global rail is never
                // rescanned for each of its thousands of attached devices.
                if wide && rank <= 32 {
                    graph[v].retain(|&i| degree[i] != NONE);
                    incident[v].retain(|&e| !elements[e].is_empty());
                    stamp += 1;
                    visited[v] = stamp;
                    rank = graph[v]
                        .iter()
                        .chain(incident[v].iter().flat_map(|&e| &elements[e]))
                        .filter(|&&i| std::mem::replace(&mut visited[i], stamp) != stamp)
                        .count();
                }
                let depth = if wide { priority[v].1.max(d.1 + 1) } else { 0 };
                priority[v] = (rank, depth);
                update_min(minima, v, (priority[v], v));
            }
            // Singletons have no incident links and will never be absorbed.
            if elements[j].len() <= 1 {
                elements[j].clear();
                spare.push(std::mem::take(&mut elements[j]));
            }
        }
    }

    // On a tree, AMD always has a leaf available. No pivot introduces a
    // clique, and newly exposed leaves have the next dependency depth.
    // Use the output suffix as the queue, preserving the (depth, ID) ties
    // of wide blocks without allocating the quotient graph or priority tree.
    fn peel_tree(graph: &[Vec<usize>], degree: &mut [usize], order: &mut Vec<usize>) -> bool {
        let start = order.len();
        for (j, edges) in graph.iter().enumerate() {
            degree[j] = edges.len();
            if edges.len() == 1 {
                order.push(j);
            }
        }
        let mut first = start;
        while first < order.len() {
            let end = order.len();
            for k in first..end {
                let j = order[k];
                degree[j] = 0;
                for &v in &graph[j] {
                    if degree[v] != 0 {
                        degree[v] -= 1;
                        if degree[v] == 1 {
                            order.push(v);
                        }
                    }
                }
            }
            order[end..].sort_unstable();
            first = end;
        }
        // Global AMD can see disconnected graphs. An edge count of n-1
        // alone cannot rule out a cyclic component. Leave all edges intact
        // for ordinary AMD if peeling stalled.
        if order.len() - start != graph.len() {
            order.truncate(start);
            return false;
        }
        true
    }

    /// Amestoy-Davis-Duff approximate minimum degree on the quotient graph.
    /// A live principal variable represents a circular list of original columns.
    /// An element stores the total weight of its live principals, so neither
    /// merging twins nor counting external degrees requires expanding a clique.
    fn quotient_amd(&mut self, n: usize, order: &mut Vec<usize>) {
        let Self {
            graph,
            elements,
            incident,
            weight,
            next,
            dense,
            dense_links,
            dense_ids,
            element_size,
            external,
            priority,
            marked,
            minima,
            spare,
        } = self;
        let graph = &mut graph[..n];
        weight.clear();
        weight.resize(n, 1);
        // On large blocks prefer independent pivots at equal degree. Otherwise
        // sequential node IDs can put an entire RC run on one dependency path.
        let wide = n >= 2048;

        // Remove dense rows from BOTH sides of the graph. Merely assigning
        // a high priority would still rescan a supply rail at every tap.
        let limit = Self::dense_limit(n);
        dense.clear();
        let mut degree_sum = 0;
        for (j, edges) in graph.iter_mut().enumerate() {
            degree_sum += edges.len();
            if edges.len() > limit {
                dense.push(j);
                weight[j] = 0;
                edges.clear();
            }
        }
        if wide && dense.is_empty() && degree_sum == 2 * (n - 1) {
            if Self::peel_tree(graph, weight, order) {
                graph.iter_mut().for_each(Vec::clear);
                return;
            }
            weight.fill(1);
        }

        let elements = rows(elements, n);
        let incident = rows(incident, n);
        next.clear();
        next.extend(0..n);
        element_size.resize(n, 0);
        external.resize(n, 0);
        priority.clear();
        priority.reserve(n);
        marked.clear();
        marked.resize(n, NONE);
        let mut remaining = n - dense.len();
        dense_links.clear();
        dense_ids.clear();
        for edges in graph.iter_mut() {
            if !dense.is_empty() {
                let start = dense_ids.len();
                let mut dense_hash = 0u64;
                edges.retain(|&i| {
                    if weight[i] != 0 {
                        return true;
                    }
                    dense_ids.push(i);
                    dense_hash = dense_hash.wrapping_mul(0x100000001b3) ^ i as u64;
                    false
                });
                dense_links.push(DenseLinks {
                    start,
                    dense_count: dense_ids.len() - start,
                    dense_hash,
                });
            }
            priority.push((edges.len(), 0));
        }
        build_minima(minima, priority, dense);

        // Deferred rails remain neighbors for the entire elimination. Use
        // their sorted IDs to resolve hash collisions before merging twins.
        let dense_key = |v: usize| {
            dense_links.get(v).map(|links| {
                let start = links.start;
                (
                    links.dense_count,
                    links.dense_hash,
                    &dense_ids[start..start + links.dense_count],
                )
            })
        };
        while remaining != 0 {
            let (d, j) = minima[1];
            update_min(minima, j, ABSENT);
            let pivot = std::mem::take(&mut weight[j]);
            remaining -= pivot;
            let start = order.len();
            let mut member = j;
            for _ in 0..pivot {
                order.push(member);
                member = next[member];
            }
            order[start..].sort_unstable();

            // Form L_p once, consuming the old elements incident on p.
            let mut peers = spare.pop().unwrap_or_default();
            let mut size = 0;
            let mut add = |v: usize| {
                if weight[v] != 0 && marked[v] != j {
                    marked[v] = j;
                    peers.push(v);
                    size += weight[v];
                }
            };
            graph[j].drain(..).for_each(&mut add);
            for e in incident[j].drain(..) {
                if !elements[e].is_empty() {
                    elements[e].drain(..).for_each(&mut add);
                    spare.push(std::mem::take(&mut elements[e]));
                }
            }

            // First scan: subtract each member of L_e intersect L_p exactly
            // once. Element IDs are eliminated columns, disjoint from peers,
            // so they can share the pivot stamp with the membership test.
            for &v in &peers {
                for &e in &incident[v] {
                    if elements[e].is_empty() {
                        continue;
                    }
                    if marked[e] != j {
                        marked[e] = j;
                        external[e] = element_size[e];
                    }
                    external[e] -= weight[v];
                }
            }

            // Second scan: sum |L_e \ L_p| and direct neighbors outside L_p.
            // Absorb every subset of L_p, even if p did not touch it directly.
            for &v in &peers {
                let mut outside = 0;
                incident[v].retain(|&e| {
                    if elements[e].is_empty() {
                        return false;
                    }
                    if external[e] == 0 {
                        elements[e].clear();
                        spare.push(std::mem::take(&mut elements[e]));
                        return false;
                    }
                    outside += external[e];
                    true
                });
                graph[v].retain(|&i| {
                    if weight[i] == 0 || marked[i] == j {
                        return false;
                    }
                    outside += weight[i];
                    true
                });
                let depth = if wide { priority[v].1.max(d.1 + 1) } else { 0 };
                // The old external degree included every column of p.
                priority[v] = (outside.min(priority[v].0 - pivot), depth);
            }

            // All peers are adjacent through p. Identical residual lists
            // therefore identify indistinguishable variables. Direct edges
            // stay sorted and incident lists follow element creation order.
            peers.sort_unstable_by_key(|&v| (&graph[v], &incident[v], dense_key(v), v));
            let mut principal = NONE;
            peers.retain(|&v| {
                let u = principal;
                if u == NONE
                    || graph[u] != graph[v]
                    || incident[u] != incident[v]
                    || dense_key(u) != dense_key(v)
                {
                    principal = v;
                    return true;
                }
                // Every surviving element containing v already contains u.
                // Leave a zero-weight alias in those lists until absorption.
                update_min(minima, v, ABSENT);
                weight[u] += std::mem::take(&mut weight[v]);
                next.swap(u, v);
                priority[u].0 = priority[u].0.min(priority[v].0);
                priority[u].1 = priority[u].1.max(priority[v].1);
                graph[v].clear();
                incident[v].clear();
                false
            });
            for &v in &peers {
                priority[v].0 = priority[v].0.min(remaining - size) + size - weight[v];
                update_min(minima, v, (priority[v], v));
                if peers.len() > 1 {
                    incident[v].push(j);
                }
            }
            if peers.len() > 1 {
                element_size[j] = size;
                elements[j] = peers;
            } else {
                peers.clear();
                spare.push(peers);
            }
        }
        order.extend_from_slice(dense);
    }
}

pub(crate) fn amd(a: &CscPattern, matched: &[usize]) -> Vec<usize> {
    let mut order = Vec::with_capacity(a.n);
    AmdScratch::default().order(a, 0..a.n, matched, &inverse(matched), &mut order);
    order
}

/// Order each diagonal block independently, excluding inter-block couplings
/// from the AMD degrees. Return the exclusive block ends in pivot order.
pub(super) fn btf_amd(a: &CscPattern, matched: &[usize]) -> (Vec<usize>, Vec<usize>) {
    if let Some(order) = nested_dissection::requested_order(a, matched) {
        return order;
    }
    let mut scratch = AmdScratch::default();
    let mut perm = Vec::with_capacity(a.n);
    let mut ends = Vec::new();
    let mut local_row = vec![NONE; a.n];
    visit_blocks(a, matched, |block| {
        if block.len() == 1 {
            perm.push(block[0]);
        } else {
            // Local index ties must follow the original column indices.
            block.sort_unstable();
            for (k, &j) in block.iter().enumerate() {
                local_row[matched[j]] = k;
            }
            let start = perm.len();
            scratch.order(a, block.iter().copied(), matched, &local_row, &mut perm);
            for j in &mut perm[start..] {
                *j = block[*j];
            }
            for &j in block.iter() {
                local_row[matched[j]] = NONE;
            }
        }
        ends.push(perm.len());
    });
    (perm, ends)
}

#[derive(Clone, Copy, PartialEq)]
struct Distance(f64, usize);
impl Eq for Distance {}
impl Ord for Distance {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0.total_cmp(&other.0).then(self.1.cmp(&other.1))
    }
}
impl PartialOrd for Distance {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[derive(Default)]
pub(super) struct Assignment {
    pub rows: Vec<usize>,
    pub row_scale: Vec<f64>,
    pub col_scale: Vec<f64>,
}

#[derive(Default)]
pub(super) struct MatchingScratch {
    pub assignment: Assignment,
    maxima: Vec<f64>,
    costs: Vec<f64>,
    owner: Vec<usize>,
    dist: Vec<f64>,
    parent: Vec<usize>,
    touched: Vec<usize>,
    queue: BinaryHeap<Reverse<Distance>>,
    scanned: Vec<usize>,
    #[cfg(test)]
    search_edges: usize,
}

// Clamp only when the dual itself exceeds the representable scale range.
pub(super) fn dual_scale(log: f64) -> f64 {
    log.clamp(f64::MIN_POSITIVE.ln(), f64::MAX.ln()).exp()
}

/// Maximum-product assignment (MC64 job 5 objective). Column normalization
/// makes the initial costs nonnegative. Dual feasibility is maintained by
/// shortest augmenting paths on the alternating graph. Zero entries are
/// structural slots but cannot be part of a numeric matching.
pub(super) fn weighted(a: &CscPattern, values: &[f64]) -> Option<Assignment> {
    let mut scratch = MatchingScratch::default();
    assign::<true>(a, values, &mut scratch, true)?;
    Some(scratch.assignment)
}

pub(super) fn weighted_into(
    a: &CscPattern,
    values: &[f64],
    scratch: &mut MatchingScratch,
) -> Option<()> {
    // A later bias can lose diagonal dominance. Warm the general matching
    // buffers on the first solve so switching paths does not allocate.
    // The parent array is sized last among the per-row buffers.
    let ready = scratch.parent.len() >= a.n && scratch.costs.capacity() >= values.len();
    assign::<true>(a, values, scratch, ready)
}

fn assign<const EARLY_EXIT: bool>(
    a: &CscPattern,
    values: &[f64],
    scratch: &mut MatchingScratch,
    allow_diagonal: bool,
) -> Option<()> {
    let n = a.n;
    let MatchingScratch {
        assignment:
            Assignment {
                rows,
                row_scale: v,
                col_scale: u,
            },
        maxima,
        costs,
        owner,
        dist,
        parent,
        touched,
        queue,
        scanned,
        #[cfg(test)]
        search_edges,
    } = scratch;
    if values.len() != a.row_idx.len() {
        return None;
    }
    // If every diagonal attains its column maximum, every row minimum
    // cost is zero and the diagonal wins all greedy ties. Keep the same
    // log/exp scaling (including clamping) without building a cost matrix.
    u.clear();
    u.reserve(n);
    let diagonal_max = |j| {
        let mut max = 0_f64;
        let mut diag = 0.;
        for s in a.column(j) {
            let x = values[s].abs();
            if !x.is_finite() {
                return false;
            }
            max = max.max(x);
            if a.row_idx[s] == j {
                diag = x;
            }
        }
        if diag == 0. || diag != max {
            return false;
        }
        u.push(dual_scale(0. - max.ln()));
        true
    };
    if allow_diagonal && (0..n).all(diagonal_max) {
        rows.clear();
        rows.extend(0..n);
        v.clear();
        v.resize(n, 1.);
        return Some(());
    }
    maxima.clear();
    maxima.reserve(n);
    costs.clear();
    costs.reserve(values.len());
    u.clear();
    u.resize(n, 0.);
    v.clear();
    v.resize(n, f64::INFINITY);
    for j in 0..n {
        let max = values[a.column(j)]
            .iter()
            .map(|x| x.abs())
            .fold(0., f64::max);
        if max == 0. || !max.is_finite() {
            return None;
        }
        let log = max.ln();
        maxima.push(log);
        for s in a.column(j) {
            if !values[s].is_finite() {
                return None;
            }
            let cost = log - values[s].abs().ln();
            v[a.row_idx[s]] = v[a.row_idx[s]].min(cost);
            costs.push(cost);
        }
    }
    if !v.iter().all(|x| x.is_finite()) {
        return None;
    }
    rows.clear();
    rows.resize(n, NONE);
    owner.clear();
    owner.resize(n, NONE);
    for j in 0..n {
        // Prefer an original diagonal on ties.
        let s = a
            .column(j)
            .filter(|&s| {
                let i = a.row_idx[s];
                owner[i] == NONE && costs[s] == v[i]
            })
            .min_by_key(|&s| (a.row_idx[s] != j, a.row_idx[s]));
        if let Some(s) = s {
            rows[j] = a.row_idx[s];
            owner[rows[j]] = j;
        }
    }
    // An unsuccessful augmenting path may leave partially explored rows.
    dist.clear();
    dist.resize(n, f64::INFINITY);
    parent.resize(n, NONE); // Written whenever a distance becomes finite.
    touched.clear();
    queue.clear();
    scanned.clear();
    let mut first_free = 0;
    for root in 0..n {
        if rows[root] != NONE {
            continue;
        }
        // An unmatched root guarantees a free row. Augmenting only removes
        // rows from the free set, so this cursor advances at most n times.
        while EARLY_EXIT && owner[first_free] != NONE {
            first_free += 1;
        }
        let (mut col, mut length) = (root, 0.);
        let free = 'search: loop {
            for s in a.column(col) {
                #[cfg(test)]
                {
                    *search_edges += 1;
                }
                let i = a.row_idx[s];
                let alt = length + (costs[s] - u[col] - v[i]).max(0.);
                if alt < dist[i] {
                    if dist[i].is_infinite() {
                        touched.push(i);
                    }
                    dist[i] = alt;
                    parent[i] = col;
                    // Distances start at +0 and add nonnegative costs. No
                    // free row can win this tie, and skipped dual deltas are zero.
                    if EARLY_EXIT && i == first_free && alt == 0. {
                        length = 0.;
                        break 'search i;
                    }
                    queue.push(Reverse(Distance(alt, i)));
                }
            }
            let (d, i) = loop {
                let Reverse(Distance(d, i)) = queue.pop()?;
                if d == dist[i] {
                    break (d, i);
                }
            };
            length = d;
            if owner[i] == NONE {
                break i;
            }
            scanned.push(i);
            col = owner[i];
        };
        u[root] += length;
        for i in scanned.drain(..) {
            let delta = length - dist[i];
            u[owner[i]] += delta;
            v[i] -= delta;
        }
        let mut i = free;
        loop {
            let j = parent[i];
            owner[i] = j;
            i = std::mem::replace(&mut rows[j], i);
            if j == root {
                break;
            }
        }
        queue.clear();
        for i in touched.drain(..) {
            dist[i] = f64::INFINITY;
        }
    }
    // Complementary slackness makes each matched scaled magnitude one.
    for scale in v {
        *scale = dual_scale(*scale);
    }
    for (scale, &max) in u.iter_mut().zip(maxima.iter()) {
        *scale = dual_scale(*scale - max);
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn priority_tree_tracks_ties_and_removals_on_uneven_levels() {
        let mut tree = Vec::new();
        for n in [65, 1024, 117, 2049] {
            build_minima(&mut tree, &vec![(2, 0); n], &[0]);
            for i in 1..n {
                let v = n - i;
                update_min(&mut tree, v, ((i % 5, i % 3), v));
                assert_eq!(tree[1], *tree[n..].iter().min().unwrap());
            }
            for _ in 1..n {
                let (_, v) = tree[1];
                update_min(&mut tree, v, ABSENT);
                assert_eq!(tree[1], *tree[n..].iter().min().unwrap());
            }
            assert_eq!(tree[1], ABSENT);
        }
    }

    #[test]
    fn passive_grid_order_switches_from_clique_to_quotient_at_1024() {
        for (width, height) in [(13, 5), (15, 7), (32, 16), (33, 31), (32, 32), (64, 32)] {
            let n = width * height;
            let mut graph = vec![Vec::new(); n];
            for j in 0..n {
                for (coordinate, stride) in [(j % width, 1), (j / width, width)] {
                    if coordinate > 0 {
                        graph[j].push(j - stride);
                        graph[j - stride].push(j);
                    }
                }
            }
            // Unit conductances and a unit shunt give a diagonal matching.
            let mut a = CscPattern {
                n,
                col_ptr: vec![0],
                row_idx: Vec::new(),
            };
            let mut values = Vec::new();
            for (j, edges) in graph.iter_mut().enumerate() {
                edges.sort_unstable();
                a.row_idx.extend_from_slice(edges);
                values.resize(a.row_idx.len(), -1.);
                a.row_idx.push(j);
                values.push((edges.len() + 1) as f64);
                a.col_ptr.push(values.len());
            }

            let mut reference = AmdScratch {
                graph,
                ..Default::default()
            };
            let mut expected = Vec::new();
            if n < 1024 {
                reference.clique_amd(n, &mut expected);
            } else {
                reference.quotient_amd(n, &mut expected);
            }
            let solve = |workers| {
                let mut lu = crate::sparse_lu::HelixLu::analyze(&a, &values, workers).unwrap();
                assert_eq!(lu.symbolic.perm, expected, "{n} rows, {workers} workers");
                lu.factor(&values).unwrap();
                let mut rhs = vec![-0.; n];
                let mut work = vec![0.; n];
                lu.solve(&mut rhs, &mut work);
                assert!(rhs.iter().all(|x| x.to_bits() == (-0_f64).to_bits()));
                rhs[0] = 1.;
                lu.solve(&mut rhs, &mut work);
                assert!(rhs.iter().all(|x| x.is_finite() && *x > 0.));
                rhs.into_iter().map(f64::to_bits).collect::<Vec<_>>()
            };
            assert_eq!(solve(1), solve(20), "{n} rows: 0 ULP required");
        }
    }

    #[test]
    fn active_mna_hub_uses_clique_order_only_above_both_cutoffs() {
        // A floating voltage source (branch 1) couples supply 0 to tap 2.
        // Matching swaps 0 and 1, making both hubs of the tap ring. Five
        // transconductance stamps bring the deduplicated degree sum to 6n.
        for (n, controls) in [(65, 5), (66, 4), (66, 5), (2048, 4), (2048, 5)] {
            let mut a = CscPattern {
                n,
                col_ptr: vec![0],
                row_idx: Vec::new(),
            };
            let mut values = Vec::new();
            for j in 0..n {
                let mut stamp = |i, x| {
                    a.row_idx.push(i);
                    values.push(x);
                };
                match j {
                    0 => {
                        stamp(0, (n - 2) as f64 / 4096.);
                        stamp(1, 1.);
                        for i in 2..n {
                            stamp(i, -1. / 4096.);
                        }
                    }
                    1 => {
                        stamp(0, 1.);
                        stamp(2, -1.);
                    }
                    _ => {
                        stamp(0, -1. / 4096.);
                        if j == 2 {
                            stamp(1, -1.);
                        }
                        stamp(j, 4.);
                        stamp(if j == 2 { n - 1 } else { j - 1 }, -1.);
                        stamp(if j == n - 1 { 2 } else { j + 1 }, -1.);
                        if j < 2 + controls {
                            stamp(j + 8, 0.25);
                        }
                    }
                }
                a.col_ptr.push(values.len());
            }
            let matched = weighted(&a, &values).unwrap().rows;
            assert!(matched.iter().copied().eq([1, 0].into_iter().chain(2..n)));
            let (active, ends) = btf_amd(&a, &matched);
            assert_eq!(ends, [n]);
            let solve = |workers| {
                let mut lu = crate::sparse_lu::HelixLu::analyze(&a, &values, workers).unwrap();
                lu.factor(&values).unwrap();
                let mut x = vec![-0.; n];
                x[1] = 1.;
                lu.solve(&mut x, &mut vec![0.; n]);
                assert!(x.iter().all(|v| v.is_finite()));
                assert!((x[0] - x[2] - 1.).abs() < 1e-12);
                x.into_iter().map(f64::to_bits).collect::<Vec<_>>()
            };
            assert_eq!(solve(1), solve(20));

            // Applying the matching up front removes the off-diagonal
            // columns. Only a large, sufficiently dense hub changes route.
            for row in &mut a.row_idx {
                *row = matched[*row];
            }
            let (passive, _) = btf_amd(&a, &(0..n).collect::<Vec<_>>());
            if n > 65 && controls == 5 {
                // Historical clique pivots, including the wide-block tie rule.
                assert_eq!(&active[..4], &[7, 9, 15, 17]);
                assert_eq!(active[n - 1], 13);
            }
            if n >= 1024 && controls == 5 {
                assert_ne!(active, passive);
            } else {
                assert_eq!(active, passive);
            }
        }
    }

    #[test]
    fn rc_twins_require_identical_dense_rails() {
        let mut scratch = AmdScratch::default();
        scratch.graph.resize_with(400, Vec::new);
        let mut connect = |i: usize, j: usize| {
            scratch.graph[i].push(j);
            scratch.graph[j].push(i);
        };
        // After pivot 0, the three peers differ only in their rail.
        for i in 0..4 {
            for j in i + 1..4 {
                connect(i, j);
            }
        }
        connect(1, 4);
        connect(2, 5);
        connect(3, 4);
        for i in 6..400 {
            connect(4, i);
            connect(5, i);
        }
        let mut order = Vec::new();
        scratch.quotient_amd(400, &mut order);
        assert_eq!(scratch.dense, [4, 5]);
        assert_eq!(&scratch.next[1..4], &[3, 2, 1]);
    }

    #[test]
    fn wide_tree_peels_by_depth_and_recovers_from_a_disconnected_cycle() {
        let n = 4095;
        let identity: Vec<_> = (0..n).collect();
        let mut scratch = AmdScratch::default();
        let mut order = vec![n];
        for cyclic in [false, true, false] {
            order.truncate(1);
            let mut a = CscPattern {
                n,
                col_ptr: vec![0],
                row_idx: Vec::new(),
            };
            for j in 0..n {
                // Replace the final leaf edge with a sibling link to
                // preserve the edge count while creating a triangle.
                if j > 0 && !(cyclic && j == n - 1) {
                    a.row_idx.push((j - 1) / 2);
                }
                if cyclic && j == 2 {
                    a.row_idx.push(1);
                }
                a.row_idx.push(j);
                a.col_ptr.push(a.row_idx.len());
            }
            let fresh = scratch.elements.is_empty();
            scratch.order(&a, 0..n, &identity, &identity, &mut order);
            // Peeling returns before either AMD algorithm allocates elements.
            assert_eq!(scratch.elements.is_empty(), fresh && !cyclic);
            assert_eq!(order[0], n);
            if cyclic {
                assert_eq!(order[1], n - 1);
                order[1..].sort_unstable();
                assert!(order[1..].iter().copied().eq(0..n));
            } else {
                let expected = (0..12).rev().flat_map(|d| (1 << d) - 1..(2 << d) - 1);
                assert!(order[1..].iter().copied().eq(expected));
            }
        }
    }

    #[test]
    fn rc_overlap_counts_supervariable_weight_and_absorbs_subsets() {
        let mut scratch = AmdScratch::default();
        for subset in [false, true] {
            // Eliminating 0 creates {2,3,4}, with 2 and 3 indistinguishable.
            // Pivot 1 sees either two or all three of those columns.
            scratch.graph.resize_with(10, Vec::new);
            let mut connect = |i: usize, j: usize| {
                scratch.graph[i].push(j);
                scratch.graph[j].push(i);
            };
            for v in [2, 3] {
                for w in [0, 1, 6, 7] {
                    connect(v, w);
                }
            }
            connect(0, 4);
            connect(1, 5);
            if subset {
                connect(1, 4);
            }
            for i in 4..10 {
                for j in i + 1..10 {
                    connect(i, j);
                }
            }
            let mut order = Vec::new();
            scratch.quotient_amd(10, &mut order);
            assert_eq!(&order[..4], &[0, 1, 2, 3]);
            assert_eq!(scratch.next[2], 3);
            assert_eq!(scratch.next[3], 2);
            assert_eq!(scratch.element_size[0], 3);
            assert_eq!(scratch.external[0], usize::from(!subset));
            assert_eq!(scratch.priority[2].0, 4); // {4,5,6,7}
            order.sort_unstable();
            assert!(order.into_iter().eq(0..10));
        }
    }

    #[test]
    fn rc_dense_cutoff_is_strict_and_local_to_the_block() {
        let mut scratch = AmdScratch::default();
        for degree in [201, 200] {
            scratch.graph.resize_with(400, Vec::new);
            for v in 1..=degree {
                scratch.graph[0].push(v);
                scratch.graph[v].push(0);
            }
            let mut order = Vec::new();
            scratch.quotient_amd(400, &mut order);
            if degree == 201 {
                assert_eq!(scratch.dense, [0]);
                assert!(order.into_iter().eq((1..400).chain([0])));
            } else {
                assert!(scratch.dense.is_empty());
                assert_eq!(order[0], 201);
            }
        }
    }

    #[test]
    fn degree_ties_expose_independent_pivots_on_a_supply_ring() {
        let n = 4096;
        let mut graph = vec![vec![]; n + 1];
        for i in 1..=n {
            graph[0].push(i);
            graph[i] = vec![0, if i == 1 { n } else { i - 1 }, i % n + 1];
        }
        let mut scratch = AmdScratch {
            graph,
            ..Default::default()
        };
        let mut order = Vec::new();
        scratch.quotient_amd(n + 1, &mut order);
        // Even though the rail has the lowest ID, first eliminate an
        // independent half-ring, then an independent quarter-ring.
        assert!(order[..n / 2].iter().copied().eq((1..n).step_by(2)));
        assert!(order[n / 2..3 * n / 4]
            .iter()
            .copied()
            .eq((2..n).step_by(4)));
    }

    // Keep the original heap search as the reference, with both shortcuts off.
    fn check_assignment(a: &CscPattern, values: &[f64], scratch: &mut MatchingScratch) -> usize {
        let mut reference = MatchingScratch::default();
        assign::<false>(a, values, &mut reference, false).unwrap();
        weighted_into(a, values, scratch).unwrap();
        let got = &scratch.assignment;
        let expected = reference.assignment;
        assert_eq!(got.rows, expected.rows);
        for (actual, want) in [
            (&got.col_scale, &expected.col_scale),
            (&got.row_scale, &expected.row_scale),
        ] {
            assert_eq!(actual.len(), want.len());
            for (x, y) in actual.iter().zip(want) {
                assert_eq!(x.to_bits(), y.to_bits());
            }
        }
        assert!(
            scratch.queue.is_empty() && scratch.scanned.is_empty() && scratch.touched.is_empty()
        );
        assert!(scratch.dist.iter().all(|d| d.is_infinite()));
        reference.search_edges
    }

    #[test]
    fn zero_distance_stops_rescanning_inductor_ladder_prefixes() {
        for stages in [1000, 4000] {
            // Grounded voltage source, alternating 1-ohm resistors and
            // inductors at DC, then a resistively terminated output.
            let n = 3 * stages;
            let mut a = CscPattern {
                n,
                col_ptr: vec![0],
                row_idx: Vec::new(),
            };
            let mut values = Vec::new();
            let mut column = |entries: &[(usize, f64)]| {
                for &(row, value) in entries {
                    a.row_idx.push(row);
                    values.push(value);
                }
                a.col_ptr.push(values.len());
            };
            column(&[(0, 1.), (1, 1.), (2, -1.)]);
            column(&[(0, 1.)]);
            for k in 1..stages {
                let i = 3 * k;
                column(&[(i - 3, -1.), (i - 1, 1.), (i + 1, 1.)]);
                column(&[(i, 1.), (i + 1, -1.), (i + 2, -1.)]);
                column(&[(i - 1, 1.), (i, -1.), (i + 1, -0.)]);
            }
            column(&[(n - 3, -1.), (n - 1, 2.)]);
            let mut scratch = MatchingScratch::default();
            let full = check_assignment(&a, &values, &mut scratch);
            assert!(full >= 4 * stages * stages);
            assert!(scratch.search_edges <= 6 * stages);
        }
    }

    #[test]
    fn zero_distance_preserves_free_ties_and_nonzero_duals_after_failure() {
        let a = CscPattern {
            n: 4,
            col_ptr: vec![0, 4, 8, 12, 16],
            row_idx: [0, 1, 2, 3].repeat(4),
        };
        let mut scratch = MatchingScratch::default();
        // Column 0 exposes free row 3 before column 1 exposes row 2 at
        // the same distance. Neither sign of a zero stamp is a usable edge.
        let tied = [
            2., -0., 0., -2., -0., -4., 4., 0., 1., -1., -0., 0., 0.5, -0.5, 0., -0.,
        ];
        check_assignment(&a, &tied, &mut scratch);
        assert_eq!(scratch.assignment.rows, [3, 2, 1, 0]);
        // Two columns compete for row 0. Leave an unfinished search behind.
        let singular = [
            1., 0., 0., 0., 1., 0., 0., 0., 0., 1., 1., 0., 0., 0., 0., 1.,
        ];
        assert!(weighted_into(&a, &singular, &mut scratch).is_none());
        // Row 2 is first reached at ln(8), then improved to ln(2).
        let positive = [
            1., 0., 0.125, -0., 0., 1., 1., 0., 1., 0.5, 0., 0., 0., 0., 0., 1.,
        ];
        check_assignment(&a, &positive, &mut scratch);
        assert_eq!(scratch.assignment.rows, [0, 2, 1, 3]);
        check_assignment(&a, &tied, &mut scratch);
    }

    #[test]
    fn matching_reuses_numeric_and_path_buffers_after_failed_trial() {
        let a = CscPattern {
            n: 3,
            col_ptr: vec![0, 3, 6, 9],
            row_idx: [0, 1, 2].repeat(3),
        };
        // The second column must displace the first from row zero.
        let mut values = [1., 1., 0., 1., 0., 0., 0., 0., 1.];
        let mut scratch = MatchingScratch::default();
        weighted_into(&a, &values, &mut scratch).unwrap();
        let buffers = |s: &MatchingScratch| {
            (
                s.maxima.as_ptr(),
                s.costs.as_ptr(),
                s.owner.as_ptr(),
                s.dist.as_ptr(),
                s.parent.as_ptr(),
                s.touched.as_ptr(),
                s.queue.as_slice().as_ptr(),
                s.scanned.as_ptr(),
            )
        };
        let original = buffers(&scratch);
        let diagonal = [1., 1., 0., 0., -3., 0., 0., 0., 1.];
        weighted_into(&a, &diagonal, &mut scratch).unwrap();
        assert_eq!(scratch.assignment.rows, [0, 1, 2]);
        let mut invalid = diagonal;
        invalid[1] = f64::NAN;
        assert!(weighted_into(&a, &invalid, &mut scratch).is_none());
        // All rows remain live but the first two columns now compete for
        // one row. Retrying must discard the unfinished alternating path.
        let singular = [1., 0., 0., 1., 0., 0., 0., 1., 1.];
        assert!(weighted_into(&a, &singular, &mut scratch).is_none());
        for k in [0.75, 2., 1.] {
            values[1] = k;
            weighted_into(&a, &values, &mut scratch).unwrap();
            assert_eq!(buffers(&scratch), original);
            let fresh = weighted(&a, &values).unwrap();
            let m = &scratch.assignment;
            assert_eq!(m.rows, [1, 0, 2]);
            for (x, y) in m
                .row_scale
                .iter()
                .chain(&m.col_scale)
                .zip(fresh.row_scale.iter().chain(&fresh.col_scale))
            {
                assert_eq!(x.to_bits(), y.to_bits());
            }
        }
    }

    #[test]
    fn weighted_matching_maximizes_product_and_scales_both_axes() {
        let a = CscPattern {
            n: 4,
            col_ptr: vec![0, 4, 8, 12, 16],
            row_idx: (0..4).cycle().take(16).collect(),
        };
        let mut seed = 12u64;
        for _ in 0..256 {
            let values: Vec<_> = (0..16)
                .map(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    2f64.powi((seed >> 58) as i32 - 32)
                })
                .collect();
            let m = weighted(&a, &values).unwrap();
            let product = |p: &[usize]| {
                p.iter()
                    .enumerate()
                    .map(|(j, &i)| values[j * 4 + i])
                    .product::<f64>()
            };
            for i in 0..4 {
                for j in 0..4 {
                    for k in 0..4 {
                        if i == j || i == k || j == k {
                            continue;
                        }
                        assert!(product(&m.rows) >= product(&[i, j, k, 6 - i - j - k]));
                    }
                }
            }
            for (j, &r) in m.rows.iter().enumerate() {
                assert!((values[j * 4 + r] * m.row_scale[r] * m.col_scale[j] - 1.).abs() < 1e-12);
                for i in 0..4 {
                    assert!(values[j * 4 + i] * m.row_scale[i] * m.col_scale[j] <= 1. + 1e-12);
                }
            }
        }
    }

    #[test]
    fn tarjan_handles_a_deep_directed_path() {
        let n = 50_000;
        let mut a = CscPattern {
            n,
            col_ptr: vec![0],
            row_idx: Vec::new(),
        };
        for j in 0..n {
            a.row_idx.push(j);
            if j + 1 < n {
                a.row_idx.push(j + 1);
            }
            a.col_ptr.push(a.row_idx.len());
        }
        let blocks = btf(&a, &(0..n).collect::<Vec<_>>());
        assert_eq!(blocks.len(), n);
        assert!(blocks
            .into_iter()
            .enumerate()
            .all(|(i, b)| b == [n - 1 - i]));
    }
}
