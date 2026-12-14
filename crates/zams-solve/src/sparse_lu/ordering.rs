//! Sparse symbolic orderings. All queues break ties by original vertex index.
use super::{inverse, CscPattern, NONE};
use std::cmp::{Ordering, Reverse};
use std::collections::BinaryHeap;

/// Tarjan's stack emits sinks first. A column-to-matched-row edge therefore
/// points into the same block or an earlier block (upper triangular form).
pub(super) fn btf(a: &CscPattern, matched: &[usize]) -> Vec<Vec<usize>> {
    let owner = inverse(matched);
    let mut number = vec![NONE; a.n];
    let mut low = vec![0; a.n];
    let mut pending = Vec::new();
    let mut on_stack = vec![false; a.n];
    let mut dfs = Vec::new();
    let mut blocks = Vec::new();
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
                    let mut block = Vec::new();
                    loop {
                        let w = pending.pop().unwrap();
                        on_stack[w] = false;
                        block.push(w);
                        if w == v {
                            break;
                        }
                    }
                    blocks.push(block);
                }
                dfs.pop();
                if let Some((parent, _)) = dfs.last() {
                    low[*parent] = low[*parent].min(low[v]);
                }
            }
        }
    }
    blocks
}

/// Each eliminated neighborhood becomes one quotient element. Absorb the
/// pivot's incident elements. The sum of remaining incident element degrees
/// bounds the external degree without enumerating fill edges between peers.
pub(super) fn quotient_amd(mut graph: Vec<Vec<usize>>) -> Vec<usize> {
    let n = graph.len();
    let mut elements: Vec<Vec<usize>> = vec![Vec::new(); n];
    let mut incident: Vec<Vec<usize>> = vec![Vec::new(); n];
    let mut degree = Vec::with_capacity(n);
    // On large blocks prefer independent pivots at equal degree. Otherwise
    // sequential node IDs can put an entire RC run on one dependency path.
    let wide = n >= 2048;
    let mut priority: Vec<(usize, usize)> = Vec::with_capacity(n);
    let mut visited = vec![NONE; n];
    let mut stamp = 0;
    let mut queue = BinaryHeap::new();
    for (j, edges) in graph.iter_mut().enumerate() {
        edges.sort_unstable();
        edges.dedup();
        degree.push(edges.len());
        priority.push((edges.len(), 0));
        queue.push(Reverse((priority[j], j)));
    }
    let mut marked = vec![NONE; n];
    let mut order = Vec::with_capacity(n);
    while let Some(Reverse((d, j))) = queue.pop() {
        if degree[j] == NONE || priority[j] != d {
            continue;
        }
        degree[j] = NONE;
        order.push(j);
        let mut peers = Vec::new();
        for v in graph[j].drain(..) {
            if degree[v] != NONE {
                degree[v] -= 1;
                marked[v] = j;
                peers.push(v);
            }
        }
        for e in incident[j].drain(..) {
            let old = std::mem::take(&mut elements[e]);
            for &v in &old {
                if degree[v] == NONE {
                    continue;
                }
                degree[v] -= old.len() - 1;
                if marked[v] != j {
                    marked[v] = j;
                    peers.push(v);
                }
            }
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
            queue.push(Reverse((priority[v], v)));
        }
        // Lazy degree updates can otherwise retain O(fill) stale heap keys.
        if queue.len() > 3 * n {
            queue.clear();
            queue.extend(
                (0..n)
                    .filter(|&v| degree[v] != NONE)
                    .map(|v| Reverse((priority[v], v))),
            );
        }
    }
    order
}

pub(super) fn graph(a: &CscPattern, matched: &[usize]) -> Vec<Vec<usize>> {
    let owner = inverse(matched);
    let mut graph = vec![Vec::new(); a.n];
    for j in 0..a.n {
        for &row in &a.row_idx[a.column(j)] {
            let i = owner[row];
            if i != j {
                graph[j].push(i);
                graph[i].push(j);
            }
        }
    }
    graph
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

pub(super) struct Assignment {
    pub rows: Vec<usize>,
    pub row_scale: Vec<f64>,
    pub col_scale: Vec<f64>,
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
    let n = a.n;
    let mut maxima = Vec::with_capacity(n);
    let mut costs = Vec::with_capacity(values.len());
    let mut u = vec![0.; n];
    let mut v = vec![f64::INFINITY; n];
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
            let cost = log - values[s].abs().ln();
            v[a.row_idx[s]] = v[a.row_idx[s]].min(cost);
            costs.push(cost);
        }
    }
    if !v.iter().all(|x| x.is_finite()) {
        return None;
    }
    let mut rows = vec![NONE; n];
    let mut owner = vec![NONE; n];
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
    let mut dist = vec![f64::INFINITY; n];
    let mut parent = vec![NONE; n];
    let mut touched = Vec::new();
    let mut queue = BinaryHeap::new();
    let mut scanned = Vec::new();
    for root in 0..n {
        if rows[root] != NONE {
            continue;
        }
        let (mut col, mut length) = (root, 0.);
        let free = loop {
            for s in a.column(col) {
                let i = a.row_idx[s];
                let alt = length + (costs[s] - u[col] - v[i]).max(0.);
                if alt < dist[i] {
                    if dist[i].is_infinite() {
                        touched.push(i);
                    }
                    dist[i] = alt;
                    parent[i] = col;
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
    Some(Assignment {
        rows,
        row_scale: v.into_iter().map(dual_scale).collect(),
        col_scale: u
            .into_iter()
            .zip(maxima)
            .map(|(u, m)| dual_scale(u - m))
            .collect(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn degree_ties_expose_independent_pivots_on_a_supply_ring() {
        let n = 4096;
        let mut graph = vec![vec![]; n + 1];
        for i in 1..=n {
            graph[0].push(i);
            graph[i] = vec![0, if i == 1 { n } else { i - 1 }, i % n + 1];
        }
        let order = quotient_amd(graph);
        // Even though the rail has the lowest ID, first eliminate an
        // independent half-ring, then an independent quarter-ring.
        assert!(order[..n / 2].iter().copied().eq((1..n).step_by(2)));
        assert!(order[n / 2..3 * n / 4]
            .iter()
            .copied()
            .eq((2..n).step_by(4)));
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
