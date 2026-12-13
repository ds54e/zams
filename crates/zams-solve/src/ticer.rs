//! Passive RC reduction. Node IDs (including the reference node) survive export.
//! The graph stores one parallel G,C pair per undirected edge in SI units.
use crate::{error, Result};
use std::collections::{BTreeMap, HashMap, VecDeque};

mod check;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Branch {
    pub g: f64,
    pub c: f64,
}

pub type Edge = (u32, u32, Branch);
type Graph<T> = HashMap<u32, BTreeMap<u32, T>>;

/// Symbolic work in the lowest-frequency port check (one factorization).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct KronStats {
    pub pivots: usize,
    /// L and U include both diagonals and couplings to signal ports.
    /// Ground and the uneliminated port Schur complement are excluded.
    pub nnz_lu: usize,
    pub max_degree: usize,
}

#[derive(Debug)]
pub struct Reduction {
    pub original: KronStats,
    pub reduced: KronStats,
    /// Successful pivots in the block phase, included in `eliminated`.
    pub block_eliminated: usize,
    pub edges: Vec<Edge>,
    pub eliminated: usize,
    /// (Hz, max-entry |Delta Y| in siemens, worst row-relative max-entry error).
    pub delta_y: [(f64, f64, f64); 4],
}

fn put<T: Copy>(graph: &mut Graph<T>, i: u32, j: u32, value: T) {
    graph.entry(i).or_default().insert(j, value);
    graph.entry(j).or_default().insert(i, value);
}

fn edges(graph: Graph<Branch>) -> Vec<Edge> {
    let mut out: Vec<_> = graph
        .into_iter()
        .flat_map(|(i, row)| {
            row.into_iter()
                .filter(move |&(j, _)| i < j)
                .map(move |(j, b)| (i, j, b))
        })
        .collect();
    out.sort_unstable_by_key(|&(i, j, _)| (i, j));
    out
}

fn accumulate(graph: &mut Graph<Branch>, (i, j, b): Edge) -> Result<()> {
    let old = graph
        .get(&i)
        .and_then(|row| row.get(&j))
        .copied()
        .unwrap_or_default();
    let sum = Branch {
        g: old.g + b.g,
        c: old.c + b.c,
    };
    if !sum.g.is_finite() || !sum.c.is_finite() {
        return Err(error("parallel RC value overflow"));
    }
    put(graph, i, j, sum);
    Ok(())
}

fn eliminate(
    graph: &mut Graph<Branch>,
    k: u32,
    max_tau: f64,
    spare_edges: &mut usize,
) -> Option<Vec<u32>> {
    let row = graph.get(&k)?;
    if row.is_empty() || row.len() > 8 {
        return None;
    }
    let g: f64 = row.values().map(|b| b.g).sum();
    let c: f64 = row.values().map(|b| b.c).sum();
    if g == 0. || !g.is_finite() || !c.is_finite() || c / g > max_tau {
        return None;
    }

    let star: Vec<_> = row.iter().map(|(&i, &b)| (i, b)).collect();
    let mut updates = Vec::new();
    let mut added = 0;
    let mut fill = 0;
    let mut new_g_diags = 0u8;
    let mut new_c_diags = 0u8;
    let removed: usize = row
        .values()
        .map(|b| usize::from(b.g > 0.) + usize::from(b.c > 0.))
        .sum();
    for (index, &(i, a)) in star.iter().enumerate() {
        for (right, &(j, b)) in star.iter().enumerate().skip(index + 1) {
            let old = graph[&i].get(&j).copied().unwrap_or_default();
            let (wi, wj) = (a.g / g, b.g / g);
            // First two coefficients of (gi+s ci)(gj+s cj)/(G+s C).
            let series_g = a.g.min(b.g) * (a.g.max(b.g) / g);
            let next_g = old.g + series_g;
            let next_c = old.c + wi * b.c + wj * a.c - (wi * wj) * c;
            if !next_g.is_finite()
                || !next_c.is_finite()
                || next_c < 0.
                || (a.g > 0. && b.g > 0. && series_g == 0.)
            {
                return None;
            }
            let next = Branch {
                g: next_g,
                c: next_c,
            };
            added +=
                usize::from(old.g == 0. && next.g > 0.) + usize::from(old.c == 0. && next.c > 0.);
            // An incident star branch of the same type already supplied the
            // neighbor's diagonal. Otherwise count it once, conservatively.
            for (pos, spoke) in [(index, a), (right, b)] {
                if next.g > 0. && spoke.g == 0. {
                    new_g_diags |= 1 << pos;
                }
                if next.c > 0. && spoke.c == 0. {
                    new_c_diags |= 1 << pos;
                }
            }
            fill += usize::from(old == Branch::default() && next != Branch::default());
            updates.push((i, j, next));
        }
    }
    // Count both symmetric off-diagonals in G and C. Also enforce the
    // per-sweep storage budget before mutating either half of any edge.
    let diagonals = (new_c_diags.count_ones() + new_g_diags.count_ones()) as usize;
    if 2 * added + diagonals > 8 + 2 * removed || fill > *spare_edges + star.len() {
        return None;
    }
    *spare_edges = *spare_edges + star.len() - fill;
    graph.remove(&k);
    for &(i, _) in &star {
        graph.get_mut(&i).unwrap().remove(&k);
    }
    for (i, j, b) in updates {
        if b != Branch::default() {
            put(graph, i, j, b);
        } else {
            graph.get_mut(&i).unwrap().remove(&j);
            graph.get_mut(&j).unwrap().remove(&i);
        }
    }
    Some(star.into_iter().map(|(i, _)| i).collect())
}

fn sweep(graph: &mut Graph<Branch>, protected: &[bool], max_tau: f64) -> usize {
    let mut ids: Vec<_> = graph
        .keys()
        .copied()
        .filter(|&i| !protected[i as usize])
        .collect();
    ids.sort_unstable();
    // FIFO within degree buckets preserves the established chain sweep.
    // Only the neighbors of a successful pivot can change eligibility.
    let mut queues: [VecDeque<u32>; 9] = Default::default();
    let enqueue = |queues: &mut [VecDeque<u32>; 9], i, degree: usize| {
        if degree <= 8 && !protected[i as usize] {
            queues[degree.max(2)].push_back(i);
        }
    };
    for i in ids {
        enqueue(&mut queues, i, graph[&i].len());
    }
    let mut count = 0;
    let mut spare_edges = graph.len() + 8;
    while let Some(d) = queues.iter().position(|q| !q.is_empty()) {
        let k = queues[d].pop_front().unwrap();
        if graph.get(&k).is_none_or(|row| row.len().max(2) != d) {
            continue;
        }
        if let Some(neighbors) = eliminate(graph, k, max_tau, &mut spare_edges) {
            count += 1;
            for i in neighbors {
                enqueue(&mut queues, i, graph[&i].len());
            }
        }
    }
    count
}

// Fixed node ranges make elimination order independent of worker count. Cut vertices
// stay fixed during the parallel phase. Ground and other shared ports need no locks.
const BLOCK: usize = 1024;
/// Conservative admission bound for sparse graph and importer metadata.
pub const MAX_RECORDS: usize = 6 * 1024 * 1024;

/// Reduce internal nodes with omega_max * C/G <= 0.1 and check Y at fmax
/// times [0.001, 0.01, 0.1, 1]. All declared ports (and ground) are fixed.
/// Without ground the admittance is that of a floating multiport.
pub fn reduce(
    nodes: usize,
    input: &[Edge],
    ports: &[u32],
    ground: Option<u32>,
    fmax: f64,
    rtol: f64,
    threads: usize,
) -> Result<Reduction> {
    let omega = std::f64::consts::TAU * fmax;
    if !(omega.is_finite()
        && fmax * 0.001 > 0.
        && rtol.is_finite()
        && rtol >= 0.
        && (1..=20).contains(&threads))
    {
        return Err(error("invalid TICER frequency, tolerance or thread count"));
    }
    // Reserve headroom for the importer's strings, the two graph phases and
    // the post-check. No worker allocates a whole-network private copy.
    if nodes.saturating_add(input.len()) > MAX_RECORDS {
        return Err(error(format!(
            "TICER MAX_RECORDS={MAX_RECORDS} exceeded by {nodes} nodes and {} branches",
            input.len()
        )));
    }
    let mut fixed = vec![false; nodes];
    for &p in ports.iter().chain(ground.iter()) {
        *fixed
            .get_mut(p as usize)
            .ok_or_else(|| error("invalid TICER port"))? = true;
    }
    if !ports.iter().any(|&p| Some(p) != ground) {
        return Err(error("TICER requires a signal port"));
    }
    let mut tau = 0.1 / omega;
    let factors = [0.001, 0.01, 0.1, 1.];
    // A failed check can skip later frequencies. Cache only the prefix reached.
    let mut originals = Vec::with_capacity(factors.len());
    let mut original_order = check::Order::default();
    // Bound retries on ill-conditioned or roundoff-limited networks. The input
    // itself is an exact fallback even when rtol is zero.
    'retry: for _ in 0..16 {
        let (edges, block_eliminated, eliminated) = candidate(input, &fixed, tau, threads)?;
        let mut reduced_order = check::Order::default();
        let mut delta_y = [(0., 0., 0.); 4];
        for (index, factor) in factors.into_iter().enumerate() {
            let freq = fmax * factor;
            if index == originals.len() {
                originals.push(check::Original::new(
                    input,
                    &fixed,
                    ground,
                    freq,
                    originals.first(),
                    &mut original_order,
                )?);
            }
            let (delta, rel) = check::compare(
                &originals[index],
                &edges,
                &fixed,
                ground,
                freq,
                &mut reduced_order,
            )?;
            delta_y[index] = (freq, delta, rel);
            if rel > rtol {
                tau *= 0.5;
                continue 'retry;
            }
        }
        return Ok(Reduction {
            original: original_order.stats,
            reduced: reduced_order.stats,
            block_eliminated,
            edges,
            eliminated,
            delta_y,
        });
    }
    Ok(Reduction {
        original: original_order.stats,
        reduced: original_order.stats,
        block_eliminated: 0,
        edges: input.to_vec(),
        eliminated: 0,
        delta_y: factors.map(|factor| (fmax * factor, 0., 0.)),
    })
}

fn candidate(
    input: &[Edge],
    fixed: &[bool],
    tau: f64,
    threads: usize,
) -> Result<(Vec<Edge>, usize, usize)> {
    let nodes = fixed.len();
    let mut boundary = fixed.to_vec();
    let mut blocks: Vec<Graph<Branch>> = (0..nodes.div_ceil(BLOCK)).map(|_| Graph::new()).collect();
    for &(mut i, mut j, b) in input {
        if i as usize >= nodes
            || j as usize >= nodes
            || !b.g.is_finite()
            || !b.c.is_finite()
            || b.g < 0.
            || b.c < 0.
        {
            return Err(error("invalid TICER branch"));
        }
        if i == j || b == Branch::default() {
            continue;
        }
        if (fixed[i as usize], i) > (fixed[j as usize], j) {
            std::mem::swap(&mut i, &mut j);
        }
        let block = i as usize / BLOCK;
        if j as usize / BLOCK != block {
            boundary[j as usize] = true;
        }
        accumulate(&mut blocks[block], (i, j, b))?;
    }
    let mut counts = vec![0; blocks.len()];
    let jobs = blocks.iter_mut().zip(&mut counts);
    crate::linear::parallel_jobs(jobs, threads, |(graph, count)| {
        *count = sweep(graph, &boundary, tau);
        Ok(())
    })?;
    let local: usize = counts.iter().sum();
    let mut graph = Graph::new();
    for block in blocks {
        for edge in edges(block) {
            accumulate(&mut graph, edge)?;
        }
    }
    let total = local + sweep(&mut graph, fixed, tau);
    Ok((edges(graph), local, total))
}
