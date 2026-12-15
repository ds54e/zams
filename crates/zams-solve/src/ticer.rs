//! Passive RC reduction. Node IDs (including the reference node) survive export.
//! The graph stores one parallel G,C pair per undirected edge in SI units.
#![forbid(unsafe_code)]

use crate::{error, Result};
use std::collections::{BTreeMap, HashMap, VecDeque};

mod check;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Branch {
    pub g: f64,
    pub c: f64,
}

pub type Edge = (u32, u32, Branch);
type Graph = HashMap<u32, HybridRow<Branch>>;

const FLAT_LIMIT: usize = 32;
const MAX_STAR: usize = 8;

// Both representations have exactly one entry per live neighbor. The order
// is also the floating-point summation order, including after a spill.
enum HybridRow<T> {
    Flat(Vec<(u32, T)>),
    Tree(BTreeMap<u32, T>),
}

impl<T> Default for HybridRow<T> {
    fn default() -> Self {
        Self::Flat(Vec::new())
    }
}

impl<T: Copy> HybridRow<T> {
    fn len(&self) -> usize {
        match self {
            Self::Flat(v) => v.len(),
            Self::Tree(m) => m.len(),
        }
    }

    fn get(&self, id: u32) -> Option<T> {
        match self {
            Self::Flat(v) => v.binary_search_by_key(&id, |e| e.0).ok().map(|n| v[n].1),
            Self::Tree(m) => m.get(&id).copied(),
        }
    }

    fn insert(&mut self, id: u32, value: T) {
        match self {
            Self::Flat(v) => match v.binary_search_by_key(&id, |e| e.0) {
                Ok(n) => v[n].1 = value,
                Err(n) if v.len() < FLAT_LIMIT => v.insert(n, (id, value)),
                Err(_) => {
                    let mut tree = BTreeMap::from_iter(v.drain(..));
                    tree.insert(id, value);
                    *self = Self::Tree(tree);
                }
            },
            Self::Tree(m) => {
                m.insert(id, value);
            }
        }
    }

    fn remove(&mut self, id: u32) {
        match self {
            Self::Flat(v) => {
                if let Ok(n) = v.binary_search_by_key(&id, |e| e.0) {
                    v.remove(n);
                }
            }
            Self::Tree(m) => {
                m.remove(&id);
                if m.len() <= FLAT_LIMIT {
                    *self = Self::Flat(std::mem::take(m).into_iter().collect());
                }
            }
        }
    }

    fn into_entries(self) -> impl Iterator<Item = (u32, T)> {
        let (flat, tree) = match self {
            Self::Flat(v) => (v, None),
            Self::Tree(m) => (Vec::new(), Some(m)),
        };
        flat.into_iter().chain(tree.into_iter().flatten())
    }

    fn iter(&self) -> impl Iterator<Item = (u32, T)> + '_ {
        let (flat, tree) = match self {
            Self::Flat(v) => (v.as_slice(), None),
            Self::Tree(m) => (&[][..], Some(m)),
        };
        flat.iter()
            .copied()
            .chain(tree.into_iter().flatten().map(|(&i, &v)| (i, v)))
    }
}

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

fn put(graph: &mut Graph, i: u32, j: u32, value: Branch) {
    graph.entry(i).or_default().insert(j, value);
    graph.entry(j).or_default().insert(i, value);
}

fn edges(graph: Graph) -> Vec<Edge> {
    let mut out = Vec::new();
    for (i, row) in graph {
        out.extend(row.iter().filter(|&(j, _)| i < j).map(|(j, b)| (i, j, b)));
    }
    out.sort_unstable_by_key(|&(i, j, _)| (i, j));
    out
}

fn accumulate(graph: &mut Graph, (i, j, b): Edge) -> Result<()> {
    let old = graph.get(&i).and_then(|row| row.get(j)).unwrap_or_default();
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

fn star_totals(star: &[(u32, Branch)]) -> (f64, f64) {
    // Sum starts at -0.0 for f64. Preserve that sign and the sorted order.
    let g = star.iter().map(|(_, b)| b.g).sum::<f64>();
    let c = star.iter().map(|(_, b)| b.c).sum::<f64>();
    (g, c)
}

fn eliminate(
    graph: &mut Graph,
    k: u32,
    max_tau: f64,
    spare_edges: &mut usize,
    updates: &mut Vec<Edge>,
) -> Option<Vec<(u32, Branch)>> {
    // A tree always has more than MAX_STAR neighbors. Borrow the sorted
    // spokes until commit, then hand the removed row back to the FIFO.
    let HybridRow::Flat(star) = graph.get(&k)? else {
        return None;
    };
    let star_len = star.len();
    if !(1..=MAX_STAR).contains(&star_len) {
        return None;
    }
    let (g, c) = star_totals(star);
    if g == 0. || !g.is_finite() || !c.is_finite() || c / g > max_tau {
        return None;
    }

    updates.clear();
    // Round each division once and reuse that quotient for every pair.
    let mut weights = [0.; MAX_STAR];
    for (w, (_, b)) in weights.iter_mut().zip(star) {
        *w = b.g / g;
    }
    let mut added = 0;
    let mut fill = 0;
    let mut new_g_diags = 0u8;
    let mut new_c_diags = 0u8;
    let removed: usize = star
        .iter()
        .map(|(_, b)| usize::from(b.g > 0.) + usize::from(b.c > 0.))
        .sum();
    for (index, &(i, a)) in star.iter().enumerate() {
        let other = &graph[&i];
        for (right, &(j, b)) in star.iter().enumerate().skip(index + 1) {
            let old = other.get(j).unwrap_or_default();
            let (wi, wj) = (weights[index], weights[right]);
            // First two coefficients of (gi+s ci)(gj+s cj)/(G+s C).
            let series_g = a.g.min(b.g) * if a.g >= b.g { wi } else { wj };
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
    if 2 * added + diagonals > 8 + 2 * removed || fill > *spare_edges + star_len {
        return None;
    }
    *spare_edges = *spare_edges + star_len - fill;
    let HybridRow::Flat(star) = graph.remove(&k).unwrap() else {
        unreachable!()
    };
    for &(i, _) in &star {
        graph.get_mut(&i).unwrap().remove(k);
    }
    for &(i, j, b) in updates.iter() {
        if b != Branch::default() {
            put(graph, i, j, b);
        } else {
            graph.get_mut(&i).unwrap().remove(j);
            graph.get_mut(&j).unwrap().remove(i);
        }
    }
    Some(star)
}

fn sweep(graph: &mut Graph, protected: &[bool], max_tau: f64) -> usize {
    // FIFO within degree buckets preserves the established chain sweep.
    // Only the neighbors of a successful pivot can change eligibility.
    let mut queues: [VecDeque<u32>; MAX_STAR + 1] = Default::default();
    for (&i, row) in graph.iter() {
        if !protected[i as usize] && row.len() <= MAX_STAR {
            queues[row.len().max(2)].push_back(i);
        }
    }
    for queue in &mut queues {
        queue.make_contiguous().sort_unstable();
    }
    // Reuse one staging buffer for all pivots, including rejected ones.
    let mut updates = Vec::with_capacity(MAX_STAR * (MAX_STAR - 1) / 2);
    let mut count = 0;
    let mut spare_edges = graph.len() + 8;
    while let Some(d) = queues.iter().position(|q| !q.is_empty()) {
        let k = queues[d].pop_front().unwrap();
        if graph.get(&k).is_none_or(|row| row.len().max(2) != d) {
            continue;
        }
        if let Some(neighbors) = eliminate(graph, k, max_tau, &mut spare_edges, &mut updates) {
            count += 1;
            for (i, _) in neighbors {
                if !protected[i as usize] {
                    let degree = graph[&i].len();
                    if degree <= MAX_STAR {
                        queues[degree.max(2)].push_back(i);
                    }
                }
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
    let mut blocks: Vec<Graph> = (0..nodes.div_ceil(BLOCK)).map(|_| Graph::new()).collect();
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
        // Each pair occurs once per block. Only block order matters for
        // parallel-edge sums, so sort just the final export.
        for (i, row) in block {
            for (j, b) in row.iter() {
                if i < j {
                    accumulate(&mut graph, (i, j, b))?;
                }
            }
        }
    }
    let total = local + sweep(&mut graph, fixed, tau);
    Ok((edges(graph), local, total))
}

#[cfg(test)]
mod differential {
    use super::*;
    use std::collections::BTreeSet;

    // Independent ordered-map reducer for the valid, first-pass fixtures
    // below. In particular, it shares neither storage nor pivot arithmetic.
    type Rows = BTreeMap<u32, BTreeMap<u32, Branch>>;

    fn add(rows: &mut Rows, (i, j, b): Edge) {
        for (p, q) in [(i, j), (j, i)] {
            let old = rows.entry(p).or_default().entry(q).or_default();
            old.g += b.g;
            old.c += b.c;
        }
    }

    fn export(rows: Rows) -> Vec<Edge> {
        let mut result = Vec::new();
        for (i, row) in rows {
            for (j, b) in row {
                if i < j {
                    result.push((i, j, b));
                }
            }
        }
        result
    }

    fn pivot(rows: &mut Rows, k: u32, tau: f64, spare: &mut usize) -> Option<Vec<u32>> {
        let row = &rows[&k];
        let g = row.values().map(|b| b.g).sum::<f64>();
        let c = row.values().map(|b| b.c).sum::<f64>();
        if row.len() > 8 || g == 0. || c / g > tau {
            return None;
        }
        let removed: usize = row
            .values()
            .map(|b| usize::from(b.g > 0.) + usize::from(b.c > 0.))
            .sum();
        let mut pending = Vec::new();
        let mut fill = 0;
        let mut added = 0;
        let mut diags = BTreeSet::new();
        for (&i, &a) in row {
            for (&j, &b) in row.range(i + 1..) {
                let old = rows[&i].get(&j).copied().unwrap_or_default();
                let (wi, wj) = (a.g / g, b.g / g);
                let next = Branch {
                    g: old.g + a.g.min(b.g) * (a.g.max(b.g) / g),
                    c: old.c + wi * b.c + wj * a.c - (wi * wj) * c,
                };
                if next.c < 0. {
                    return None;
                }
                for (kind, prev, val, left, right) in [
                    ('g', old.g, next.g, a.g, b.g),
                    ('c', old.c, next.c, a.c, b.c),
                ] {
                    if val > 0. {
                        added += usize::from(prev == 0.);
                        if left == 0. {
                            diags.insert((i, kind));
                        }
                        if right == 0. {
                            diags.insert((j, kind));
                        }
                    }
                }
                fill += usize::from(old == Branch::default() && next != Branch::default());
                pending.push((i, j, next));
            }
        }
        if added * 2 + diags.len() > 8 + removed * 2 {
            return None;
        }
        *spare = (*spare + row.len()).checked_sub(fill)?;
        let neighbors: Vec<_> = rows.remove(&k).unwrap().into_keys().collect();
        for i in &neighbors {
            rows.get_mut(i).unwrap().remove(&k);
        }
        for (i, j, b) in pending {
            for (p, q) in [(i, j), (j, i)] {
                let other = rows.get_mut(&p).unwrap();
                if b == Branch::default() {
                    other.remove(&q);
                } else {
                    other.insert(q, b);
                }
            }
        }
        Some(neighbors)
    }

    fn baseline_sweep(rows: &mut Rows, fixed: &[bool], tau: f64) -> usize {
        let mut spare = rows.len() + 8;
        let mut count = 0;
        let mut queues: [VecDeque<u32>; 9] = Default::default();
        let enqueue = |queues: &mut [VecDeque<u32>; 9], i: u32, degree: usize| {
            if degree <= 8 && !fixed[i as usize] {
                queues[degree.max(2)].push_back(i);
            }
        };
        for (&i, row) in rows.iter() {
            enqueue(&mut queues, i, row.len());
        }
        while let Some(d) = queues.iter().position(|q| !q.is_empty()) {
            let i = queues[d].pop_front().unwrap();
            if rows.get(&i).is_none_or(|row| row.len().max(2) != d) {
                continue;
            }
            if let Some(neighbors) = pivot(rows, i, tau, &mut spare) {
                count += 1;
                for j in neighbors {
                    enqueue(&mut queues, j, rows[&j].len());
                }
            }
        }
        count
    }

    const FMAX: f64 = 1e6;
    const NODES: usize = 20 * BLOCK;

    fn baseline(input: &[Edge], fixed: &[bool], ground: Option<u32>, threads: usize) -> Reduction {
        let mut boundary = fixed.to_vec();
        let mut blocks = vec![(Rows::new(), 0); NODES.div_ceil(BLOCK)];
        for &(mut i, mut j, b) in input {
            if (fixed[i as usize], i) > (fixed[j as usize], j) {
                std::mem::swap(&mut i, &mut j);
            }
            let block = i as usize / BLOCK;
            if j as usize / BLOCK != block {
                boundary[j as usize] = true;
            }
            add(&mut blocks[block].0, (i, j, b));
        }
        let tau = 0.1 / (std::f64::consts::TAU * FMAX);
        crate::linear::parallel_jobs(blocks.iter_mut(), threads, |(rows, count)| {
            *count = baseline_sweep(rows, &boundary, tau);
            Ok(())
        })
        .unwrap();
        let mut graph = Rows::new();
        let mut local = 0;
        for (rows, n) in blocks {
            local += n;
            for edge in export(rows) {
                add(&mut graph, edge);
            }
        }
        let eliminated = local + baseline_sweep(&mut graph, fixed, tau);
        let edges = export(graph);
        let mut original = KronStats::default();
        let mut reduced = KronStats::default();
        let delta_y = [0.001, 0.01, 0.1, 1.].map(|factor| {
            let hz = FMAX * factor;
            let (a, b, delta, rel) =
                check::tests::baseline_compare(input, &edges, fixed, ground, hz);
            if factor == 0.001 {
                original = a;
                reduced = b;
            }
            assert!(rel <= 1.);
            (hz, delta, rel)
        });
        Reduction {
            original,
            reduced,
            block_eliminated: local,
            edges,
            eliminated,
            delta_y,
        }
    }

    fn edge_bits(&(i, j, b): &Edge) -> (u32, u32, u64, u64) {
        (i, j, b.g.to_bits(), b.c.to_bits())
    }

    #[test]
    fn flat_spill_overwrite_and_removal_preserve_live_order() {
        let mut row = HybridRow::default();
        let mut reference = BTreeMap::new();
        for i in (0..32).rev().chain([31, u32::MAX, 0, 32]) {
            let value = reference.len();
            reference.insert(i, value);
            row.insert(i, value);
            assert_eq!(row.get(i), Some(value));
            assert_eq!(row.len(), reference.len());
            assert_eq!(matches!(row, HybridRow::Flat(_)), reference.len() <= 32);
            assert!(row.iter().eq(reference.iter().map(|(&k, &v)| (k, v))));
        }
        for i in [12, 12, 3, u32::MAX, 0] {
            row.remove(i);
            reference.remove(&i);
            assert_eq!(row.get(i), None);
            assert_eq!(row.len(), reference.len());
            assert_eq!(matches!(row, HybridRow::Flat(_)), reference.len() <= 32);
        }
        assert!(row.into_entries().eq(reference));
    }

    #[test]
    fn signed_zero_sums_and_exact_fill_cutoff() {
        let spokes = [(1, Branch { g: -0., c: -0. }); 7];
        let (g, c) = star_totals(&spokes);
        assert_eq!(g.to_bits(), (-0_f64).to_bits());
        assert_eq!(c.to_bits(), (-0_f64).to_bits());

        // Leave eight of the 21 pairs absent. Seven live spokes pay for
        // exactly seven of them, even when there is room for an eighth arm.
        let mut graph = Graph::new();
        let mut reference = Rows::new();
        let pairs = (0..7).flat_map(|i| (i + 1..7).map(move |j| (i, j)));
        for (i, j) in (0..7).map(|i| (i, 7)).chain(pairs.take(13)) {
            let edge = (
                i,
                j,
                Branch {
                    g: 0.7 + f64::from(i),
                    c: 0.,
                },
            );
            accumulate(&mut graph, edge).unwrap();
            add(&mut reference, edge);
        }
        let mut updates = Vec::new();
        for available in [0, 1] {
            let (mut actual, mut expected) = (available, available);
            let accepted = eliminate(&mut graph, 7, 1., &mut actual, &mut updates).is_some();
            assert_eq!(
                accepted,
                pivot(&mut reference, 7, 1., &mut expected).is_some()
            );
            assert_eq!((accepted, actual, expected), (available == 1, 0, 0));
        }
        assert!(edges(graph)
            .iter()
            .map(edge_bits)
            .eq(export(reference).iter().map(edge_bits)));
    }

    fn assert_same(a: &Reduction, b: &Reduction) {
        assert_eq!(a.original, b.original);
        assert_eq!(a.reduced, b.reduced);
        assert_eq!(a.eliminated, b.eliminated);
        assert_eq!(a.block_eliminated, b.block_eliminated);
        assert_eq!(a.edges.len(), b.edges.len());
        for (left, right) in a.edges.iter().zip(&b.edges) {
            assert_eq!(edge_bits(left), edge_bits(right));
        }
        let bits = |(hz, abs, rel)| [hz, abs, rel].map(f64::to_bits);
        assert_eq!(a.delta_y.map(bits), b.delta_y.map(bits));
    }

    fn four_way(mut input: Vec<Edge>, ports: u32, ground: Option<u32>) -> Reduction {
        // Give all twenty blocks actual work. Their parallel contributions
        // to one port pair must merge in block order.
        for block in 1..20 {
            let node = block * u32::try_from(BLOCK).unwrap();
            let g = 0.3 + f64::from(block) / 11.;
            input.push((node, 0, Branch { g, c: g * 2e-11 }));
            input.push((1, node, Branch { g: 1.7, c: 4e-11 }));
        }
        let ports: Vec<_> = (0..ports).filter(|&p| Some(p) != ground).collect();
        let mut fixed = vec![false; NODES];
        for &i in ports.iter().chain(&ground) {
            fixed[i as usize] = true;
        }
        let expected = baseline(&input, &fixed, ground, 1);
        assert_same(&expected, &baseline(&input, &fixed, ground, 20));
        for threads in [1, 20] {
            let actual = reduce(NODES, &input, &ports, ground, FMAX, 1., threads).unwrap();
            assert_same(&expected, &actual);
        }
        expected
    }

    #[test]
    fn four_way_boundary_degrees_grounded_and_floating() {
        for d in [7, 8, 9, 31, 32, 33] {
            let mut input = Vec::new();
            for i in (0..d).rev() {
                let g = 0.17 + f64::from(i) / 13.;
                input.push((i, 100, Branch { g, c: g * 3e-11 }));
                // An overlapping clique lets the 7- and 8-arm pivots pass
                // the symbolic fill guard. Larger stars exercise AC fill.
                if d <= 8 {
                    for j in 0..i {
                        input.push((i, j, Branch { g: 0.2, c: 1e-11 }));
                    }
                }
            }
            input.push((100, 2, Branch { g: 0.03, c: -0.0 }));
            for ground in [None, Some(0)] {
                let r = four_way(input.clone(), d, ground);
                assert_eq!(r.original.max_degree, d as usize);
                assert_eq!(r.eliminated, 19 + usize::from(d <= 8));
            }
        }
    }

    #[test]
    fn four_way_tight_spare_edges_grounded_and_floating() {
        // Lines over F7 meet in at most one port, so none of the 49
        // four-arm stars share a fill edge. Each costs 6 - 4 = 2 edges.
        let mut input = Vec::new();
        for a in 0..7 {
            for b in 0..7 {
                for x in 0..4 {
                    let p = 7 * x + (a * x + b) % 7;
                    input.push((
                        100 + 7 * a + b,
                        p,
                        Branch {
                            g: 1. + f64::from(x),
                            c: 0.,
                        },
                    ));
                }
            }
        }
        for ground in [None, Some(0)] {
            let r = four_way(input.clone(), 28, ground);
            // The block has 28 + 49 + 8 = 85 spare edges. The last
            // seven pivots only fit once the global sweep gets its budget.
            assert_eq!(r.block_eliminated, 19 + 42);
            assert_eq!(r.eliminated, 19 + 49);
        }
    }
}
