//! Passive RC reduction. Node IDs (including the reference node) survive export.
//! The graph stores one parallel G,C pair per undirected edge in SI units.
#![forbid(unsafe_code)]

use crate::{error, Result};
use std::collections::BTreeMap;

mod check;
mod pullback;
use check::star::{Diagonals, Limit, Star};
use pullback::Pivot;
pub use pullback::{Pullback, WireGradients};

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Branch {
    pub g: f64,
    pub c: f64,
}

impl Branch {
    pub(crate) fn validate(self, i: u32, j: u32, nodes: usize) -> Result<()> {
        if i as usize >= nodes
            || j as usize >= nodes
            || !self.g.is_finite()
            || !self.c.is_finite()
            || self.g < 0.
            || self.c < 0.
        {
            return Err(error("invalid TICER branch"));
        }
        Ok(())
    }
}

pub type Edge = (u32, u32, Branch);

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
/// All fields are zero if the check was skipped.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct KronStats {
    pub pivots: usize,
    /// L and U include both diagonals and couplings to signal ports.
    /// Ground and the uneliminated port Schur complement are excluded.
    pub nnz_lu: usize,
    /// Maximum pivot degree in the factored graph. Above 512 signal
    /// ports this counts only neighbors in the internal block.
    pub max_degree: usize,
}

/// Method selected for the global port comparison.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verification {
    Exact,
    Sampled16,
}

#[derive(Debug)]
pub struct Reduction {
    pub verification: Verification,
    /// Worst row-relative error among accepted local Schur checks at fmax.
    /// Zero when no approximate pivots were checked.
    pub max_pivot_error: f64,
    pub original: KronStats,
    pub reduced: KronStats,
    /// Successful pivots in the block phase, included in `eliminated`.
    pub block_eliminated: usize,
    pub edges: Vec<Edge>,
    pub eliminated: usize,
    /// (Hz, max-entry |Delta Y| in siemens, worst row-relative max-entry error).
    /// Above 512 signal ports these are estimates from 16 fixed probes.
    pub delta_y: [(f64, f64, f64); 4],
}

// The sweep's fill budget bounds the number of live edges. Store one
// value per pair and recycle removed slots before committing fill. The
// pair index permits constant-time average lookups even on a shared rail.
// Each local endpoint has a doubly linked list of incident slots. External
// endpoints are protected by the block cut and never need a star.
const NONE: u32 = u32::MAX;

#[derive(Clone, Copy)]
struct Link {
    edge: Edge,
    next: [u32; 2],
    prev: [u32; 2],
    chain: u32,
}

struct Graph {
    base: u32,
    rows: Vec<(u32, usize)>, // head, degree
    buckets: Vec<u32>,
    links: Vec<Link>,
    free: u32,
    live: usize,
}

impl Graph {
    fn new(base: usize, nodes: usize, edges: usize, external: usize) -> Self {
        // A live vertex must have appeared at least once on input.
        let capacity = edges + (nodes + external).min(2 * edges) + 8;
        Self {
            base: base as u32,
            rows: vec![(NONE, 0); nodes],
            buckets: vec![NONE; capacity.next_power_of_two()],
            links: Vec::with_capacity(capacity),
            free: NONE,
            live: 0,
        }
    }

    fn bucket(&self, i: u32, j: u32) -> usize {
        // Mix both IDs before masking: mesh strides are often powers of two.
        let key = (u64::from(i) << 32) | u64::from(j);
        let mixed = key.wrapping_mul(0x9e37_79b9_7f4a_7c15);
        (mixed >> 32) as usize & (self.buckets.len() - 1)
    }

    fn find(&self, i: u32, j: u32) -> u32 {
        debug_assert!(i < j);
        let mut slot = self.buckets[self.bucket(i, j)];
        while slot != NONE {
            let link = &self.links[slot as usize];
            if (link.edge.0, link.edge.1) == (i, j) {
                break;
            }
            slot = link.chain;
        }
        slot
    }

    fn insert(&mut self, edge: Edge) {
        let (i, j, _) = edge;
        let bucket = self.bucket(i, j);
        let slot = if self.free == NONE {
            debug_assert!(self.links.len() < self.links.capacity());
            self.links.len() as u32
        } else {
            let slot = self.free;
            self.free = self.links[slot as usize].chain;
            slot
        };
        let mut link = Link {
            edge,
            prev: [NONE; 2],
            next: [NONE; 2],
            chain: std::mem::replace(&mut self.buckets[bucket], slot),
        };
        for (side, id) in [i, j].into_iter().enumerate() {
            if let Some((head, degree)) = self.rows.get_mut(id.wrapping_sub(self.base) as usize) {
                if *head != NONE {
                    let old = &mut self.links[*head as usize];
                    old.prev[usize::from(id == old.edge.1)] = slot;
                }
                link.next[side] = std::mem::replace(head, slot);
                *degree += 1;
            }
        }
        if slot as usize == self.links.len() {
            self.links.push(link);
        } else {
            self.links[slot as usize] = link;
        }
        self.live += 1;
    }

    fn remove(&mut self, slot: u32) {
        let link = self.links[slot as usize];
        let (i, j, _) = link.edge;
        let bucket = self.bucket(i, j);
        let mut cursor = self.buckets[bucket];
        if cursor == slot {
            self.buckets[bucket] = link.chain;
        } else {
            while self.links[cursor as usize].chain != slot {
                cursor = self.links[cursor as usize].chain;
            }
            self.links[cursor as usize].chain = link.chain;
        }
        for (side, id) in [i, j].into_iter().enumerate() {
            if let Some((head, degree)) = self.rows.get_mut(id.wrapping_sub(self.base) as usize) {
                let (prev, next) = (link.prev[side], link.next[side]);
                if prev == NONE {
                    *head = next;
                } else {
                    let p = &mut self.links[prev as usize];
                    p.next[usize::from(id == p.edge.1)] = next;
                }
                if next != NONE {
                    let n = &mut self.links[next as usize];
                    n.prev[usize::from(id == n.edge.1)] = prev;
                }
                *degree -= 1;
            }
        }
        self.links[slot as usize].edge.2 = Branch::default();
        self.links[slot as usize].chain = std::mem::replace(&mut self.free, slot);
        self.live -= 1;
    }

    fn accumulate(&mut self, (i, j, b): Edge) -> Result<()> {
        let (i, j) = (i.min(j), i.max(j));
        let slot = self.find(i, j);
        if slot == NONE {
            // No leading +0.0: keep an input -0.0 on the other component.
            self.insert((i, j, b));
        } else {
            let old = &mut self.links[slot as usize].edge.2;
            old.g += b.g;
            old.c += b.c;
            if !old.g.is_finite() || !old.c.is_finite() {
                return Err(error("parallel RC value overflow"));
            }
        }
        Ok(())
    }

    fn edges(&self) -> impl Iterator<Item = Edge> + '_ {
        self.links
            .iter()
            .map(|l| l.edge)
            .filter(|e| e.2 != Branch::default())
    }

    fn star(&self, k: u32, out: &mut [(u32, Branch); MAX_STAR]) -> usize {
        let (mut slot, degree) = self.rows[(k - self.base) as usize];
        for entry in &mut out[..degree] {
            let link = &self.links[slot as usize];
            let (i, j, b) = link.edge;
            *entry = (if i == k { j } else { i }, b);
            slot = link.next[usize::from(k == j)];
        }
        out[..degree].sort_unstable_by_key(|e| e.0);
        degree
    }
}

fn edges(graph: Graph) -> Vec<Edge> {
    let mut out = Vec::with_capacity(graph.live);
    out.extend(graph.edges());
    out.sort_unstable_by_key(|&(i, j, _)| (i, j));
    out
}

fn star_totals(star: &[(u32, Branch)]) -> (f64, f64) {
    // Sum starts at -0.0 for f64. Preserve that sign and the sorted order.
    let g = star.iter().map(|(_, b)| b.g).sum::<f64>();
    let c = star.iter().map(|(_, b)| b.c).sum::<f64>();
    (g, c)
}

#[derive(Clone, Copy)]
enum PivotRule {
    Exact,
    MaxTau(f64),
}

// Compare positive cross products by exponent, rounded product and exact
// residual. Normalizing first keeps even the residual clear of underflow.
fn exact_product(a: f64, b: f64) -> (i32, f64, f64) {
    fn split(x: f64) -> (i32, f64) {
        let (x, shift) = if x.is_subnormal() {
            (x * (1_u64 << 52) as f64, 52)
        } else {
            (x, 0)
        };
        let exponent = (x.to_bits() >> 52) as i32 - 1023 - shift;
        let fraction = x.to_bits() & ((1 << 52) - 1);
        (exponent, f64::from_bits(1.0_f64.to_bits() | fraction))
    }

    let (ea, a) = split(a);
    let (eb, b) = split(b);
    let hi = a * b;
    let lo = a.mul_add(b, -hi);
    if hi >= 2. {
        (ea + eb + 1, hi * 0.5, lo * 0.5)
    } else {
        (ea + eb, hi, lo)
    }
}

fn eliminate(
    graph: &mut Graph,
    k: u32,
    rule: PivotRule,
    ground: Option<u32>,
    spare_edges: &mut usize,
    star: &[(u32, Branch)],
    guard: Option<&mut Star<'_>>,
) -> Option<(f64, u32)> {
    let mut clamped = 0;
    let star_len = star.len();
    let (g, c) = star_totals(star);
    if g == 0. || !g.is_finite() || !c.is_finite() {
        return None;
    }
    match rule {
        PivotRule::MaxTau(max_tau) if c / g > max_tau => return None,
        PivotRule::Exact if c > 0. => {
            // Compare to a real spoke. Independently rounded G and C sums
            // need not have the exact ratio shared by all input arms.
            let a = star[0].1;
            if a.g == 0. || a.c == 0. {
                return None;
            }
            for &(_, b) in &star[1..] {
                if b.g == 0. || b.c == 0. || exact_product(b.c, a.g) != exact_product(b.g, a.c) {
                    return None;
                }
            }
        }
        _ => {}
    }

    // A through wire can split its shunt C between its two ends.
    // Only the mutual term may be clamped. A coupling capacitor to
    // another fixed node is not a shunt, even when that node is a port.
    let through = matches!(rule, PivotRule::MaxTau(_))
        && star_len == 3
        && star
            .iter()
            .any(|&(i, b)| Some(i) == ground && b.g == 0. && b.c > 0.)
        && star.iter().filter(|(_, b)| b.g > 0. && b.c == 0.).count() == 2;

    const PAIRS: usize = MAX_STAR * (MAX_STAR - 1) / 2;
    let mut updates = [(NONE, (0, 0, Branch::default())); PAIRS];
    let mut used = 0;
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
        for (right, &(j, b)) in star.iter().enumerate().skip(index + 1) {
            let slot = graph.find(i, j);
            let old = if slot == NONE {
                Branch::default()
            } else {
                graph.links[slot as usize].edge.2
            };
            let (wi, wj) = (weights[index], weights[right]);
            let series_g = a.g.min(b.g) * if a.g >= b.g { wi } else { wj };
            let next_g = old.g + series_g;
            let mut next_c = match rule {
                PivotRule::Exact => {
                    // The common (1+s C/G) factor cancels. Scale the smaller
                    // arm by the larger weight, just as for conductance.
                    let series_c = if a.g >= b.g { wi * b.c } else { wj * a.c };
                    if c > 0. && series_c == 0. {
                        return None;
                    }
                    old.c + series_c
                }
                // First-order coefficient of (gi+s ci)(gj+s cj)/(G+s C).
                PivotRule::MaxTau(_) => old.c + wi * b.c + wj * a.c - (wi * wj) * c,
            };
            if through && next_c < 0. && next_c.is_finite() {
                clamped |= 1 << used;
                next_c = 0.;
            }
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
            updates[used] = (slot, (i, j, next));
            used += 1;
        }
    }
    // Count both symmetric off-diagonals in G and C. Also enforce the
    // per-sweep storage budget before mutating either half of any edge.
    let diagonals = (new_c_diags.count_ones() + new_g_diags.count_ones()) as usize;
    if 2 * added + diagonals > 8 + 2 * removed || fill > *spare_edges + star_len {
        return None;
    }
    if let Some(check) = guard {
        if !check.accept(graph, ground, star, &updates[..used]) {
            check.rejected = true;
            return None;
        }
    }
    *spare_edges = *spare_edges + star_len - fill;
    let row = (k - graph.base) as usize;
    for _ in star {
        graph.remove(graph.rows[row].0);
    }
    for &(slot, edge) in &updates[..used] {
        if slot == NONE {
            if edge.2 != Branch::default() {
                graph.insert(edge);
            }
        } else if edge.2 == Branch::default() {
            graph.remove(slot);
        } else {
            graph.links[slot as usize].edge.2 = edge.2;
        }
    }
    Some((c / g, clamped))
}

#[derive(Default)]
struct Sweep {
    pivots: Vec<Pivot>,
    rejected_star: bool,
    max_pivot_error: f64,
    count: usize,
    max_tau: f64,
}

impl Sweep {
    fn merge(&mut self, other: Self) {
        self.pivots.extend(other.pivots);
        self.count += other.count;
        self.rejected_star |= other.rejected_star;
        self.max_tau = self.max_tau.max(other.max_tau);
        self.max_pivot_error = self.max_pivot_error.max(other.max_pivot_error);
    }
}

fn sweep<const TRACE: bool>(
    graph: &mut Graph,
    protected: &[bool],
    rule: PivotRule,
    ground: Option<u32>,
    external: usize,
    diagonals: Option<&Diagonals>,
) -> Sweep {
    let mut guard = diagonals.map(Star::new);
    // FIFO within each degree, including stale entries. Each local node
    // queues once at startup and can cause at most MAX_STAR further pushes
    // when eliminated. All buckets share one append-only queue arena.
    let mut heads = [NONE; MAX_STAR + 1];
    let mut tails = [NONE; MAX_STAR + 1];
    let active = graph.rows.iter().filter(|r| r.1 != 0).count();
    let mut spare_edges = active + external + 8;
    let mut jobs = Vec::<(u32, u32)>::with_capacity(active * (1 + MAX_STAR));
    let mut enqueue =
        |heads: &mut [u32; MAX_STAR + 1], jobs: &mut Vec<(u32, u32)>, id: u32, degree: usize| {
            if degree == 0 || degree > MAX_STAR || protected[id as usize] {
                return;
            }
            let d = degree.max(2);
            let at = jobs.len() as u32;
            if heads[d] == NONE {
                heads[d] = at;
            } else {
                jobs[tails[d] as usize].1 = at;
            }
            tails[d] = at;
            jobs.push((id, NONE));
        };
    for (index, &(_, degree)) in graph.rows.iter().enumerate() {
        enqueue(&mut heads, &mut jobs, graph.base + index as u32, degree);
    }
    let mut result = Sweep::default();
    let mut spokes = [(0, Branch::default()); MAX_STAR];
    while let Some(d) = heads.iter().position(|&head| head != NONE) {
        let (k, next) = jobs[heads[d] as usize];
        heads[d] = next;
        let degree = graph.rows[(k - graph.base) as usize].1;
        if degree == 0 || degree.max(2) != d {
            continue;
        }
        let len = graph.star(k, &mut spokes);
        let star = &spokes[..len];
        if let Some((tau, clamped)) = eliminate(
            graph,
            k,
            rule,
            ground,
            &mut spare_edges,
            star,
            guard.as_mut(),
        ) {
            if TRACE {
                result.pivots.push(Pivot {
                    k,
                    star: star.into(),
                    clamped,
                });
            }
            result.count += 1;
            result.max_tau = result.max_tau.max(tau);
            for &(i, _) in star {
                if !protected[i as usize] {
                    enqueue(
                        &mut heads,
                        &mut jobs,
                        i,
                        graph.rows[(i - graph.base) as usize].1,
                    );
                }
            }
        }
    }
    if let Some(check) = guard {
        result.rejected_star = check.rejected;
        result.max_pivot_error = check.max_relative_error;
    }
    result
}

// Fixed node ranges make elimination order independent of worker count. Cut vertices
// stay fixed during the parallel phase. Ground and other shared ports need no locks.
const BLOCK: usize = 1024;
/// Conservative admission bound for sparse graph and importer metadata.
pub const MAX_RECORDS: usize = 6 * 1024 * 1024;

/// Reduce internal nodes with omega_max * C/G <= 0.1 and check Y at fmax
/// times [0.001, 0.01, 0.1, 1]. All declared ports (and ground) are fixed.
/// Without ground the admittance is that of a floating multiport.
/// Through 512 signal ports the check compares every Schur entry. Above
/// that threshold each approximate pivot must pass an exact local Schur
/// comparison at fmax. Global errors are estimated with 16 fixed probes,
/// including a 1% margin on the relative estimate. This sampled check
/// cannot certify the worst entry of an arbitrary multiport.
/// With zero rtol, make one pass over resistive and exact common-C/G stars
/// regardless of frequency, allowing 1e-9 relative roundoff in the Y check.
pub fn reduce(
    nodes: usize,
    input: &[Edge],
    ports: &[u32],
    ground: Option<u32>,
    fmax: f64,
    rtol: f64,
    threads: usize,
) -> Result<Reduction> {
    Ok(reduce_impl::<false>(nodes, input, ports, ground, fmax, rtol, threads)?.0)
}

/// Retain the accepted elimination path for reverse-mode differentiation.
/// Verification and rejected attempts have no effect on the returned tape.
pub fn reduce_with_pullback(
    nodes: usize,
    input: &[Edge],
    ports: &[u32],
    ground: Option<u32>,
    fmax: f64,
    rtol: f64,
    threads: usize,
) -> Result<(Reduction, Pullback)> {
    reduce_impl::<true>(nodes, input, ports, ground, fmax, rtol, threads)
}

fn reduce_impl<const TRACE: bool>(
    nodes: usize,
    input: &[Edge],
    ports: &[u32],
    ground: Option<u32>,
    fmax: f64,
    rtol: f64,
    threads: usize,
) -> Result<(Reduction, Pullback)> {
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
    let verification = Verification::select(&fixed, ground);
    let limit =
        (verification == Verification::Sampled16 && rtol > 0.).then_some(Limit { omega, rtol });
    let (mut rule, mut attempts, check_rtol) = if rtol == 0. {
        (PivotRule::Exact, 1, 1e-9)
    } else {
        (PivotRule::MaxTau(0.1 / omega), 16, rtol)
    };
    let factors = [0.001, 0.01, 0.1, 1.];
    // A failed check can skip later frequencies. Cache only the prefix reached.
    let mut originals = Vec::with_capacity(factors.len());
    let mut original_order = check::Order::default();
    let (blocks, boundary) = partition(input, &fixed)?;
    let resistive = input.iter().all(|&(_, _, b)| b.c == 0.);
    'retry: while attempts > 0 {
        attempts -= 1;
        let (edges, block_eliminated, total) =
            candidate::<TRACE>(&blocks, &boundary, &fixed, rule, ground, threads, limit)?;
        let eliminated = total.count;
        // Keep the input verbatim and skip verification of an unchanged network.
        if eliminated == 0 && !total.rejected_star && matches!(rule, PivotRule::MaxTau(_)) {
            break;
        }
        let mut reduced_order = check::Order::default();
        let mut delta_y = [(0., 0., 0.); 4];
        for (index, factor) in factors.into_iter().enumerate() {
            let freq = fmax * factor;
            if index == originals.len() {
                originals.push(check::Reference::new(
                    verification,
                    input,
                    &fixed,
                    ground,
                    freq,
                    originals.first(),
                    &mut original_order,
                )?);
            }
            // Preserve first-frequency statistics for exact mode and for
            // candidates rejected locally before the global comparison.
            if eliminated == 0 {
                break 'retry;
            }
            let (delta, rel) =
                originals[index].compare(&edges, &fixed, ground, freq, &mut reduced_order)?;
            delta_y[index] = (freq, delta, rel);
            if rel > check_rtol {
                if let PivotRule::MaxTau(tau) = &mut rule {
                    // A stricter cutoff cannot admit a rejected pivot. Until
                    // it excludes an accepted one the entire sweep (including
                    // fill and queue order) and port check would repeat.
                    *tau *= 0.5;
                    while attempts > 0 && *tau >= total.max_tau {
                        attempts -= 1;
                        *tau *= 0.5;
                    }
                }
                continue 'retry;
            }
            // With C identically zero, frequency only scales signed zeros.
            // The complex elimination and every rounded Y entry are identical.
            if resistive {
                delta_y = factors.map(|factor| (fmax * factor, delta, rel));
                break;
            }
        }
        return Ok((
            Reduction {
                verification,
                max_pivot_error: total.max_pivot_error,
                original: original_order.stats,
                reduced: reduced_order.stats,
                block_eliminated,
                edges,
                eliminated,
                delta_y,
            },
            Pullback {
                pivots: total.pivots,
                local: block_eliminated,
                fixed,
            },
        ));
    }
    Ok((
        Reduction {
            verification,
            max_pivot_error: 0.,
            original: original_order.stats,
            reduced: original_order.stats,
            block_eliminated: 0,
            edges: input.to_vec(),
            eliminated: 0,
            delta_y: factors.map(|factor| (fmax * factor, 0., 0.)),
        },
        Pullback::default(),
    ))
}

struct Block {
    input: Vec<Edge>,
    external: usize,
}

fn partition(input: &[Edge], fixed: &[bool]) -> Result<(Vec<Block>, Vec<bool>)> {
    let nodes = fixed.len();
    let mut boundary = fixed.to_vec();
    let mut counts = vec![0; nodes.div_ceil(BLOCK)];
    let owner = |i: u32, j: u32| {
        let (i, j) = (i as usize, j as usize);
        if (fixed[i], i) > (fixed[j], j) {
            (j / BLOCK, i)
        } else {
            (i / BLOCK, j)
        }
    };
    for &(i, j, b) in input {
        b.validate(i, j, nodes)?;
        if i != j && b != Branch::default() {
            let (block, other) = owner(i, j);
            counts[block] += 1;
            if other / BLOCK != block {
                boundary[other] = true;
            }
        }
    }
    let mut blocks: Vec<_> = counts
        .into_iter()
        .map(|n| Block {
            input: Vec::with_capacity(n),
            external: 0,
        })
        .collect();
    for &(i, j, b) in input {
        if i != j && b != Branch::default() {
            blocks[owner(i, j).0].input.push((i, j, b));
        }
    }
    // External rows need no storage but still count toward the original
    // per-block fill budget, once per distinct remote endpoint.
    let mut seen = vec![usize::MAX; nodes];
    for (index, block) in blocks.iter_mut().enumerate() {
        for &(i, j, _) in &block.input {
            let (_, other) = owner(i, j);
            if other / BLOCK != index && seen[other] != index {
                seen[other] = index;
                block.external += 1;
            }
        }
    }
    Ok((blocks, boundary))
}

fn candidate<const TRACE: bool>(
    blocks: &[Block],
    boundary: &[bool],
    fixed: &[bool],
    rule: PivotRule,
    ground: Option<u32>,
    threads: usize,
    limit: Option<Limit>,
) -> Result<(Vec<Edge>, usize, Sweep)> {
    let mut graphs: Vec<_> = blocks
        .iter()
        .enumerate()
        .map(|(index, block)| {
            let base = index * BLOCK;
            let n = BLOCK.min(fixed.len() - base);
            (
                Graph::new(base, n, block.input.len(), block.external),
                Sweep::default(),
            )
        })
        .collect();
    let initial = limit.map(|l| {
        l.diagonals(
            fixed.len(),
            blocks.iter().flat_map(|b| b.input.iter().copied()),
        )
    });
    let jobs = graphs.iter_mut().zip(blocks);
    crate::linear::parallel_jobs(jobs, threads, |((graph, result), block)| {
        for &edge in &block.input {
            graph.accumulate(edge)?;
        }
        *result = sweep::<TRACE>(
            graph,
            boundary,
            rule,
            ground,
            block.external,
            initial.as_ref(),
        );
        Ok(())
    })?;
    drop(initial);
    let live = graphs.iter().map(|(g, _)| g.live).sum();
    let mut graph = Graph::new(0, fixed.len(), live, 0);
    let mut total = Sweep::default();
    for (block, result) in graphs {
        total.merge(result);
        // Each pair occurs once per block. Only block order matters for
        // parallel-edge sums, so sort just the final export.
        for edge in block.edges() {
            graph.accumulate(edge)?;
        }
    }
    let merged = limit.map(|l| l.diagonals(fixed.len(), graph.edges()));
    let local = total.count;
    total.merge(sweep::<TRACE>(
        &mut graph,
        fixed,
        rule,
        ground,
        0,
        merged.as_ref(),
    ));
    Ok((edges(graph), local, total))
}

#[cfg(test)]
mod differential {
    use super::*;
    use std::collections::{BTreeSet, VecDeque};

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
            verification: Verification::Exact,
            max_pivot_error: 0.,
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
        let mut graph = Graph::new(0, 8, 20, 0);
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
            graph.accumulate(edge).unwrap();
            add(&mut reference, edge);
        }
        let mut spokes = [(0, Branch::default()); MAX_STAR];
        let len = graph.star(7, &mut spokes);
        for available in [0, 1] {
            let (mut actual, mut expected) = (available, available);
            let accepted = eliminate(
                &mut graph,
                7,
                PivotRule::MaxTau(1.),
                None,
                &mut actual,
                &spokes[..len],
                None,
            )
            .is_some();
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

    #[test]
    fn zero_rtol_reduces_resistive_star_and_keeps_parallel_capacitance() {
        let input = [
            (0, 3, Branch { g: 1., c: 0. }),
            (1, 3, Branch { g: 2., c: 0. }),
            (2, 3, Branch { g: 3., c: 0. }),
            (1, 2, Branch { g: 0., c: 1e-9 }),
        ];
        let r = reduce(4, &input, &[1, 2], Some(0), FMAX, 0., 1).unwrap();
        assert_eq!(r.eliminated, 1);
        assert_eq!(
            r.edges,
            [
                (0, 1, Branch { g: 1. / 3., c: 0. }),
                (0, 2, Branch { g: 0.5, c: 0. }),
                (1, 2, Branch { g: 1., c: 1e-9 }),
            ]
        );
    }

    #[test]
    fn zero_rtol_reduces_slow_common_tau_stars_despite_roundoff() {
        // Each pair of cross products has matching, nonzero FMA residuals.
        let mut input = Vec::new();
        for block in 0..20 {
            let center = (block * BLOCK + 3) as u32;
            for (port, g) in [(0, 1.1), (1, 2.2), (2, 4.4)] {
                input.push((port, center, Branch { g, c: g * 0.125 }));
            }
        }
        let run = |threads| reduce(NODES, &input, &[1, 2], Some(0), FMAX, 0., threads).unwrap();
        let r = run(1);
        assert_same(&r, &run(20));
        assert_eq!((r.block_eliminated, r.eliminated), (20, 20));
        assert_eq!(r.edges.len(), 3);
        for (&(i, j, b), (p, q, product)) in
            r.edges.iter().zip([(0, 1, 2.), (0, 2, 4.), (1, 2, 8.)])
        {
            assert_eq!((i, j), (p, q));
            assert!((b.g - 20. * 1.1 * product / 7.).abs() < 1e-13);
            assert_eq!(b.c, b.g * 0.125);
        }
        assert!(r.delta_y.iter().any(|&(_, _, rel)| rel > 0.));
        assert!(r.delta_y.iter().all(|&(_, _, rel)| rel <= 1e-9));
    }

    #[test]
    fn exact_series_reduction_preserves_the_last_subnormal() {
        // Two identical arms in series halve both G and C. If either
        // nonzero component would round to zero, keep the original edges,
        // including their orientation and the sign of a zero capacitance.
        let tiny = f64::from_bits(1);
        for (g, c, expected) in [
            (tiny, -0., None),
            (2. * tiny, 0., Some((20. * tiny, 0.))),
            (1., tiny, None),
            (1., 2. * tiny, Some((10., 20. * tiny))),
        ] {
            let arm = Branch { g, c };
            let mut input = Vec::new();
            for block in 0..20 {
                let center = (block * BLOCK + 2) as u32;
                input.extend([(center, 1, arm), (0, center, arm)]);
            }
            let run = |threads| reduce(NODES, &input, &[1], Some(0), FMAX, 0., threads).unwrap();
            let r = run(1);
            assert_same(&r, &run(20));
            if let Some((g, c)) = expected {
                assert_eq!((r.block_eliminated, r.eliminated), (20, 20));
                assert_eq!(r.edges.len(), 1);
                assert_eq!(edge_bits(&r.edges[0]), edge_bits(&(0, 1, Branch { g, c })));
            } else {
                assert_eq!((r.block_eliminated, r.eliminated), (0, 0));
                assert!(r
                    .edges
                    .iter()
                    .map(edge_bits)
                    .eq(input.iter().map(edge_bits)));
            }
        }
    }

    #[test]
    fn exact_products_distinguish_underflow_and_overflow() {
        let tiny = f64::from_bits(1);
        let large = f64::MAX;
        assert_ne!(exact_product(tiny, tiny), exact_product(tiny, 2. * tiny));
        assert_ne!(exact_product(large, 2.), exact_product(large, 3.));
        assert_eq!(
            exact_product(tiny, large),
            exact_product(2. * tiny, large / 2.)
        );
    }

    #[test]
    fn zero_rtol_rejects_unequal_cross_products_that_round_equal() {
        // Both rounded products agree on each arm, but 0.1 and 0.9 are
        // not exactly proportional to 1 and 9 in binary64.
        let input = [
            (0, 2, Branch { g: 1., c: 0.1 }),
            (1, 2, Branch { g: 9., c: 0.9 }),
        ];
        let r = reduce(3, &input, &[1], Some(0), 0.01, 0., 1).unwrap();
        assert_eq!(r.eliminated, 0);
        assert_eq!(r.edges, input);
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
    fn four_way_time_constant_cutoff_includes_equality() {
        // Identical arms make C/G exact, so only the cutoff decides which
        // series pairs collapse. The other 19 blocks connect ports 0 and 1.
        let cutoff = 0.1 / (std::f64::consts::TAU * FMAX);
        let mut input = Vec::new();
        for (port, c) in [(2, cutoff.next_down()), (3, cutoff), (4, cutoff.next_up())] {
            let center = port + 10;
            let arm = Branch { g: 1., c };
            input.extend([(port, center, arm), (center, 0, arm)]);
        }
        let r = four_way(input, 5, Some(0));
        assert_eq!((r.block_eliminated, r.eliminated), (21, 21));
        let pairs: Vec<_> = r.edges.iter().map(|&(i, j, _)| (i, j)).collect();
        assert_eq!(pairs, [(0, 1), (0, 2), (0, 3), (0, 14), (4, 14)]);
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

    #[test]
    fn exact_common_ratio_survives_unrelated_rounding_of_star_totals() {
        let scale = (1_u64 << 52) as f64;
        let input = [
            (
                2,
                0,
                Branch {
                    g: 3. * scale,
                    c: scale,
                },
            ),
            (1, 2, Branch { g: 3., c: 1. }),
            (0, 1, Branch { g: 0., c: 1. }),
            (1, 3, Branch { g: 1., c: -0. }),
        ];
        let run = |threads| reduce(4, &input, &[1, 3], Some(0), 1., 0., threads).unwrap();
        let r = run(1);
        assert_same(&r, &run(20));
        assert_eq!(r.eliminated, 1);
        assert_eq!(edge_bits(&r.edges[1]), edge_bits(&input[3]));
        assert!((r.edges[0].2.g - 3.).abs() < 2e-15);
        assert!((r.edges[0].2.c - 2.).abs() < 1e-15);
    }

    #[test]
    fn four_way_mesh_fill_and_recycled_edges_match_ordered_schur() {
        let mut input = Vec::new();
        for i in 0..49 {
            let g = 1. + f64::from(i % 5) / 8.;
            if i % 7 != 0 {
                input.push((i, i - 1, Branch { g, c: g * 1e-10 }));
            }
            if i >= 7 {
                input.push((i - 7, i, Branch { g, c: g * 1.2e-10 }));
            }
        }
        let result = four_way(input, 4, Some(0));
        assert!(result.eliminated > 19 + 10);
        assert!(result.delta_y.iter().all(|&(_, _, r)| r <= 1e-6));
    }
}
