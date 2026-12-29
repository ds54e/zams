//! Passive RC reduction. Node IDs (including the reference node) survive export.
//! The graph stores one parallel G,C pair per undirected edge in SI units.
#![forbid(unsafe_code)]

use crate::{error, Result};
use std::collections::{BTreeMap, BTreeSet};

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
    /// Distinct pivots refused for negative mutual capacitance in noise mode.
    pub rejected_clamps: usize,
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

#[derive(Default)]
struct PivotChecks<'a> {
    star: Option<Star<'a>>,
    // A block pivot can be revisited in the merged graph or a stricter retry.
    rejected_clamps: Option<BTreeSet<u32>>,
}

fn eliminate(
    graph: &mut Graph,
    k: u32,
    rule: PivotRule,
    reference: Option<(u32, &[bool])>,
    spare_edges: &mut usize,
    star: &[(u32, Branch)],
    checks: &mut PivotChecks<'_>,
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

    // For two or three resistive arms and a single grounded C, the exact
    // port matrix is diag(g) - g g^T / (G + s C). Its DC term is the usual
    // star mesh and Y'(0) 1 = C g/G. Splitting the shunt by these weights
    // preserves the whole row-sum moment, even if a negative mutual has
    // to be clipped. The missing pole still needs the AC accuracy check.
    let ground = reference.map(|(id, _)| id);
    // Two arms can also carry parallel C. Their contribution to the
    // mutual is wj^2 ci + wi^2 cj >= 0. Require full port verification
    // for clipping these mixed arms, whose errors can accumulate on a
    // shared rail in a probed multiport. A third signal is never ground.
    let allow_parallel_c = star_len == 3 && checks.star.is_none();
    let shunt = if matches!(rule, PivotRule::MaxTau(_))
        && matches!(star_len, 3 | 4)
        && star
            .iter()
            .filter(|(_, b)| b.g > 0. && (allow_parallel_c || b.c == 0.))
            .count()
            == star_len - 1
    {
        star.iter()
            .find(|&&(i, b)| Some(i) == ground && b.g == 0.)
            .map_or(0., |e| e.1.c)
    } else {
        0.
    };

    const PAIRS: usize = MAX_STAR * (MAX_STAR - 1) / 2;
    let mut updates = [(NONE, (0, 0, Branch::default())); PAIRS];
    let mut used = 0;
    // Round each division once and reuse that quotient for every pair.
    let mut weights = [0.; MAX_STAR];
    for (w, (_, b)) in weights.iter_mut().zip(star) {
        *w = b.g / g;
        if shunt > 0. && b.g > 0. && *w * shunt == 0. {
            return None;
        }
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
            if shunt > 0. && next_c < 0. && next_c.is_finite() {
                clamped |= 1 << used;
                // Clipping changes the dissipative port response over the
                // noise band. Reject before committing any of the mesh.
                if let Some(rejected) = &mut checks.rejected_clamps {
                    rejected.insert(k);
                    return None;
                }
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
    if star_len == 4 && clamped != 0 {
        // A bare tee grows four edges into six. Also avoid widening the
        // port or block interface by turning one tap into two couplings.
        let (gnd, protected) = reference?;
        let taps = star
            .iter()
            .filter(|&&(i, _)| i != gnd && protected[i as usize])
            .count();
        let exposed = updates[..used]
            .iter()
            .filter(|&&(slot, (i, j, _))| {
                slot == NONE
                    && i != gnd
                    && j != gnd
                    && (protected[i as usize] || protected[j as usize])
            })
            .count();
        if fill > star_len || exposed > taps {
            return None;
        }
    }
    if let Some(check) = &mut checks.star {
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
    rejected_clamps: BTreeSet<u32>,
    rejected_star: bool,
    max_pivot_error: f64,
    count: usize,
    max_tau: f64,
}

impl Sweep {
    fn merge(&mut self, other: Self) {
        self.pivots.extend(other.pivots);
        self.rejected_clamps.extend(other.rejected_clamps);
        self.count += other.count;
        self.rejected_star |= other.rejected_star;
        self.max_tau = self.max_tau.max(other.max_tau);
        self.max_pivot_error = self.max_pivot_error.max(other.max_pivot_error);
    }
}

fn sweep<const TRACE: bool, const NOISE: bool>(
    graph: &mut Graph,
    protected: &[bool],
    rule: PivotRule,
    ground: Option<u32>,
    external: usize,
    diagonals: Option<&Diagonals>,
) -> Sweep {
    let mut checks = PivotChecks {
        star: diagonals.map(Star::new),
        rejected_clamps: NOISE.then(BTreeSet::new),
    };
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
            ground.map(|id| (id, protected)),
            &mut spare_edges,
            star,
            &mut checks,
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
    result.rejected_clamps = checks.rejected_clamps.unwrap_or_default();
    if let Some(check) = checks.star {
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
/// With positive rtol, a grounded shunt can be split among two RC arms or
/// three resistive arms. This preserves DC and the first row-sum moment.
/// A tee requiring clipping may not grow the graph or its port interface.
/// Clipping mixed RC arms requires the full port comparison.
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
    Ok(reduce_impl::<false, false>(nodes, input, ports, ground, fmax, rtol, threads)?.0)
}

/// Inline transient-noise reduction at the caller's guarded band edge.
/// Reject every star that would require clipping a negative mutual C.
pub fn reduce_for_noise(
    nodes: usize,
    input: &[Edge],
    ports: &[u32],
    ground: Option<u32>,
    fmax: f64,
    rtol: f64,
    threads: usize,
) -> Result<Reduction> {
    Ok(reduce_impl::<false, true>(nodes, input, ports, ground, fmax, rtol, threads)?.0)
}

/// Apply the same no-clipping noise guard while recording accepted wire pivots.
pub fn reduce_for_noise_with_pullback(
    nodes: usize,
    input: &[Edge],
    ports: &[u32],
    ground: Option<u32>,
    fmax: f64,
    rtol: f64,
    threads: usize,
) -> Result<(Reduction, Pullback)> {
    reduce_impl::<true, true>(nodes, input, ports, ground, fmax, rtol, threads)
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
    reduce_impl::<true, false>(nodes, input, ports, ground, fmax, rtol, threads)
}

fn reduce_impl<const TRACE: bool, const NOISE: bool>(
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
    let mut rejected_clamps = BTreeSet::new();
    'retry: while attempts > 0 {
        attempts -= 1;
        let (edges, block_eliminated, total) =
            candidate::<TRACE, NOISE>(&blocks, &boundary, &fixed, rule, ground, threads, limit)?;
        rejected_clamps.extend(total.rejected_clamps);
        let eliminated = total.count;
        // Keep the input verbatim and skip verification of an unchanged network.
        if eliminated == 0 && !total.rejected_star && matches!(rule, PivotRule::MaxTau(_)) {
            break;
        }
        let mut reduced_order = check::Order::default();
        let mut delta_y = [(0., 0., 0.); 4];
        let mut batch = std::collections::VecDeque::new();
        for (index, factor) in factors.into_iter().enumerate() {
            let freq = fmax * factor;
            // After a successful first check both symbolic patterns are known.
            // Publish comparisons and errors in frequency order. On rejection
            // discard speculative results beyond the same prefix as serial.
            if index == 1 && originals.len() == 1 && threads > 1 {
                batch = check::probe_batch(
                    [(input, &original_order), (&edges, &reduced_order)],
                    &fixed,
                    ground,
                    factors.map(|factor| fmax * factor),
                    threads,
                )?;
            }
            let (delta, rel) = if let Some(pair) = batch.pop_front() {
                let (reference, result) = pair?;
                originals.push(reference);
                result
            } else {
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
                originals[index].compare(&edges, &fixed, ground, freq, &mut reduced_order)?
            };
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
                rejected_clamps: rejected_clamps.len(),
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
            rejected_clamps: rejected_clamps.len(),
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

fn candidate<const TRACE: bool, const NOISE: bool>(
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
        *result = sweep::<TRACE, NOISE>(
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
    total.merge(sweep::<TRACE, NOISE>(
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
#[path = "ticer_differential_tests.rs"]
mod differential;

#[cfg(test)]
mod grounded_tee {
    use super::*;

    const FMAX: f64 = 1e9;
    const RTOL: f64 = 0.01;
    const FF: f64 = 1e-15;

    fn resistor(i: u32, j: u32, g: f64) -> Edge {
        (i, j, Branch { g, c: 0. })
    }

    fn shunt(i: u32, ff: f64) -> Edge {
        (0, i, Branch { g: 0., c: ff * FF })
    }

    fn verify(
        nodes: usize,
        input: &[Edge],
        ports: &[u32],
        counts: (usize, usize, usize),
    ) -> Reduction {
        let r = reduce(nodes, input, ports, Some(0), FMAX, RTOL, 1).unwrap();
        assert_eq!((r.eliminated, input.len(), r.edges.len()), counts);
        assert!(r
            .edges
            .iter()
            .all(|&(i, j, b)| b.validate(i, j, nodes).is_ok()));
        let shunts = |edges: &[Edge]| {
            edges
                .iter()
                .filter(|e| e.0 == 0)
                .map(|e| e.2.c)
                .sum::<f64>()
        };
        assert!((shunts(&r.edges) / shunts(input) - 1.).abs() < 1e-14);
        let mut fixed = vec![false; nodes];
        fixed[0] = true;
        for &p in ports {
            fixed[p as usize] = true;
        }
        let mut peak = 0_f64;
        for n in 0..=128 {
            let hz = FMAX * f64::from(n) / 128.;
            let (_, _, _, rel) =
                check::tests::baseline_compare(input, &r.edges, &fixed, Some(0), hz);
            assert!(
                rel <= RTOL && (n != 0 || rel < 1e-13),
                "{hz} Hz, error {rel:e}"
            );
            peak = peak.max(rel);
        }
        // Bound the entire band for these connected fixtures. With unit
        // port drive, the DC lift H has every branch drop <= 1. In the C
        // energy norm the AC lift V is no larger: (V-H)* G V is real by
        // DC orthogonality, so Re[(V-H)* C V] = 0 by internal KCL.
        // Thus each entry of Y(s)-Y(0) = s H^T C V is <= omega sum(C).
        // Re Y_ii >= Y_ii(0) >= conductance of any path to another port.
        let caps = |edges: &[Edge]| edges.iter().map(|e| e.2.c).sum::<f64>();
        let min_g = input
            .iter()
            .map(|e| e.2.g)
            .filter(|&g| g > 0.)
            .fold(f64::INFINITY, f64::min);
        let path_r = (nodes - 2) as f64 / min_g;
        let bound = std::f64::consts::TAU * FMAX * (caps(input) + caps(&r.edges)) * path_r;
        assert!(0. < peak && peak <= bound && bound <= RTOL);
        eprintln!(
            "{}/{} non-ground nodes removed, {} -> {} branches, peak {peak:e}, bound {bound:e}",
            r.eliminated,
            nodes - 1,
            input.len(),
            r.edges.len()
        );
        r
    }

    #[test]
    fn noise_refuses_clipping_in_both_sweeps_and_counts_each_pivot_once() {
        let input = [resistor(1, 3, 1.), resistor(2, 3, 1.), shunt(3, 1.)];
        let ports = [1, 2];
        let ordinary = reduce(4, &input, &ports, Some(0), FMAX, RTOL, 1).unwrap();
        assert_eq!((ordinary.eliminated, ordinary.rejected_clamps), (1, 0));
        for workers in [1, 4] {
            let r = reduce_for_noise(4, &input, &ports, Some(0), FMAX, RTOL, workers).unwrap();
            assert_eq!((r.eliminated, r.rejected_clamps), (0, 1));
            assert_eq!(r.edges, input);
            // Existing mutual C can absorb the negative first-order term.
            let mut covered = input.to_vec();
            covered.push((1, 2, Branch { g: 0., c: FF }));
            let r = reduce_for_noise(4, &covered, &ports, Some(0), FMAX, RTOL, workers).unwrap();
            assert_eq!((r.eliminated, r.rejected_clamps), (1, 0));
            assert_eq!(r.edges.last().unwrap().2.c, FF - 0.25 * FF);
        }
    }

    #[test]
    fn ticer_noise_streams_follow_cards_and_mesh_pairs_across_reordering() -> Result<()> {
        use crate::{CircuitBuilder, GROUND};
        let streams = |reverse: bool, noise: bool| -> Result<Vec<u64>> {
            let mut b = CircuitBuilder::default();
            for name in if reverse {
                ["x.r2", "x.r1"]
            } else {
                ["x.r1", "x.r2"]
            } {
                let p = b.node("a");
                b.resistor(p, GROUND, 10.);
                b.record_sens_resistor(name, 10., 1.);
            }
            for (p, n) in if reverse {
                [("c", "a"), ("bc", "a"), ("c", "ab")]
            } else {
                [("ab", "c"), ("a", "bc"), ("a", "c")]
            } {
                let (p, n) = (b.node(p), b.node(n));
                b.resistor(p, n, 10.);
            }
            if noise {
                b.bind_ticer_noise_streams(2)?;
            }
            let c = b.build()?;
            let x = c.initial();
            let keys = std::cell::RefCell::new(Vec::new());
            c.scatter_white_noise(0., &x, &[], None, &mut x.clone(), |key, _| {
                keys.borrow_mut().push(key);
                0.
            })?;
            Ok(keys.into_inner())
        };
        assert_eq!(streams(false, false)?, [0, 2, 4, 6, 8]);
        let keys = streams(false, true)?;
        assert!(keys.iter().all(|key| key & 1 == 0));
        assert_eq!(keys.iter().collect::<BTreeSet<_>>().len(), 5);
        assert_eq!(
            streams(true, true)?,
            [keys[1], keys[0], keys[4], keys[3], keys[2]]
        );
        Ok(())
    }

    #[test]
    fn ticer_rejects_duplicate_mesh_noise_keys() {
        let mut b = crate::CircuitBuilder::new();
        let (a, tap) = (b.node("a"), b.node("tap"));
        b.resistor(a, tap, 10.);
        b.resistor(tap, crate::GROUND, 20.);
        b.resistor(tap, a, 30.);
        let err = b.bind_ticer_noise_streams(0).unwrap_err();
        assert!(err.to_string().contains("duplicate TICER noise stream key"));
    }

    #[test]
    fn ticer_flicker_keys_end_before_the_first_diode_law() -> Result<()> {
        use crate::{CircuitBuilder, DiodeModel, ResistorNoise, GROUND};
        let mut b = CircuitBuilder::new();
        let (a, d) = (b.node("a"), b.node("d"));
        // The builder API can supply a disabled model with nonzero KF.
        for (name, enabled, kf) in [("roff", false, 1.), ("rzero", true, 0.), ("ron", true, 1.)] {
            b.resistor(a, GROUND, 10.);
            b.record_sens_resistor(name, 10., 1.);
            b.set_last_resistor_noise(ResistorNoise {
                enabled,
                kf,
                af: 1.,
                ef: 1.,
                copies: 1.,
            });
        }
        b.diode_model(
            d,
            GROUND,
            DiodeModel {
                kf: 1.,
                ..Default::default()
            },
        )?;
        b.resistor(a, d, 20.);
        b.bind_ticer_noise_streams(3)?;
        let c = b.build()?;
        let x = c.initial();
        let mut laws = Vec::new();
        c.transient_device_noise(&x, crate::noise::Flicker::Collect(&mut laws))?;
        // Even at zero bias the active resistor keeps its place in the bank.
        assert_eq!(laws.iter().map(|l| l.0).collect::<Vec<_>>(), [a, d]);
        let white = std::cell::RefCell::new(Vec::new());
        c.scatter_white_noise(0., &x, &[], None, &mut x.clone(), |key, _| {
            white.borrow_mut().push(key);
            0.
        })?;
        let white = white.into_inner();
        let mut keys = c.ticer_flicker_streams();
        let key = keys.next().unwrap();
        assert!(!white.contains(&key));
        assert_eq!(key, white[2] | 1);
        assert_eq!(keys.next(), None);
        Ok(())
    }

    #[test]
    fn asymmetric_tee_keeps_dc_and_each_shunt_moment_only_within_tolerance() {
        let input = [
            resistor(4, 1, 1.),
            resistor(4, 2, 2.),
            resistor(4, 3, 1.),
            shunt(4, 4.),
            shunt(1, 1.),
            shunt(2, 1.),
            shunt(3, 1.),
        ];
        let ports = [1, 2, 3];
        let r = verify(5, &input, &ports, (1, 7, 6));
        assert_eq!(
            r.edges,
            [
                shunt(1, 2.),
                shunt(2, 3.),
                shunt(3, 2.),
                resistor(1, 2, 0.5),
                resistor(1, 3, 0.25),
                resistor(2, 3, 0.5),
            ]
        );
        let (traced, tape) =
            reduce_with_pullback(5, &input, &ports, Some(0), FMAX, RTOL, 4).unwrap();
        assert_eq!(traced.edges, r.edges);
        let seed = Branch { g: 0., c: 1. };
        let grad = tape.reverse([(0, 2, seed), (1, 2, seed), (1, 3, seed), (2, 3, seed)]);
        assert_eq!(grad.get(4, 0).c, 0.5);
        for tol in [0., 1e-8] {
            assert_eq!(
                reduce(5, &input, &ports, Some(0), FMAX, tol, 1)
                    .unwrap()
                    .edges,
                input
            );
        }
        // The large-port path also checks the exact local star before
        // committing. Unconnected ports change only the verification mode.
        let many: Vec<_> = (1..=514).filter(|&i| i != 4).collect();
        let sampled = reduce(515, &input, &many, Some(0), FMAX, RTOL, 1).unwrap();
        assert_eq!(sampled.verification, Verification::Sampled16);
        assert_eq!(sampled.edges, r.edges);
        assert!(sampled.max_pivot_error > 0. && sampled.max_pivot_error <= RTOL);
        // A capacitor to a fixed signal cannot be treated as a shunt.
        assert_eq!(
            reduce(5, &input, &[0, 1, 2, 3], None, FMAX, RTOL, 1)
                .unwrap()
                .edges,
            input
        );
    }

    #[test]
    fn two_rc_arms_split_only_the_grounded_capacitance() {
        let input = [
            (1, 3, Branch { g: 1., c: FF }),
            (2, 3, Branch { g: 3., c: FF }),
            shunt(3, 8.),
            shunt(1, 1.),
            shunt(2, 1.),
        ];
        let r = verify(4, &input, &[1, 2], (1, 5, 3));
        assert_eq!(r.edges, [shunt(1, 3.), shunt(2, 7.), resistor(1, 2, 0.75)]);
        let many: Vec<_> = (1..=514).filter(|&i| i != 3).collect();
        let sampled = reduce(515, &input, &many, Some(0), FMAX, RTOL, 1).unwrap();
        assert_eq!(sampled.verification, Verification::Sampled16);
        assert_eq!(sampled.edges, input);
    }

    #[test]
    fn three_dimensional_mesh_with_interlayer_coupling() {
        let mut input = Vec::new();
        for i in 1..=27 {
            input.push(shunt(i, 1.));
            for stride in [1, 3, 9] {
                if (i - 1) / stride % 3 != 0 {
                    input.push(resistor(i - stride, i, 4.));
                }
            }
        }
        for i in [2, 4, 6, 8] {
            input.push((
                i,
                28 - i,
                Branch {
                    g: 0.,
                    c: 0.25 * FF,
                },
            ));
        }
        let r = verify(28, &input, &[5, 23], (8, 85, 77));
        for edge in &input[81..] {
            assert!(r.edges.contains(edge));
        }
    }

    #[test]
    fn sar_clock_tree_with_eight_loaded_taps() {
        let mut input = vec![resistor(1, 17, 4.), resistor(17, 2, 4.)];
        let ports: Vec<_> = std::iter::once(1).chain(9..=16).collect();
        for i in 1..=17 {
            input.push(shunt(
                i,
                if (9..=16).contains(&i) {
                    2. + f64::from(i % 4)
                } else {
                    1.
                },
            ));
            if (3..=16).contains(&i) {
                input.push(resistor(i, 1 + (i - 1) / 2, 4.));
            }
        }
        verify(18, &input, &ports, (3, 33, 29));
    }
}
