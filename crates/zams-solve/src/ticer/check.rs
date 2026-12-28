//! Independent AC check. Small networks retain the exact upper triangle.
//! Large networks apply the port operator to a fixed block of voltages.
mod dense;
mod probes;
pub(super) mod star;
use super::{Edge, HybridRow};
use crate::{error, Complex64 as Y, Result};
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::rc::Rc;

type Key = (u32, u32);

impl super::Verification {
    pub(super) fn select(fixed: &[bool], ground: Option<u32>) -> Self {
        let ports = fixed.iter().filter(|&&b| b).count() - usize::from(ground.is_some());
        if ports > 512 {
            Self::Sampled16
        } else {
            Self::Exact
        }
    }
}

pub(super) enum Reference {
    Exact(Original),
    Probed(Vec<probes::Block>),
}

impl Reference {
    pub(super) fn new(
        verification: super::Verification,
        edges: &[Edge],
        fixed: &[bool],
        ground: Option<u32>,
        hz: f64,
        previous: Option<&Self>,
        plan: &mut Order,
    ) -> Result<Self> {
        if verification == super::Verification::Sampled16 {
            return probes::response(edges, fixed, ground, hz, plan).map(Self::Probed);
        }
        let previous = match previous {
            Some(Self::Exact(old)) => Some(old),
            _ => None,
        };
        Original::new(edges, fixed, ground, hz, previous, plan).map(Self::Exact)
    }

    pub(super) fn compare(
        &self,
        edges: &[Edge],
        fixed: &[bool],
        ground: Option<u32>,
        hz: f64,
        plan: &mut Order,
    ) -> Result<(f64, f64)> {
        match self {
            Self::Exact(old) => compare(old, edges, fixed, ground, hz, plan),
            Self::Probed(old) => {
                let new = probes::response(edges, fixed, ground, hz, plan)?;
                probes::compare(old, &new)
            }
        }
    }
}

type Batch = std::collections::VecDeque<Result<(Reference, (f64, f64))>>;

// Each job owns a numeric factor and a block of sixteen probe voltages.
// Only batch bounded replays. Small graphs amortize little dispatch cost,
// and the largest networks must keep a single workspace.
pub(super) fn probe_batch(
    networks: [(&[Edge], &Order); 2],
    fixed: &[bool],
    ground: Option<u32>,
    hz: [f64; 4],
    threads: usize,
) -> Result<Batch> {
    if !(4096..=65536).contains(&fixed.len())
        || networks.iter().any(|(_, plan)| {
            plan.probes
                .as_ref()
                .is_none_or(|f| f.entries.len() > 262144)
        })
    {
        return Ok(Batch::new());
    }
    // Alternate original and reduced for each remaining frequency.
    let mut jobs = [const { None }; 6];
    crate::linear::parallel_jobs(jobs.iter_mut().enumerate(), threads, |(job, slot)| {
        let (edges, order) = networks[job % 2];
        *slot = Some(probes::response(
            edges,
            fixed,
            ground,
            hz[1 + job / 2],
            &mut order.clone(),
        ));
        Ok(())
    })?;
    let pairs = jobs.as_chunks_mut::<2>().0.iter_mut().map(|[a, b]| {
        let old = a.take().unwrap()?;
        let new = b.take().unwrap()?;
        let error = probes::compare(&old, &new)?;
        Ok((Reference::Probed(old), error))
    });
    Ok(pairs.collect())
}

pub(super) struct Original {
    keys: Rc<Vec<Key>>,
    values: Vec<Y>,
}

// One per edge list. A zero caused by underflow can change the graph,
// so cache the exact minimum-degree order only for a complete pattern.
#[derive(Clone, Default)]
pub(super) struct Order {
    ids: Vec<u32>,
    probes: Option<probes::Factors>,
    complete: bool,
    pub stats: super::KronStats,
    measured: bool,
    #[cfg(test)]
    sparse_pairs: u64,
}

// None distinguishes absent or eliminated nodes from live, isolated nodes.
// A zero-degree internal node must still contribute a pivot to the plan.
type Row = Option<HybridRow<Y>>;

#[derive(Default)]
struct MinDegreeQueue {
    heap: BinaryHeap<Reverse<(usize, u32)>>,
    live: usize,
}

impl MinDegreeQueue {
    fn build(graph: &[Row], fixed: &[bool]) -> Self {
        let heap: BinaryHeap<_> = graph
            .iter()
            .enumerate()
            .filter_map(|(i, row)| {
                let row = row.as_ref()?;
                (!fixed[i]).then(|| {
                    let id = u32::try_from(i).expect("node count bounded by MAX_RECORDS");
                    Reverse((row.len(), id))
                })
            })
            .collect();
        Self {
            live: heap.len(),
            heap,
        }
    }

    fn pop(&mut self, graph: &[Row]) -> Option<u32> {
        while let Some(Reverse((degree, i))) = self.heap.pop() {
            // Even if the degree changed back, this is the correct key.
            // Taking the pivot row invalidates every duplicate.
            if graph[i as usize]
                .as_ref()
                .is_some_and(|row| row.len() == degree)
            {
                self.live -= 1;
                return Some(i);
            }
        }
        None
    }

    fn update(&mut self, graph: &[Row], fixed: &[bool], star: &[(u32, Y, usize)]) {
        for &(i, _, before) in star {
            if !fixed[i as usize] {
                let degree = graph[i as usize].as_ref().unwrap().len();
                if degree != before {
                    self.heap.push(Reverse((degree, i)));
                }
            }
        }
        // Rebuild only between pivots, when all degrees are final. Limit
        // stale keys to one per remaining pivot plus a small tail.
        if self.heap.len() > 2 * self.live + 64 {
            *self = Self::build(graph, fixed);
        }
    }
}

fn put(graph: &mut [Row], i: u32, j: u32, y: Y) {
    graph[i as usize].get_or_insert_default().insert(j, y);
    graph[j as usize].get_or_insert_default().insert(i, y);
}

// Ground is never pivoted or exported. Store its arms only at the opposite
// endpoints, still in ID order for the pivot and diagonal sums. This avoids
// maintaining a tree of every grounded capacitor in the network.
fn accumulate(graph: &mut [Row], i: u32, j: u32, ground: Option<u32>, y: Y) -> (bool, Y) {
    let (a, b) = if Some(i) == ground { (j, i) } else { (i, j) };
    let row = graph[a as usize].get_or_insert_default();
    let old = row.get(b);
    let sum = old.unwrap_or_default() + y;
    row.insert(b, sum);
    if Some(b) != ground {
        graph[b as usize].get_or_insert_default().insert(a, sum);
    }
    (old.is_none(), sum)
}

fn size(y: Y) -> f64 {
    y.re.abs().max(y.im.abs())
}

// Divide the larger arm first. Scaling a tiny arm by the pivot can
// underflow even when the final branch is normal.
fn series(a: Y, b: Y, pivot: Y) -> Y {
    let (large, small) = if size(a) >= size(b) { (a, b) } else { (b, a) };
    (large / pivot) * small
}

impl super::KronStats {
    fn record(&mut self, degree: usize, grounded: bool) {
        self.pivots += 1;
        self.max_degree = self.max_degree.max(degree);
        self.nnz_lu += 2 * (degree + 1 - usize::from(grounded));
    }
}

fn response(
    edges: &[Edge],
    fixed: &[bool],
    ground: Option<u32>,
    hz: f64,
    plan: &mut Order,
) -> Result<(usize, impl Iterator<Item = (Key, Y)>)> {
    // Allow 3 GiB for active adjacency at 768 bytes per undirected edge.
    const MAX_EDGES: usize = 4 * 1024 * 1024;
    let nodes = u32::try_from(fixed.len()).map_err(|_| error("invalid TICER node count"))?;
    let mut graph: Vec<Row> = std::iter::repeat_with(|| None).take(fixed.len()).collect();
    let mut nnz = 0usize;
    let mut complete = true;
    let omega = std::f64::consts::TAU * hz;
    for &(i, j, b) in edges {
        let y = Y::new(b.g, omega * b.c);
        if i == j || y == Y::default() {
            complete &= i == j || b.c == 0.;
            continue;
        }
        let (added, sum) = accumulate(&mut graph, i, j, ground, y);
        nnz += usize::from(added);
        if nnz > MAX_EDGES || !sum.is_finite() {
            return Err(error(
                "TICER port check exceeds numerical or storage budget",
            ));
        }
    }
    let replay = complete && plan.complete;
    let mut order = if replay {
        MinDegreeQueue::default()
    } else {
        plan.ids.clear();
        MinDegreeQueue::build(&graph, fixed)
    };
    let internal = if replay { plan.ids.len() } else { order.live };
    let initial = internal + fixed.iter().filter(|&&b| b).count();
    let mut stats = super::KronStats::default();
    let mut star = Vec::new();
    loop {
        let k = if replay {
            let Some(&k) = plan.ids.get(stats.pivots) else {
                break;
            };
            k
        } else if let Some(k) = order.pop(&graph) {
            plan.ids.push(k);
            k
        } else {
            break;
        };
        let degree = graph[k as usize].as_ref().unwrap().len();
        // Once even the minimum-degree pivot spills, repeated tree lookups
        // dominate. Pack just the remaining graph, including fixed nodes.
        if degree > super::FLAT_LIMIT && initial - stats.pivots <= dense::MAX_NODES {
            nnz = dense::finish(&mut graph, fixed, ground, &mut plan.ids, &mut stats)?;
            break;
        }
        let row = graph[k as usize].take().unwrap();
        let grounded = ground.is_some_and(|g| row.get(g).is_some());
        stats.record(degree, grounded);
        // Every pair of neighbors will occupy one entry after this pivot,
        // even when the clique overlaps existing edges.
        let pairs = degree as u64 * degree.saturating_sub(1) as u64 / 2;
        if pairs > MAX_EDGES as u64 {
            return Err(error("AC Kron fill exceeds the exact check edge budget"));
        }
        #[cfg(test)]
        {
            plan.sparse_pairs += pairs;
        }
        star.clear();
        let mut pivot = Y::default();
        for (i, y) in row.iter() {
            pivot += y;
            if Some(i) == ground {
                star.push((i, y, 0));
                continue;
            }
            let other = graph[i as usize].as_mut().unwrap();
            star.push((i, y, other.len()));
            other.remove(k);
        }
        if degree > 1 && (pivot == Y::default() || !pivot.is_finite()) {
            return Err(error("invalid AC Kron pivot"));
        }
        nnz -= degree;
        for (index, &(i, a, _)) in star.iter().enumerate() {
            for &(j, b, _) in &star[index + 1..] {
                let (added, next) = accumulate(&mut graph, i, j, ground, series(a, b, pivot));
                nnz += usize::from(added);
                if nnz > MAX_EDGES {
                    return Err(error("AC Kron fill exceeds the exact check edge budget"));
                }
                if !next.is_finite() {
                    return Err(error("nonfinite TICER port response"));
                }
            }
        }
        if !replay {
            order.update(&graph, fixed, &star);
        }
    }
    plan.complete = complete;
    if !plan.measured {
        plan.stats = stats;
        plan.measured = true;
    }
    // One diagonal per signal port and one off-diagonal per non-ground edge.
    let mut entries = nnz;
    for row in graph.iter().flatten() {
        // If a row has a ground arm, its slot accounts for the diagonal.
        entries += usize::from(ground.is_none_or(|g| row.get(g).is_none()));
    }
    // Consume rows in node order. Only the original response is cached.
    let rows = (0..nodes).zip(graph).filter_map(move |(i, row)| {
        if Some(i) == ground {
            return None;
        }
        row.map(|row| (i, row))
    });
    let matrix = rows.flat_map(move |(i, row)| {
        let diag = row.iter().fold(Y::default(), |sum, (_, y)| sum + y);
        let off_diag = row
            .into_entries()
            .filter(move |&(j, _)| i < j && Some(j) != ground)
            .map(move |(j, y)| ((i, j), y * -1.));
        std::iter::once(((i, i), diag)).chain(off_diag)
    });
    Ok((entries, matrix))
}

impl Original {
    pub(super) fn new(
        edges: &[Edge],
        fixed: &[bool],
        ground: Option<u32>,
        hz: f64,
        previous: Option<&Self>,
        plan: &mut Order,
    ) -> Result<Self> {
        let (len, matrix) = response(edges, fixed, ground, hz, plan)?;
        // Usually only values change. Allocate a new key vector only on
        // the first mismatch (underflow can change the sparsity pattern).
        let mut shared = previous
            .map(|old| &old.keys)
            .filter(|keys| keys.len() == len);
        let mut keys = Vec::with_capacity(if shared.is_some() { 0 } else { len });
        let mut values = Vec::with_capacity(len);
        for (index, (key, y)) in matrix.enumerate() {
            if let Some(old) = shared {
                if old[index] != key {
                    keys.reserve(len);
                    keys.extend_from_slice(&old[..index]);
                    shared = None;
                }
            }
            if shared.is_none() {
                keys.push(key);
            }
            values.push(y);
        }
        debug_assert_eq!(values.len(), len);
        let keys = shared.cloned().unwrap_or_else(|| Rc::new(keys));
        Ok(Self { keys, values })
    }
}

pub(super) fn compare(
    original: &Original,
    reduced: &[Edge],
    fixed: &[bool],
    ground: Option<u32>,
    hz: f64,
    plan: &mut Order,
) -> Result<(f64, f64)> {
    let entries = original
        .keys
        .iter()
        .copied()
        .zip(original.values.iter().copied());
    let mut reference = vec![0_f64; fixed.len()];
    for ((i, j), y) in entries.clone() {
        let magnitude = y.abs();
        if !magnitude.is_finite() {
            return Err(error("nonfinite reference port admittance"));
        }
        for row in [i, j] {
            reference[row as usize] = reference[row as usize].max(magnitude);
        }
    }
    let mut delta = 0f64;
    let mut relative = 0_f64;
    let mut measure = |(i, j): (u32, u32), y: Y| -> Result<()> {
        let difference = y.abs();
        if !difference.is_finite() {
            return Err(error("nonfinite port admittance difference"));
        }
        delta = delta.max(difference);
        if difference > 0. {
            relative = relative.max(difference / reference[i as usize].min(reference[j as usize]));
        }
        Ok(())
    };
    // Merge the sparse upper triangles, treating absent entries as zero.
    let (_, matrix) = response(reduced, fixed, ground, hz, plan)?;
    let mut reduced = matrix.peekable();
    for (key, mut y) in entries {
        while let Some((k, v)) = reduced.next_if(|&(k, _)| k < key) {
            measure(k, Y::default() - v)?;
        }
        if let Some((_, v)) = reduced.next_if(|&(k, _)| k == key) {
            y -= v;
        }
        measure(key, y)?;
    }
    for (k, v) in reduced {
        measure(k, Y::default() - v)?;
    }
    Ok((delta, relative))
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;
    use crate::ticer::Branch;
    use crate::ticer::KronStats;
    use std::collections::BTreeMap;

    type Matrix = BTreeMap<Key, Y>;

    // Test oracle: recompute the minimum from all current degrees at each
    // step and materialize the upper triangle, without replay or streaming.
    fn baseline_matrix(
        input: &[Edge],
        fixed: &[bool],
        ground: Option<u32>,
        hz: f64,
    ) -> (KronStats, Matrix) {
        let mut rows = BTreeMap::<u32, BTreeMap<u32, Y>>::new();
        for &(i, j, b) in input {
            let y = Y::new(b.g, (std::f64::consts::TAU * hz) * b.c);
            if i != j && y != Y::default() {
                *rows.entry(i).or_default().entry(j).or_default() += y;
                *rows.entry(j).or_default().entry(i).or_default() += y;
            }
        }
        let mut stats = KronStats::default();
        while let Some((degree, k)) = rows
            .iter()
            .filter(|&(&i, _)| !fixed[i as usize])
            .map(|(&i, row)| (row.len(), i))
            .min()
        {
            let star = rows.remove(&k).unwrap();
            stats.pivots += 1;
            stats.max_degree = stats.max_degree.max(degree);
            stats.nnz_lu += 2 * (1 + star.keys().filter(|&&i| Some(i) != ground).count());
            let pivot = star.values().fold(Y::default(), |acc, &v| acc + v);
            let size = |y: Y| y.re.abs().max(y.im.abs());
            for (&i, &a) in &star {
                rows.get_mut(&i).unwrap().remove(&k);
                for (&j, &b) in star.range(i + 1..) {
                    let y = if size(a) >= size(b) {
                        (a / pivot) * b
                    } else {
                        (b / pivot) * a
                    };
                    *rows.get_mut(&i).unwrap().entry(j).or_default() += y;
                    *rows.get_mut(&j).unwrap().entry(i).or_default() += y;
                }
            }
        }
        let mut matrix = Matrix::new();
        for (i, row) in rows {
            if Some(i) != ground {
                let diag = row.values().fold(Y::default(), |acc, &v| acc + v);
                matrix.insert((i, i), diag);
                for (j, v) in row {
                    if i < j && Some(j) != ground {
                        matrix.insert((i, j), v * -1.);
                    }
                }
            }
        }
        (stats, matrix)
    }

    pub(in crate::ticer) fn baseline_compare(
        input: &[Edge],
        edges: &[Edge],
        fixed: &[bool],
        ground: Option<u32>,
        hz: f64,
    ) -> (KronStats, KronStats, f64, f64) {
        let (original, mut left) = baseline_matrix(input, fixed, ground, hz);
        let (reduced, right) = baseline_matrix(edges, fixed, ground, hz);
        let mut norms = vec![0_f64; fixed.len()];
        for (&(i, j), y) in &left {
            for k in [i, j] {
                norms[k as usize] = norms[k as usize].max(y.abs());
            }
        }
        for (key, y) in right {
            *left.entry(key).or_default() -= y;
        }
        let (mut abs, mut rel) = (0_f64, 0_f64);
        for ((i, j), y) in left {
            let delta = y.abs();
            abs = abs.max(delta);
            if delta > 0. {
                rel = rel.max(delta / norms[i as usize].min(norms[j as usize]));
            }
        }
        (original, reduced, abs, rel)
    }

    #[test]
    fn stale_queue_is_bounded_and_ties_use_node_id() {
        let fixed = [false, false, true];
        let mut graph: [Row; 3] = std::array::from_fn(|_| Some(HybridRow::default()));
        let mut order = MinDegreeQueue::build(&graph, &fixed);
        let y = Y::new(1., 0.);
        let mut rebuilt = false;
        for n in 0..200 {
            let before = graph[0].as_ref().unwrap().len();
            if n % 2 == 0 {
                put(&mut graph, 0, 2, y);
            } else {
                graph[0].as_mut().unwrap().remove(2);
                graph[2].as_mut().unwrap().remove(0);
            }
            order.update(&graph, &fixed, &[(0, y, before), (2, y, before)]);
            assert!(order.heap.len() <= 2 * order.live + 64);
            rebuilt |= order.heap.len() == order.live;
        }
        assert!(rebuilt);
        for i in [0, 1] {
            assert_eq!(order.pop(&graph), Some(i));
            graph[i as usize] = None;
        }
        assert_eq!(order.pop(&graph), None);
    }

    #[test]
    fn streamed_entries_match_ordered_maps_through_rebuild_and_replay() {
        // Peeling leaves keeps queuing lower degrees for the same hub.
        // Include an isolated component and a port row that spills on fill.
        let mut fixed = vec![false; 202];
        fixed[..35].fill(true);
        let mut input = vec![(200, 201, Branch { g: 1., c: 0. })];
        for i in (0..199).rev() {
            let g = 0.1 + f64::from(i) / 17.;
            input.push((199, i, Branch { g, c: g * 1e-12 }));
        }
        for ground in [Some(1), None] {
            let mut plan = Order::default();
            for hz in [1e3, 1e6] {
                let (stats, expected) = baseline_matrix(&input, &fixed, ground, hz);
                let (len, entries) = response(&input, &fixed, ground, hz, &mut plan).unwrap();
                assert_eq!(stats, plan.stats);
                assert_eq!(len, expected.len());
                let bits = |(key, y): (Key, Y)| (key, y.re.to_bits(), y.im.to_bits());
                assert!(entries.map(bits).eq(expected.into_iter().map(bits)));
            }
        }
    }

    #[test]
    fn mx_grid_500_loads_keeps_the_exact_matrix_with_bounded_sparse_work() -> Result<()> {
        // Same first-use IDs as the inline 60 x 60 deck. Keep the supply,
        // probe v(v30_30), 500 MOS drains and reference node fixed.
        const N: u32 = 60;
        const VDD: u32 = N * N;
        const GND: u32 = VDD + 1;
        let mut ids = BTreeMap::new();
        let mut node = |i| {
            let next = ids.len() as u32;
            *ids.entry(i).or_insert(next)
        };
        let wire = Branch { g: 2., c: 0. };
        let shunt = Branch { g: 0., c: 1e-14 };
        let mut input = vec![(node(VDD), node(0), Branch { g: 20., c: 0. })];
        for i in 0..N * N {
            if i % N + 1 < N {
                input.push((node(i), node(i + 1), wire));
            }
            if i + N < N * N {
                input.push((node(i), node(i + N), wire));
            }
            input.push((node(i), node(GND), shunt));
        }
        let mut fixed = vec![false; ids.len()];
        for i in [VDD, GND, 30 * N + 30]
            .into_iter()
            .chain((0..500).map(|q| q * N * N / 500))
        {
            fixed[ids[&i] as usize] = true;
        }
        let ground = Some(ids[&GND]);
        let verification = crate::ticer::Verification::select(&fixed, ground);
        let mut plan = Order::default();
        let Reference::Exact(matrix) =
            Reference::new(verification, &input, &fixed, ground, 1e10, None, &mut plan)?
        else {
            panic!("expected every port entry");
        };
        // The sparse-only check did 13,844,112 pair updates per frequency.
        // Bound that work independently of machine speed and CI load.
        assert!(plan.sparse_pairs < 200_000, "{}", plan.sparse_pairs);
        assert_eq!(
            plan.stats,
            KronStats {
                pivots: 3099,
                nnz_lu: 219_764,
                max_degree: 557
            }
        );
        // Full grid clique plus the supply diagonal and its one coupling.
        assert_eq!(matrix.values.len(), 501 * 502 / 2 + 2);
        // Captured from baseline_matrix at 10 GHz. Include every key and
        // both IEEE words, before any platform-dependent magnitude calls.
        let digest =
            matrix
                .keys
                .iter()
                .zip(matrix.values)
                .fold(crate::FNV_OFFSET, |h, (&(i, j), y)| {
                    let h = crate::fnv1a(crate::fnv1a(h, &i.to_le_bytes()), &j.to_le_bytes());
                    crate::hash_state(h, y.re, &[y.im])
                });
        assert_eq!(digest, 0x22c8_ce06_781d_0ba5);
        Ok(())
    }

    #[test]
    fn sparse_patterns_can_differ_by_frequency_and_candidate() {
        let fixed = [true; 4];
        let resistor = Branch { g: 1., c: 0. };
        let cap = Branch {
            g: 0.,
            c: f64::from_bits(1),
        };
        let input = [(1, 0, cap), (2, 0, resistor), (3, 0, cap)];
        let mut plan = Order::default();
        let low = Original::new(&input, &fixed, Some(0), 0.001, None, &mut plan).unwrap();
        let high = Original::new(&input, &fixed, Some(0), 1., Some(&low), &mut plan).unwrap();
        assert_eq!(*low.keys, [(2, 2)]);
        assert_eq!(*high.keys, [(1, 1), (2, 2), (3, 3)]);
        let wide = [(0, 1, resistor), (0, 2, resistor), (0, 3, resistor)];
        // Candidate-only entries on both sides of the sole original entry.
        assert_eq!(
            compare(&low, &wide, &fixed, Some(0), 0.001, &mut Order::default()).unwrap(),
            (1., f64::INFINITY)
        );
        // The high-frequency reference also has entries absent in this candidate.
        assert_eq!(
            compare(
                &high,
                &input[1..2],
                &fixed,
                Some(0),
                1.,
                &mut Order::default()
            )
            .unwrap(),
            (f64::from_bits(6), 1.)
        );
    }
}
