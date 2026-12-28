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
        let (a, b, delta, rel) = check::tests::baseline_compare(input, &edges, fixed, ground, hz);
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
        rejected_clamps: 0,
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
            &mut PivotChecks::default(),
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
fn dense_port_fill_matches_ordered_maps_at_all_four_mx_frequencies() {
    // Overlapping stars cross a 64-bit adjacency word and put ground
    // inside the summation order. The first pair's fill rounds to zero.
    let ports: Vec<_> = (0..=70).filter(|&p| p != 32).collect();
    let mut fixed = vec![false; 4 * BLOCK];
    fixed[..=70].fill(true);
    let mut input = Vec::new();
    let wire = Branch { g: 2., c: 0. };
    for (block, first) in [0, 10, 20, 30].into_iter().enumerate() {
        let hub = (block * BLOCK + 80) as u32;
        for p in first..=first + 40 {
            let g = if p < 2 { 1e-200 } else { 1. + f64::from(p % 3) };
            input.push((hub, p, Branch { g, c: g * 1e-14 }));
        }
        if block > 0 {
            input.push((hub, hub - BLOCK as u32, wire));
        }
        // One eligible grounded shunt per block before the global check.
        let tap = hub + 1;
        input.extend([
            (tap, first + 3, wire),
            (tap, first + 6, wire),
            (tap, 32, Branch { g: 0., c: 1e-14 }),
        ]);
    }
    let run = |threads| reduce(fixed.len(), &input, &ports, Some(32), 1e10, 1e-4, threads).unwrap();
    let result = run(1);
    assert_same(&result, &run(4));
    assert_eq!(result.verification, Verification::Exact);
    assert_eq!(result.eliminated, 4);
    for (hz, abs, rel) in result.delta_y {
        let (original, reduced, a, r) =
            check::tests::baseline_compare(&input, &result.edges, &fixed, Some(32), hz);
        assert_eq!((original, reduced), (result.original, result.reduced));
        assert_eq!([abs, rel].map(f64::to_bits), [a, r].map(f64::to_bits));
    }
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
    for (&(i, j, b), (p, q, product)) in r.edges.iter().zip([(0, 1, 2.), (0, 2, 4.), (1, 2, 8.)]) {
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

mod transient {
    use super::*;
    use crate::{linear::SparseFactor, passive::RcStamp};

    // A smooth 100 ps edge followed by a 300 ps hold on the same grid for
    // both networks. Drive tuples give (clamped node, initial V, final V).
    const DT: f64 = 10e-15;
    const RISE: usize = 10_000;

    fn resistor(i: u32, j: u32, ohms: f64) -> Edge {
        (
            i,
            j,
            Branch {
                g: 1. / ohms,
                c: 0.,
            },
        )
    }

    fn capacitor(i: u32, j: u32, ff: f64) -> Edge {
        (
            i,
            j,
            Branch {
                g: 0.,
                c: ff * 1e-15,
            },
        )
    }

    struct Response {
        dc: f64,
        v: Vec<f64>,
    }

    fn response(
        nodes: usize,
        edges: &[Edge],
        drives: &[(u32, f64, f64)],
        probe: u32,
    ) -> Result<Response> {
        let mut fixed = vec![true; nodes];
        for &(i, j, _) in edges {
            fixed[i as usize] = false;
            fixed[j as usize] = false;
        }
        // Unused IDs survive reduction. Give them identity rows as well.
        fixed[0] = true;
        for &(pin, _, _) in drives {
            fixed[pin as usize] = true;
        }
        let clamps: Vec<_> = (0..nodes as u32).filter(|&i| fixed[i as usize]).collect();
        let mut rc = RcStamp::new(nodes, edges, &clamps)?;
        let dc = rc.stamp(0., 1)?;
        let mut lu = SparseFactor::analyze(dc)?;
        lu.factor(dc)?;
        let mut work = vec![0.; nodes];
        let mut prev = vec![0.; nodes];
        let mut rhs = vec![0.; nodes];
        for &(pin, start, end) in drives {
            prev[pin as usize] = start;
            rhs[pin as usize] = end;
        }
        lu.solve(&mut prev, &mut work);
        lu.solve(&mut rhs, &mut work);
        let dc = rhs[probe as usize];
        let mut v = vec![prev[probe as usize]];

        // Trapezoidal KCL: (G + a C) v_new = (a C - G) v_old except at clamps.
        let a = 2. / DT;
        lu.factor(rc.stamp(a, 1)?)?;
        for step in 1..=4 * RISE {
            rhs.fill(0.);
            for &(i, j, b) in edges {
                let (i, j) = (i as usize, j as usize);
                let history = (a * b.c - b.g) * (prev[i] - prev[j]);
                rhs[i] += history;
                rhs[j] -= history;
            }
            rhs[0] = 0.;
            let x = step.min(RISE) as f64 / RISE as f64;
            let ramp = x * x * (3. - 2. * x);
            for &(pin, start, end) in drives {
                rhs[pin as usize] = start + (end - start) * ramp;
            }
            lu.solve(&mut rhs, &mut work);
            v.push(rhs[probe as usize]);
            std::mem::swap(&mut rhs, &mut prev);
        }
        assert!(v.iter().all(|v| v.is_finite()));
        Ok(Response { dc, v })
    }

    fn peak_delta(a: &Response, b: &Response) -> f64 {
        a.v.iter()
            .zip(&b.v)
            .map(|(x, y)| (x - y).abs())
            .fold(0., f64::max)
    }

    fn t50(trace: &Response, threshold: f64) -> f64 {
        let (i, w) = trace
            .v
            .windows(2)
            .enumerate()
            .find(|(_, w)| w[0] < threshold && w[1] >= threshold)
            .expect("missing rising crossing");
        DT * (i as f64 + (threshold - w[0]) / (w[1] - w[0]))
    }

    fn certify(full: &Response, reduced: &Response) {
        let threshold = 0.5 * full.dc;
        let delay = (t50(full, threshold) - t50(reduced, threshold)).abs();
        let peak = peak_delta(full, reduced);
        let dc = (full.dc - reduced.dc).abs();
        eprintln!(
            "errors: delay {:.6} fs, peak {:.6} mV, DC {dc:e} V",
            delay * 1e15,
            peak * 1e3
        );
        assert!(dc <= 1e-12 && delay <= 10e-15 && peak <= 1e-4);
    }

    fn reduced(nodes: usize, edges: &[Edge], ports: &[u32]) -> Result<Reduction> {
        // Use the inline transient reduction tolerance with fmax = 1 / rise time.
        reduce(nodes, edges, ports, Some(0), 10e9, 1e-4, 1)
    }

    fn assert_eliminated(r: &Reduction, nodes: &[u32]) {
        assert!(r.eliminated >= nodes.len());
        for &node in nodes {
            assert!(
                r.edges.iter().all(|&(i, j, _)| i != node && j != node),
                "node {node} survived reduction"
            );
        }
    }

    #[test]
    fn open_stub_300_stage_tail_tau() -> Result<()> {
        // The open tip has one resistive neighbor. Its successive shunts
        // load the observed driver output through 300 series resistors.
        // 225 pivots, 0.3293 fs delay error and 0.00580 mV peak error.
        let mut edges = vec![resistor(1, 2, 100.), capacitor(2, 0, 40.)];
        for i in 3..=302 {
            edges.extend([resistor(i - 1, i, 1.), capacitor(i, 0, 1.)]);
        }
        let small = reduced(303, &edges, &[1, 2])?;
        assert_eq!(small.eliminated, 225);
        assert_eq!((small.original.pivots, small.reduced.pivots), (300, 75));
        assert_eliminated(&small, &[302]);
        let run = |network: &[Edge]| response(303, network, &[(1, 0., 1.)], 2);
        let full = run(&edges)?;
        assert!(t50(&full, 0.5) > 65e-12);
        certify(&full, &run(&small.edges)?);
        Ok(())
    }

    #[test]
    fn coupled_aggressor_miller_zero_and_double() -> Result<()> {
        let mut edges = vec![resistor(1, 3, 40.), resistor(2, 4, 40.)];
        for i in 5..=24 {
            edges.extend([resistor(i - 2, i, 5.), capacitor(i, 0, 1.)]);
        }
        edges.extend([capacitor(23, 0, 15.), capacitor(24, 0, 15.)]);
        // Bridge the first coupled tap on each line so its Schur update
        // can subtract (1 + 4) / 4 fF without a negative mutual capacitance.
        edges.extend([capacitor(5, 9, 2.), capacitor(6, 10, 2.)]);
        let bare = edges.clone();
        let taps = (7..=23).step_by(4);
        edges.extend(taps.clone().map(|i| capacitor(i, i + 1, 4.)));
        let small = reduced(25, &edges, &[1, 2, 23, 24])?;
        // Both plates of the first floating 4 fF capacitor must disappear.
        assert_eliminated(&small, &[7, 8]);
        for (start, end, miller) in [(0., 1., 0.), (1., 0., 2.)] {
            let run = |network: &[Edge]| response(25, network, &[(1, 0., 1.), (2, start, end)], 23);
            // Equal and opposite slews make the floating current equivalent
            // to 2 C on the victim. Equal slews cancel it entirely.
            let mut reference = bare.clone();
            if miller > 0. {
                reference.extend(taps.clone().map(|i| capacitor(i, 0, miller * 4.)));
            }
            let full = run(&edges)?;
            assert!(peak_delta(&full, &run(&reference)?) < 1e-10);
            certify(&full, &run(&small.edges)?);
        }
        let quiet = |network: &[Edge]| response(25, network, &[(1, 0., 0.), (2, 0., 1.)], 23);
        let full = quiet(&edges)?;
        let reduced = quiet(&small.edges)?;
        let peak = |r: &Response| r.v.iter().copied().fold(0., f64::max);
        let error = peak_delta(&full, &reduced);
        eprintln!(
            "quiet victim peak {:.6} mV, worst error {:.6} mV",
            peak(&full) * 1e3,
            error * 1e3
        );
        assert!(peak(&full) > 0.01 && error <= 1e-4);
        Ok(())
    }

    #[test]
    fn looped_rc_mesh_dc_and_transient() -> Result<()> {
        // Load the opposite corner so DC checks the mesh resistance.
        let mut edges = vec![resistor(25, 0, 100.), capacitor(25, 0, 30.)];
        for i in 1..=25 {
            edges.push(capacitor(i, 0, 1.));
            // Parallel wire capacitance keeps four-way pivots passive.
            if (i - 1) % 5 != 0 {
                edges.extend([resistor(i - 1, i, 10.), capacitor(i - 1, i, 1.)]);
            }
            if i > 5 {
                edges.extend([resistor(i - 5, i, 15.), capacitor(i - 5, i, 1.)]);
            }
        }
        let small = reduced(26, &edges, &[1, 25])?;
        // The four interior junctions surrounding the center (13).
        assert_eliminated(&small, &[8, 12, 14, 18]);
        let run = |network: &[Edge]| response(26, network, &[(1, 0., 1.)], 25);
        let full = run(&edges)?;
        assert!((0.5..0.9).contains(&full.dc));
        certify(&full, &run(&small.edges)?);
        Ok(())
    }
}
