use zams_solve::ticer::{reduce, Branch, Edge};
use zams_solve::Complex64;

fn edge(i: u32, j: u32, g: f64, c: f64) -> Edge {
    (i, j, Branch { g, c })
}

#[test]
fn three_port_star_matches_analytic_dc_and_complex_admittances() {
    // Identical C/G on every arm makes the first-order Schur model exact at all frequencies.
    let input = [
        edge(0, 3, 1., 1e-9),
        edge(1, 3, 2., 2e-9),
        edge(2, 3, 3., 3e-9),
    ];
    let r = reduce(4, &input, &[1, 2], Some(0), 1e6, 1e-14, 20).unwrap();
    assert_eq!(r.eliminated, 1);
    assert_eq!(r.original.nnz_lu, 6); // two diagonals and two signal arms
    assert_eq!(r.reduced.nnz_lu, 0);
    assert_eq!(r.block_eliminated, 1);
    assert_eq!(r.edges.len(), 3);
    for ((i, j, b), (p, n, g)) in r
        .edges
        .iter()
        .zip([(0, 1, 1. / 3.), (0, 2, 0.5), (1, 2, 1.)])
    {
        assert_eq!((*i, *j), (p, n));
        assert!((b.g - g).abs() < 1e-14 && (b.c - g * 1e-9).abs() < 1e-22);
    }
    for ((hz, _, relative), expected) in r.delta_y.into_iter().zip([1e3, 1e4, 1e5, 1e6]) {
        assert_eq!(hz, expected);
        assert!(relative < 1e-14);
    }
}

#[test]
fn negative_mutual_capacitance_keeps_the_original_star() {
    let graph = [edge(1, 3, 1., 0.), edge(3, 2, 1., 0.), edge(3, 0, 0., 1e-9)];
    // A coupling to a third signal port must never get the shunt clamp.
    // With node 0 grounded, a tight tolerance still rejects the clamp.
    for (ground, rtol) in [(None, 0.01), (Some(0), 0.001), (Some(0), 0.)] {
        let r = reduce(4, &graph, &[0, 1, 2], ground, 1e6, rtol, 1).unwrap();
        assert_eq!(r.eliminated, 0);
        assert!(r.delta_y.iter().all(|&(_, delta, _)| delta == 0.));
    }
}

#[test]
fn weak_port_error_halves_cutoff_and_retains_exact_pivots() {
    let graph = [
        edge(0, 1, 1e6, 0.),
        edge(2, 3, 1., 2e-8),
        edge(3, 0, 1., 0.),
        edge(1, 4, 1., 0.),
        edge(4, 0, 1., 0.),
    ];
    let run = |rtol| reduce(5, &graph, &[1, 2], Some(0), 1e6, rtol, 1).unwrap();
    assert_eq!(run(0.01).eliminated, 2);
    let strict = run(1e-4);
    assert_eq!(strict.eliminated, 1);
    assert!(strict.delta_y.iter().all(|&(_, _, rel)| rel <= 1e-4));
}

// Dense nodal Schur complement for the two signal ports (1, 2), with 0 grounded.
fn dense_two_port(edges: &[Edge], hz: f64) -> [[Complex64; 2]; 2] {
    let mut y = [[Complex64::default(); 6]; 6];
    for &(i, j, b) in edges {
        let (i, j) = (i as usize, j as usize);
        let admittance = Complex64::new(b.g, std::f64::consts::TAU * hz * b.c);
        y[i][i] += admittance;
        y[j][j] += admittance;
        y[i][j] -= admittance;
        y[j][i] -= admittance;
    }
    for k in (3..6).rev() {
        if y[k][k] == Complex64::default() {
            continue; // The reduction already eliminated this node.
        }
        for i in 1..k {
            for j in 1..k {
                let update = y[i][k] * y[k][j] / y[k][k];
                y[i][j] -= update;
            }
        }
    }
    [[y[1][1], y[1][2]], [y[2][1], y[2][2]]]
}

#[test]
fn retried_port_errors_match_dense_schur_at_each_frequency() {
    let input = [
        edge(1, 3, 1., 2e-9),
        edge(3, 0, 1., 0.),
        edge(2, 4, 1., 2e-10),
        edge(4, 5, 1., 0.),
        edge(5, 0, 1., 1e-10),
        edge(1, 5, 1., 1e-10),
    ];
    let run = |rtol| reduce(6, &input, &[1, 2], Some(0), 1e6, rtol, 1).unwrap();
    assert_eq!(run(1.).eliminated, 3);
    let strict = run(1e-6);
    assert_eq!(strict.eliminated, 2);
    for (hz, delta, rel) in strict.delta_y {
        let full = dense_two_port(&input, hz);
        let reduced = dense_two_port(&strict.edges, hz);
        let mut abs_max = 0.0_f64;
        let mut rel_max = 0.0_f64;
        for (row, approx) in full.iter().zip(reduced) {
            let norm = row[0].abs().max(row[1].abs());
            for (&y, v) in row.iter().zip(approx) {
                let error = (y - v).abs();
                abs_max = abs_max.max(error);
                rel_max = rel_max.max(error / norm);
            }
        }
        assert!(
            (delta - abs_max).abs() < 2e-15,
            "{hz} Hz: {delta} vs {abs_max}"
        );
        assert!((rel - rel_max).abs() < 2e-15, "{hz} Hz: {rel} vs {rel_max}");
    }
}

#[test]
fn early_rejection_leaves_higher_frequencies_unevaluated() {
    let input = [
        edge(1, 2, 0., 1e-13),
        edge(2, 0, 1., 0.),
        edge(0, 3, 0., 1e304),
    ];
    let run = |rtol| reduce(4, &input, &[1, 3], Some(0), 1e6, rtol, 1);
    // The series RC approximation fails the 1 kHz check on every strict retry.
    // Reaching 10 kHz would overflow the independent capacitor at port 3.
    let strict = run(0.).unwrap();
    assert_eq!(strict.eliminated, 0);
    assert_eq!(strict.edges.as_slice(), input);
    assert_eq!(strict.delta_y, [1e3, 1e4, 1e5, 1e6].map(|f| (f, 0., 0.)));
    assert!(run(1.).is_err());
}

#[test]
fn guards_skip_slow_capacitive_and_high_degree_pivots() {
    let mut g: Vec<_> = (0..9).map(|p| edge(p, 10, 1., 0.)).collect();
    g.extend([
        edge(0, 11, 1., 1.),
        edge(11, 1, 1., 0.),
        edge(0, 12, 0., 1e-12),
        edge(12, 1, 0., 1e-12),
    ]);
    let r = reduce(13, &g, &(1..10).collect::<Vec<_>>(), Some(0), 1e3, 1e-14, 2).unwrap();
    assert_eq!(r.eliminated, 0);
    // A five-arm star fits the degree limit but its dense clique exceeds the fill bound.
    let star: Vec<_> = (0..5).map(|i| edge(i, 5, 1., 0.)).collect();
    assert_eq!(
        reduce(6, &star, &[1, 2, 3, 4], Some(0), 1., 0., 20)
            .unwrap()
            .eliminated,
        0
    );
}

#[test]
fn twenty_workers_and_one_worker_agree_across_block_cuts() {
    let last = 20 * 1024;
    let mut g: Vec<_> = (0..last).map(|i| edge(i + 1, i, 2., 0.)).collect();
    // Two parallel edges on the same crossing, with opposite orientations.
    g.extend([edge(1023, 1024, 1., 0.), edge(1024, 1023, 1., 0.)]);
    let run =
        |threads| reduce(last as usize + 1, &g, &[0, last], None, 1e9, 1e-10, threads).unwrap();
    let (a, b) = (run(1), run(20));
    assert_eq!(a.edges, b.edges);
    assert_eq!(a.delta_y, b.delta_y);
    assert_eq!(b.eliminated, last as usize - 1);
    assert_eq!(b.edges.len(), 1);
    assert!((b.edges[0].2.g - (0.5 * (last - 1) as f64 + 0.25).recip()).abs() < 1e-15);
}

#[test]
fn large_rc_ladders_match_uncached_reductions() {
    // Baseline output bits. The series RC at port 1 forces four retries.
    // glibc 2.34 rounds this 1 kHz row norm one ULP lower. That
    // changes the relative error bits, but never the exported network.
    // Probe the host libm at runtime and pin both baselines from 36573f10.
    let norm = std::hint::black_box(0.0028029660925818277_f64).hypot(3.31841452023137e-7);
    let legacy = usize::from(norm == 0.0028029661122250813);
    for (nodes, eliminated, edge_hash, hashes) in [
        (
            50_000,
            43_747,
            0x3894_fa2d_2bf9_9395_u64,
            [0x7144_7fac_fbfc_de2a_u64, 0xa707_6813_2fed_e8f8],
        ),
        (
            100_000,
            87_499,
            0x2f36_3c11_3727_1b3b,
            [0xbe1c_f9fc_433b_1146, 0xd3a2_e3e6_bebb_6494],
        ),
        (
            200_000,
            174_999,
            0x2efe_6e6a_4a78_7509,
            [0xa349_7d6b_9725_0af1, 0x2f24_0bbe_202f_0c2b],
        ),
    ] {
        let expected = hashes[legacy];
        let mut input = vec![edge(1, 2, 1., 2e-9), edge(2, 0, 1., 0.)];
        let mut ports = vec![1, 3, nodes - 1];
        for i in 3..nodes - 1 {
            let g = 1. + f64::from(i % 17) / 16.;
            let tau = if i % 32 < 3 { 2e-7 } else { 1e-11 };
            input.push(edge(i, i + 1, g, g * tau));
            if i % 1024 == 512 {
                ports.push(i);
            }
        }
        input.push(edge(3, 0, 1., 1e-11));
        let mut first_hash = None;
        for threads in [1, 4, 8, 20] {
            let r = reduce(nodes as usize, &input, &ports, Some(0), 1e6, 1e-6, threads).unwrap();
            let mut hash = zams_solve::FNV_OFFSET;
            for (i, j, b) in r.edges {
                for bits in [u64::from(i), u64::from(j), b.g.to_bits(), b.c.to_bits()] {
                    hash = zams_solve::fnv1a(hash, &bits.to_le_bytes());
                }
            }
            #[cfg(all(target_os = "linux", target_env = "gnu"))]
            assert_eq!(hash, edge_hash, "{nodes} nodes, {threads} workers");
            for (hz, delta, rel) in r.delta_y {
                for v in [hz, delta, rel] {
                    hash = zams_solve::fnv1a(hash, &v.to_le_bytes());
                }
            }
            assert_eq!(r.eliminated, eliminated, "{nodes} nodes, {threads} workers");
            if let Some(prev) = first_hash {
                assert_eq!(hash, prev, "{nodes} nodes, 1T vs {threads}T hash mismatch");
            } else {
                first_hash = Some(hash);
            }
            #[cfg(all(target_os = "linux", target_env = "gnu"))]
            assert_eq!(
                (r.eliminated, hash),
                (eliminated, expected),
                "{nodes} nodes, {threads} workers"
            );
            #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
            let _ = (expected, edge_hash);
        }
    }
}

#[test]
fn record_limit_checks_nodes_plus_branches_before_allocating() {
    use zams_solve::ticer::MAX_RECORDS;
    for nodes in [MAX_RECORDS, usize::MAX] {
        let err = reduce(nodes, &[edge(0, 1, 1., 0.)], &[1], Some(0), 1., 0., 1).unwrap_err();
        assert!(err.to_string().contains("MAX_RECORDS"));
    }
}
