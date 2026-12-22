use zams_solve::ticer::{reduce, Branch, Edge, KronStats, Reduction};

const HZ: [f64; 4] = [1e3, 1e4, 1e5, 1e6];

fn edge_bits(&(i, j, b): &Edge) -> (u32, u32, u64, u64) {
    (i, j, b.g.to_bits(), b.c.to_bits())
}

fn assert_unchanged(r: &Reduction, input: &[Edge]) {
    assert_eq!((r.eliminated, r.block_eliminated), (0, 0));
    assert_eq!(r.original, r.reduced);
    assert!(r
        .edges
        .iter()
        .map(edge_bits)
        .eq(input.iter().map(edge_bits)));
    for ((hz, abs, rel), expected) in r.delta_y.into_iter().zip(HZ) {
        assert_eq!([hz, abs, rel].map(f64::to_bits), [expected.to_bits(), 0, 0]);
    }
}

#[test]
fn maxtau_slow_node_preserves_parallel_edges_and_signed_zero() {
    let input = [
        (2, 1, Branch { g: 1., c: -0. }),
        (1, 2, Branch { g: 0., c: 1e-6 }),
        (2, 0, Branch { g: 1., c: 0. }),
    ];
    for threads in [1, 4] {
        let r = reduce(3, &input, &[1], Some(0), 1e6, 1e-5, threads).unwrap();
        assert_unchanged(&r, &input);
        assert_eq!(r.original, KronStats::default());
    }
}

#[test]
fn maxtau_skips_schur_fill_for_unchanged_fan() {
    // Eliminating the hub in even one port check would need 12,497,500
    // port pairs, exceeding the 4 * 1024 * 1024 edge budget.
    let ports: Vec<_> = (1..=5000).collect();
    let input: Vec<_> = ports
        .iter()
        .map(|&p| (p, 0, Branch { g: 1., c: 1e-9 }))
        .collect();
    for threads in [1, 4] {
        let r = reduce(5001, &input, &ports, None, 1e6, 1e-5, threads).unwrap();
        assert_unchanged(&r, &input);
        assert_eq!(r.original, KronStats::default());
    }
}

#[test]
fn maxtau_checks_approximate_pivots_and_retries_at_tighter_tolerance() {
    // One asymmetric series pair per block, all feeding the same port.
    let mut input = Vec::new();
    for k in [2, 1026, 2050, 3074] {
        input.push((1, k, Branch { g: 1., c: 2e-8 }));
        input.push((k, 0, Branch { g: 1., c: 0. }));
    }
    let run = |threads, rtol| reduce(4096, &input, &[1], Some(0), 1e6, rtol, threads).unwrap();
    let [a, b] = [1, 4].map(|threads| run(threads, 0.01));
    for r in [&a, &b] {
        assert_eq!((r.eliminated, r.block_eliminated), (4, 4));
        assert_eq!(r.original.pivots, 4);
        assert_eq!(r.reduced, KronStats::default());
        for ((hz, abs, rel), expected) in r.delta_y.into_iter().zip(HZ) {
            assert_eq!(hz, expected);
            assert!(abs > 0. && rel > 0. && rel <= 0.01);
        }
        assert!(r.delta_y[3].2 > 1e-4);
    }
    assert_eq!(a.original, b.original);
    assert!(a
        .edges
        .iter()
        .map(edge_bits)
        .eq(b.edges.iter().map(edge_bits)));
    let bits = |(hz, abs, rel)| [hz, abs, rel].map(f64::to_bits);
    assert_eq!(a.delta_y.map(bits), b.delta_y.map(bits));

    for threads in [1, 4] {
        let strict = run(threads, 1e-4);
        assert_unchanged(&strict, &input);
        assert_eq!(strict.original, a.original);
    }
}
