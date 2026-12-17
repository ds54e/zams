#![forbid(unsafe_code)]

use zams_solve::ticer::{reduce, Branch, Edge};

fn edge(i: u32, j: u32, g: f64, c: f64) -> Edge {
    (i, j, Branch { g, c })
}

#[test]
fn exact_mode_preserves_a_one_ulp_mismatch_in_time_constants() {
    let next = f64::from_bits(1f64.to_bits() + 1);
    for workers in [1, 20] {
        let input = [edge(2, 1, 1., 1.), edge(0, 2, 1., next)];
        let r = reduce(3, &input, &[1], Some(0), 1., 0., workers).unwrap();
        assert_eq!(r.eliminated, 0);
        assert_eq!(r.edges, input);
        assert_eq!(r.original, r.reduced);
        assert_eq!(r.delta_y, [0.001, 0.01, 0.1, 1.].map(|hz| (hz, 0., 0.)));
    }
}

#[test]
fn parallel_spokes_merge_across_blocks_in_exact_mode() {
    let mut input = Vec::new();
    // Each series pair contributes g/2 with common C/G = 1.
    // Reversed parallel edges split the first arm into G and C.
    // The first block contributes 1 and each later block adds half an ULP.
    // In block order each tie rounds back to 1. Batching small terms changes it.
    for block in 0..20 {
        let k = 1024 * block + 2;
        let g = if block == 0 { 2. } else { f64::EPSILON };
        input.extend([edge(1, k, g, 0.), edge(k, 1, 0., g), edge(k, 0, g, g)]);
    }
    let run = |workers| reduce(20 * 1024, &input, &[1], Some(0), 1., 0., workers).unwrap();
    let serial = run(1);
    let parallel = run(20);
    for r in [&serial, &parallel] {
        assert_eq!(r.block_eliminated, 20);
        assert_eq!(r.eliminated, 20);
        assert_eq!(r.edges, [edge(0, 1, 1., 1.)]);
        assert_eq!(r.original.pivots, 20);
        assert_eq!(r.reduced.pivots, 0);
    }
    assert_eq!(serial.original, parallel.original);
    assert_eq!(serial.reduced, parallel.reduced);
    let bits = |(hz, abs, rel): (f64, f64, f64)| (hz.to_bits(), abs.to_bits(), rel.to_bits());
    assert_eq!(serial.delta_y.map(bits), parallel.delta_y.map(bits));
}

#[test]
fn reversed_parallel_branches_reject_accumulation_overflow() {
    for b in [Branch { g: f64::MAX, c: 0. }, Branch { g: 0., c: f64::MAX }] {
        let err = reduce(2, &[(0, 1, b), (1, 0, b)], &[1], Some(0), 1., 0., 1).unwrap_err();
        assert!(
            err.to_string().contains("parallel RC value overflow"),
            "{err}"
        );
    }
}
