//! Run with cargo bench --offline -p zams-solve --bench k8_heap.
use std::{hint::black_box, time::Instant};
use zams_solve::{api::Coupling, CircuitBuilder, Logic, SsL2e, GROUND};

fn main() {
    const DRIVERS: usize = 10_000;
    const QUERIES: usize = 4096;
    let mut b = CircuitBuilder::new();
    let pad = b.node("pad");
    let mut reference = Vec::with_capacity(DRIVERS);
    for i in 0..DRIVERS {
        let mut d = SsL2e::new(GROUND, pad, GROUND, 1e3, Coupling::Pin4);
        d.transition = 0.5;
        d.drive(i as f64, Logic::Low, 6, 6);
        reference.push(d.clone());
        b.l2e(d);
    }
    let circuit = b.build().unwrap();
    // A permutation includes backwards queries as well as forward jumps.
    let queries: Vec<_> = (0..QUERIES)
        .map(|i| ((i * 7919) % DRIVERS) as f64)
        .collect();
    let measure = |lookup: &mut dyn FnMut(f64) -> Option<f64>| {
        let mut results = Vec::with_capacity(queries.len());
        let start = Instant::now();
        for &q in &queries {
            results.push(black_box(lookup(black_box(q))).map(f64::to_bits));
        }
        (start.elapsed(), results)
    };
    let (heap, indexed) = measure(&mut |q| circuit.next_break(q));
    let (scan, expected) = measure(&mut |q| {
        reference
            .iter()
            .flat_map(SsL2e::breakpoints)
            .filter(|&v| v > q)
            .min_by(f64::total_cmp)
    });
    assert_eq!(indexed, expected);
    println!(
        "{DRIVERS} drivers, {QUERIES} queries: heap {heap:?}, scan {scan:?}, {:.1}x speedup",
        scan.as_secs_f64() / heap.as_secs_f64()
    );
}
