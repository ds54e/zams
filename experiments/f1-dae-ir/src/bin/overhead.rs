//! Warm, paired single-worker assembly throughput. Run with --release.
use f1_dae_ir::{
    Assembler, Builder, Circuit, DaeEvalContract, EvalMode, GenericAssembler, LegacyMatchAssembler,
    fixture::{Models, PARAMS, cell},
};
use std::{hint::black_box, time::Instant};

const CELLS: usize = 128;
const CYCLES: usize = 256;
const PAIRS: usize = 30;
const MODES: [EvalMode; 3] = [EvalMode::Dc, EvalMode::Ac, EvalMode::Tran];

fn deck<A: Models>() -> Circuit<A> {
    let mut b = Builder::new(4 * CELLS, PARAMS.len(), 1);
    for base in (0..4 * CELLS).step_by(4) {
        cell(&mut b, base);
    }
    b.build()
}

fn run<A: Assembler>(circuit: &mut Circuit<A>, x: &[f64]) -> f64 {
    let start = Instant::now();
    for _ in 0..CYCLES {
        for mode in MODES {
            let at = DaeEvalContract::new(mode, x, &PARAMS);
            let output = circuit.assemble(black_box(at));
            black_box(output.entries());
            black_box(output.limited);
        }
    }
    start.elapsed().as_secs_f64() * 1e9 / (CYCLES * MODES.len()) as f64
}

fn median(mut samples: [f64; PAIRS]) -> f64 {
    samples.sort_by(f64::total_cmp);
    (samples[PAIRS / 2 - 1] + samples[PAIRS / 2]) * 0.5
}

fn main() {
    if cfg!(debug_assertions) {
        panic!("run the overhead gate with --release");
    }
    let mut generic = deck::<GenericAssembler>();
    let mut legacy = deck::<LegacyMatchAssembler>();
    let x: Vec<_> = (0..CELLS)
        .flat_map(|i| {
            let t = i as f64 / CELLS as f64;
            [0.35 + 0.18 * t, 0.25 + 0.8 * t, 0.04, -0.05]
        })
        .collect();
    // Advance the junctions to the actual operating biases before timing.
    for _ in 0..7 {
        for mode in MODES {
            let at = DaeEvalContract::new(mode, &x, &PARAMS);
            let a = generic.assemble(at);
            let b = legacy.assemble(at);
            assert_eq!(a.limited, b.limited);
            assert_eq!(a.entries().len(), b.entries().len());
            for (&(ka, va), &(kb, vb)) in a.entries().iter().zip(b.entries()) {
                assert!(va.is_finite());
                assert_eq!((ka, va.to_bits()), (kb, vb.to_bits()));
            }
            if at.enable_lim() {
                generic.accept();
                legacy.accept();
            }
        }
    }
    run(&mut generic, &x);
    run(&mut legacy, &x);
    let mut g = [0.0; PAIRS];
    let mut l = [0.0; PAIRS];
    let mut ratios = [0.0; PAIRS];
    for i in 0..PAIRS {
        if i % 2 == 0 {
            g[i] = run(&mut generic, &x);
            l[i] = run(&mut legacy, &x);
        } else {
            l[i] = run(&mut legacy, &x);
            g[i] = run(&mut generic, &x);
        }
        ratios[i] = g[i] / l[i];
    }
    let overhead = (median(ratios) - 1.0) * 100.0;
    println!(
        "1T, {CELLS} cells, {PAIRS} alternating pairs of {} DC/AC/TRAN assemblies per arm",
        CYCLES * MODES.len()
    );
    for (name, time) in [
        ("GenericAssembler", median(g)),
        ("LegacyMatchAssembler", median(l)),
    ] {
        println!(
            "{name}: {time:.3} ns/assembly, {:.3} assemblies/s",
            1e9 / time
        );
    }
    println!("paired median overhead = {overhead:+.4}% (gate <= +2.0000%)");
    assert!(overhead <= 2.0, "F1 overhead gate failed");
}
