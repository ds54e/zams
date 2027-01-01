//! Release A/B gate on a single mixed-device deck. All comparisons run in process.
mod deck;
mod solve;
use deck::*;
use f1_dae_ir::{
    Assembler, Circuit, DaeEvalContract as At, EvalMode, GenericAssembler, LegacyMatchAssembler,
};
use std::{hint::black_box, time::Instant};
use zams_solve::Result;

fn verify(deck: &Deck) -> Result<solve::Trace> {
    println!("{} devices, {DIM} nodes", deck.len());
    let shipped = solve::shipped(deck, 1)?;
    let mut control = deck.bind::<LegacyMatchAssembler>(1)?;
    let reference = solve::f1(deck, &mut control)?;

    solve::audit(deck, &shipped)?;
    println!(
        "DC in shipped {:.17e} vs F1 {:.17e}",
        shipped.dc[INPUT], reference.dc[INPUT]
    );
    for workers in [1, 4, 8] {
        let mut candidate = deck.bind::<GenericAssembler>(workers)?;
        let generic = solve::f1(deck, &mut candidate)?;
        if workers == 1 {
            shipped.check(&generic, false);
        }
        reference.check(&generic, true);
        let last = &reference.tran[reference.tran.len() - DIM..];
        compare_stamps(&mut candidate, &mut control, last);
        if workers > 1 {
            shipped.check(&solve::shipped(deck, workers)?, true);
            let mut legacy = deck.bind::<LegacyMatchAssembler>(workers)?;
            reference.check(&solve::f1(deck, &mut legacy)?, true);
            compare_stamps(&mut candidate, &mut legacy, last);
        }
        println!("{workers}T 0 ULP vs respective 1T baselines");
    }
    Ok(reference)
}

#[test]
fn shipped_array() -> Result<()> {
    verify(&Deck::new()?).map(drop)
}

const PAIRS: usize = 30;
const CYCLES: usize = 256;

fn median(mut samples: [f64; PAIRS]) -> f64 {
    samples.sort_by(f64::total_cmp);
    (samples[PAIRS / 2 - 1] + samples[PAIRS / 2]) * 0.5
}

fn paired(
    mut generic: impl FnMut() -> Result<f64>,
    mut baseline: impl FnMut() -> Result<f64>,
) -> Result<f64> {
    generic()?;
    baseline()?;
    let mut g = [0.; PAIRS];
    let mut b = [0.; PAIRS];
    let mut ratio = [0.; PAIRS];
    for i in 0..PAIRS {
        if i % 2 == 0 {
            g[i] = generic()?;
            b[i] = baseline()?;
        } else {
            b[i] = baseline()?;
            g[i] = generic()?;
        }
        ratio[i] = g[i] / b[i];
    }
    let overhead = (median(ratio) - 1.) * 100.;
    println!(
        "GenericAssembler {:.3} ns, baseline {:.3} ns, paired median {overhead:+.4}%",
        median(g),
        median(b)
    );
    Ok(overhead)
}

fn modes(x: &[f64], hz: f64) -> [At<'_>; 4] {
    [
        At::new(EvalMode::Dc, x, &P),
        At::new(EvalMode::Ac, x, &P),
        At::new(EvalMode::Tran, x, &P),
        At::noise(x, &P, hz),
    ]
}

fn assembly<A: Assembler>(c: &mut Circuit<A>, x: &[f64]) -> f64 {
    let start = Instant::now();
    for i in 0..CYCLES {
        for at in modes(x, HZ[i % HZ.len()]) {
            let a = c.assemble(black_box(at));
            black_box(a.entries());
            black_box(a.limited);
        }
    }
    start.elapsed().as_secs_f64() * 1e9 / (CYCLES * 4) as f64
}

fn compare_stamps(
    generic: &mut Circuit<GenericAssembler>,
    legacy: &mut Circuit<LegacyMatchAssembler>,
    x: &[f64],
) {
    for i in 0..8 {
        for at in modes(x, HZ[i % HZ.len()]) {
            let a = generic.assemble(at);
            let b = legacy.assemble(at);
            assert_eq!(a.limited, b.limited);
            if i == 7 {
                assert!(!a.limited);
            }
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
}

fn benchmark(deck: &Deck, expected: &solve::Trace, workers: usize) -> Result<()> {
    let mut generic = deck.bind::<GenericAssembler>(workers)?;
    let mut legacy = deck.bind::<LegacyMatchAssembler>(workers)?;
    assert_eq!(generic.assembly_threads(), legacy.assembly_threads());
    println!(
        "{workers}T local engines, partitions={workers}, active assembly threads={}",
        generic.assembly_threads()
    );
    let start = generic.snapshot();
    let x = &expected.dc;
    compare_stamps(&mut generic, &mut legacy, x);
    println!(
        "{workers}T {PAIRS} alternating pairs, {} DC/AC/TRAN/Noise assemblies per arm vs LegacyMatchAssembler",
        4 * CYCLES
    );
    let overhead = paired(
        || Ok(assembly(&mut generic, x)),
        || Ok(assembly(&mut legacy, x)),
    )?;
    println!("{workers}T {PAIRS} alternating pairs, complete DC/AC/TRAN/Noise trace vs zams-solve");
    let reference = solve::shipped(deck, workers)?;
    let full = paired(
        || {
            generic.restore(&start);
            let timer = Instant::now();
            let trace = solve::f1(deck, &mut generic)?;
            let ns = timer.elapsed().as_secs_f64() * 1e9;
            expected.check(&trace, true);
            Ok(ns)
        },
        || {
            let timer = Instant::now();
            let trace = solve::shipped(deck, workers)?;
            let ns = timer.elapsed().as_secs_f64() * 1e9;
            reference.check(&trace, true);
            Ok(ns)
        },
    )?;
    assert!(full <= 2.0, "F1 trace overhead exceeds +2%");
    assert!(overhead <= 2.0, "F1 assembly overhead exceeds +2%");
    Ok(())
}

fn main() -> Result<()> {
    if cfg!(debug_assertions) {
        panic!("run the overhead gate with --release");
    }
    let deck = Deck::new()?;
    let expected = verify(&deck)?;
    match std::env::args().nth(1).as_deref() {
        Some("1") => benchmark(&deck, &expected, 1),
        Some("4") => benchmark(&deck, &expected, 4),
        None => {
            benchmark(&deck, &expected, 1)?;
            benchmark(&deck, &expected, 4)
        }
        _ => panic!("expected 1 or 4 workers"),
    }
}
