// SPDX-License-Identifier: Apache-2.0
//! DC retries on the generated CMOS array and a distributed RC load.
#![forbid(unsafe_code)]

use std::{path::Path, process::Command, time::Instant};
use zams_solve::{
    linear::Backend, parse_netlist, Circuit, CircuitBuilder, Mos1, MosType, Result, Source, GROUND,
};

#[test]
fn c6288_retries_reuse_pivots_and_match_every_bit() -> Result<()> {
    let script = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../scripts/gen_c6288.py");
    let deck = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .arg(script)
        .output()
        .unwrap();
    assert!(deck.status.success());
    let text = String::from_utf8(deck.stdout).unwrap();
    let (_, cards) = text.split_once('\n').unwrap();
    assert_eq!(cards.lines().filter(|l| l.starts_with('M')).count(), 9888);
    let mut reference = None;
    for workers in [1, 4, 8] {
        let c = parse_netlist(cards)?;
        c.set_osdi_workers(workers);
        let mut initial = None;
        for _ in 0..3 {
            let start = Instant::now();
            let x = c.dc(0., &Backend::Auto)?;
            let (full, updates) = c.sparse_calls();
            eprintln!(
                "{workers}T {:?} full={full} updates={updates}",
                start.elapsed()
            );
            assert!((1..=20).contains(&full) && updates > 0);
            // The same Newton trajectory re-enters pivoted LU from a
            // successful static solve. No further full search is needed.
            assert_eq!(full, *initial.get_or_insert(full));
            assert!(x.iter().all(|v| v.is_finite()));
            let bits = x.into_iter().map(f64::to_bits).collect::<Vec<_>>();
            assert_eq!(&bits, reference.get_or_insert_with(|| bits.clone()));
        }
    }
    Ok(())
}

fn chain(stages: usize, segments: usize) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let vdd = b.node("vdd");
    b.voltage(vdd, GROUND, Source::Dc(1.2));
    let mut gate = b.node("in");
    b.voltage(gate, GROUND, Source::Dc(0.1));
    for _ in 0..stages {
        let drain = b.private_node();
        b.mos1(Mos1::new(MosType::Pmos, drain, gate, vdd, vdd));
        b.mos1(Mos1::new(MosType::Nmos, drain, gate, GROUND, GROUND));
        gate = drain;
        for _ in 0..segments {
            let next = b.private_node();
            b.resistor(gate, next, 20.);
            b.capacitor(next, GROUND, 1e-15);
            gate = next;
        }
    }
    b.build()
}

#[test]
fn distributed_inverter_chain_is_bit_exact() -> Result<()> {
    let mut baseline = None;
    for workers in [1, 4, 8] {
        let c = chain(32, 255)?;
        c.set_osdi_workers(workers);
        let x = c.dc(0., &Backend::Auto)?;
        assert!(x.iter().all(|v| v.is_finite()));
        assert!(c.dc_stats().scc_local_blocks >= 32);
        let bits = x.into_iter().map(f64::to_bits).collect::<Vec<_>>();
        assert_eq!(&bits, baseline.get_or_insert_with(|| bits.clone()));
    }
    Ok(())
}

#[test]
#[ignore = "large PEX wall time and peak RSS benchmark"]
fn large_chain_dcop() -> Result<()> {
    for stages in [200, 800] {
        let c = chain(stages, 255)?;
        let start = Instant::now();
        let x = c.dc(0., &Backend::Auto)?;
        eprintln!(
            "{} nodes {:?} LU {:?}",
            stages * 256,
            start.elapsed(),
            c.sparse_calls()
        );
        assert_eq!(x.len(), stages * 256 + 4);
        assert!(x.iter().all(|v| v.is_finite()));
        assert!(c.dc_stats().scc_local_blocks >= stages);
    }
    Ok(())
}
