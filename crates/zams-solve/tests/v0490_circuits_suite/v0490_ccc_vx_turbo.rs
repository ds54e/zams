// SPDX-License-Identifier: Apache-2.0
//! Build this target in release mode on 405dff43 and on the candidate. Keep
//! both executables and alternate their order under the same benchmark locks.
//! With the saved test binaries in BASE and NEW, time the two phases with
//! ```sh
//! flock -x /tmp/zams-gate.lock flock -x /tmp/zams-host.lock taskset -c 0-3 \
//!   sh -ec 'for test in "$1" "$2" "$2" "$1"; do
//!     "$test" --ignored --exact paired_release v0490_ccc_vx_turbo::paired_release \
//!       --nocapture --test-threads=1
//!   done' sh "$BASE" "$NEW"
//! ```
//! Set VX_DUMP_BITS=1 for the ordinary tests to compare complete trajectories
//! between builds on the same host. No platform-specific golden values.
use std::{hint::black_box, time::Instant};
use zams_solve::{
    Circuit, CircuitBuilder, Config, DenseStep, Method, Mos1, MosType, Node, PulseWaveform, Result,
    Simulator, Source, GROUND,
};

const PS: f64 = 1e-12;
const VDD: f64 = 1.2;
const STOP: f64 = 840. * PS;

fn inverter(b: &mut CircuitBuilder, rail: Node, input: Node, output: Node) {
    for (kind, source, width, kp) in [
        (MosType::Pmos, rail, 2e-6, 60e-6),
        (MosType::Nmos, GROUND, 1e-6, 120e-6),
    ] {
        let mut m = Mos1::new(kind, output, input, source, source);
        m.vth = 0.36;
        m.kp = kp;
        m.w = width;
        m.l = 0.18e-6;
        b.mos1(m);
    }
    b.capacitor(output, GROUND, 8e-15);
}

// One selected word line switches both ways while its neighbours hold.
// Each crossing has two oppositely oriented extraction fragments.
fn bank(lanes: usize, depth: usize) -> Result<(Circuit, Node, Node, Node)> {
    let mut b = CircuitBuilder::new();
    let [rail, clk, idle] = ["vdd", "clk", "idle"].map(|s| b.node(s));
    b.voltage(rail, GROUND, Source::Dc(VDD));
    b.voltage(idle, GROUND, Source::Dc(0.));
    b.voltage(
        clk,
        GROUND,
        Source::Pulse(PulseWaveform {
            lo: 0.,
            hi: VDD,
            delay: 80. * PS,
            rise: 12. * PS,
            fall: 12. * PS,
            width: 360. * PS,
            period: 1000. * PS,
        }),
    );
    let mut selected = clk;
    for lane in 0..lanes {
        let mut input = if lane == 0 { clk } else { idle };
        for j in 0..depth {
            let y = b.node(&format!("y{lane}_{j}"));
            inverter(&mut b, rail, input, y);
            if j != 0 {
                b.capacitor(input, y, 0.25e-15);
                b.capacitor(y, input, 0.125e-15);
            }
            input = y;
        }
        if lane == 0 {
            selected = input;
        }
    }
    Ok((b.build()?, rail, clk, selected))
}

fn config(workers: usize) -> Config {
    Config {
        method: Method::BackwardEuler,
        adaptive: false,
        initial_step: PS,
        max_step: PS,
        osdi_workers: workers,
        ..Config::default()
    }
}

fn capture(bits: &mut Vec<u64>, step: &DenseStep) {
    bits.push(step.method as u64);
    bits.extend([step.start, step.middle, step.end].map(f64::to_bits));
    for x in [&*step.first, &step.stage, &*step.last] {
        assert!(x.iter().all(|v| v.is_finite()));
        bits.extend(x.iter().map(|v| v.to_bits()));
    }
}

fn compare(a: &[u64], b: &[u64]) {
    assert_eq!(a.len(), b.len());
    for (i, (&x, &y)) in a.iter().zip(b).enumerate() {
        assert_eq!(x, y, "different bits at word {i}");
    }
}

#[test]
fn coupled_bank_full_state_and_accuracy() -> Result<()> {
    let (c, rail, _, out) = bank(6, 4)?;
    let proof = c.vx_islands("vx", rail, &[out])?;
    assert_eq!(proof.digital().len(), 23);
    assert_eq!(proof.plan().cap_edges().len(), 36);
    assert_eq!(proof.weak_pairs(), 18);
    let mut baseline = Vec::new();
    for workers in [1, 4, 8] {
        let driver = c.clone().vx_transient(config(workers), rail, &[out])?;
        let mut bits = vec![proof.plan().fingerprint()];
        let mut samples = Vec::new();
        let stats = driver.run(STOP, |step| {
            capture(&mut bits, step);
            samples.push((step.end, step.last[out.0]));
        })?;
        assert_eq!(stats.fallback, None);
        assert_eq!(stats.calibration_workers, workers);
        assert_eq!(stats.steps, samples.len());
        assert!(stats.skipped_device_steps > 0 && stats.wakes > 0);
        assert_eq!(stats.imbalance, 0.);
        bits.extend([stats.clamp_charge, stats.transferred, stats.imbalance].map(f64::to_bits));
        bits.extend(
            [
                stats.steps,
                stats.macro_steps,
                stats.wakes,
                stats.skipped_device_steps,
            ]
            .map(|v| v as u64),
        );
        if workers == 1 {
            baseline = bits;
            assert!(samples[0].1.abs() < 1e-6);
            assert!(samples.iter().any(|&(_, v)| (v - VDD).abs() < 1e-3));
            assert!(samples.last().unwrap().1.abs() < 1e-3);
            let mut sim = Simulator::new(c.clone(), config(1), vec![], true)?;
            let mut i = 0;
            let mut worst = 0.0_f64;
            while sim.time < STOP {
                let (s, _) = sim.step(STOP)?;
                while i < samples.len() && samples[i].0 <= s.end {
                    let (t, v) = samples[i];
                    let u = (t - s.start) / (s.end - s.start);
                    let difference = (s.node_at(out, u) - v).abs();
                    assert!(difference.is_finite());
                    worst = worst.max(difference);
                    i += 1;
                }
                sim.recycle_step(s);
            }
            assert_eq!(i, samples.len());
            assert!(worst < 1.5e-3, "worst error {worst:e} V");
        } else {
            compare(&baseline, &bits);
        }
    }
    if std::env::var_os("VX_DUMP_BITS").is_some() {
        println!("bank {baseline:x?}");
    }
    Ok(())
}

#[test]
#[ignore = "paired release timing on an isolated host"]
fn paired_release() -> Result<()> {
    let (large, rail, _, out) = bank(512, 4)?;
    let (c, vdd, _, selected) = bank(48, 4)?;
    let partition = || -> Result<()> {
        let proof = large.vx_islands("vx", rail, &[out])?;
        assert_eq!(proof.digital().len(), 2047);
        assert_eq!(proof.weak_pairs(), 1536);
        black_box(proof);
        Ok(())
    };
    partition()?;
    let start = Instant::now();
    for _ in 0..64 {
        partition()?;
    }
    let partition_ms = start.elapsed().as_secs_f64() * 1e3;
    let mut stepping_ms = 0.;
    let mut signature = None;
    for i in 0..9 {
        let driver = c.clone().vx_transient(config(1), vdd, &[selected])?;
        let start = Instant::now();
        let stats = driver.run(STOP, |s| {
            black_box(s);
        })?;
        if i != 0 {
            stepping_ms += start.elapsed().as_secs_f64() * 1e3;
        }
        assert_eq!(stats.fallback, None);
        assert!(stats.skipped_device_steps > 0 && stats.wakes > 0);
        let counts = (
            stats.steps,
            stats.wakes,
            stats.skipped_device_steps,
            stats.clamp_charge.to_bits(),
        );
        assert_eq!(*signature.get_or_insert(counts), counts);
    }
    eprintln!(
        "partition_ms={partition_ms:.6} stepping_ms={stepping_ms:.6} {:?}",
        signature.unwrap()
    );
    Ok(())
}

#[test]
fn empty_single_and_feedback_islands() -> Result<()> {
    let (empty, rail, _, _) = bank(0, 0)?;
    let proof = empty.vx_islands("vx", rail, &[])?;
    assert!(proof.plan().partitions().is_empty());
    assert!(proof.digital().is_empty());
    let mut monitor = proof.monitor([0.3, 0.9], 0., 0., 1)?;
    let mut x = empty.initial();
    x[rail.0] = VDD;
    assert!(!monitor.step(&mut (), 0., 1., |_, ids, trace| {
        assert!(ids.is_empty());
        trace.observe(0., &x)?;
        trace.observe(1., &x)?;
        trace.balance(0., 0.);
        Ok(())
    })?);
    let mut actual = Vec::new();
    let mut expected = Vec::new();
    let driver = empty.clone().vx_transient(config(1), rail, &[])?;
    let stop = 120. * PS;
    let stats = driver.run(stop, |step| capture(&mut actual, step))?;
    assert_eq!(stats.fallback, Some("no proven islands"));
    let mut sim = Simulator::new(empty, config(1), vec![], true)?;
    while sim.time < stop {
        let (step, _) = sim.step(stop)?;
        capture(&mut expected, &step);
        sim.recycle_step(step);
    }
    compare(&expected, &actual);

    let (one, rail, _, y) = bank(1, 1)?;
    let proof = one.vx_islands("vx", rail, &[])?;
    assert_eq!(proof.digital().len(), 1);
    assert!(proof.is_digital(y));
    let driver = one.vx_transient(config(1), rail, &[])?;
    // No Newton rows remain during the first quiet window.
    let mut low = false;
    let stats = driver.run(STOP, |s| low |= s.last[y.0].abs() < 1e-3)?;
    assert_eq!(stats.slow_partitions, 1);
    assert!(low && stats.wakes > 0 && stats.skipped_device_steps > 0);

    let mut b = CircuitBuilder::new();
    let [rail, p, q, y, z] = ["vdd", "p", "q", "y", "z"].map(|s| b.node(s));
    b.voltage(rail, GROUND, Source::Dc(VDD));
    inverter(&mut b, rail, p, q);
    inverter(&mut b, rail, q, p);
    inverter(&mut b, rail, rail, y);
    inverter(&mut b, rail, rail, z);
    // Same two terminals as the shunt capacitor. This remains an analog load.
    b.diode(z, GROUND, 1e-14, 0.026);
    let c = b.build()?;
    let proof = c.vx_islands("vx", rail, &[])?;
    assert_eq!(proof.plan().gate_edges().len(), 2);
    assert!(!proof.is_digital(p) && !proof.is_digital(q));
    assert!(proof.is_digital(y));
    assert!(!proof.is_digital(z));
    Ok(())
}

#[test]
fn nonfinite_boundaries_rewind_both_attempts() -> Result<()> {
    let (c, rail, input, _) = bank(1, 1)?;
    let proof = c.vx_islands("vx", rail, &[])?;
    let mut x = c.initial();
    x[rail.0] = VDD;
    for invalid in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut monitor = proof.monitor([0.3, 0.9], 0.25, 0.05, 2)?;
        let mut state = vec![11];
        let mut calls = 0;
        let result = monitor.step(&mut state, 0., 1., |s, ids, trace| {
            assert_eq!(s, &[11]);
            calls += 1;
            s.push(calls);
            trace.observe(0., &x)?;
            let mut bad = x.clone();
            bad[if ids.is_empty() { rail } else { input }.0] = invalid;
            trace.observe(1., &bad)?;
            trace.balance(0., 0.);
            Ok(())
        });
        assert!(result.is_err());
        assert_eq!(calls, 2);
        assert_eq!(state, [11]);
        assert_eq!(monitor.counts().invalid, 1);
        assert_eq!(monitor.counts().retries, 1);
        for t in [0., 1.] {
            assert!(!monitor.step(&mut state, t, t + 1., |s, ids, trace| {
                assert!(ids.is_empty());
                s.push(42);
                trace.observe(t, &x)?;
                trace.observe(t + 1., &x)?;
                trace.balance(0., 0.);
                Ok(())
            })?);
        }
        assert_eq!(state, [11, 42, 42]);
        assert_eq!(monitor.active(), proof.digital());

        // A caller cannot mask a bad internal breakpoint with a clean
        // endpoint. Only the monolithic state may survive this attempt.
        assert!(monitor.step(&mut state, 2., 3., |s, ids, trace| {
            trace.observe(2., &x)?;
            if !ids.is_empty() {
                s.push(99);
                let mut bad = x.clone();
                bad[input.0] = invalid;
                assert!(trace.observe(2.5, &bad).is_err());
            }
            trace.observe(3., &x)?;
            trace.balance(0., 0.);
            Ok(())
        })?);
        assert_eq!(state, [11, 42, 42]);
        assert_eq!(monitor.counts().invalid, 2);
    }
    Ok(())
}

// A unilateral transconductance feeds a slow RC plate. The controller
// must publish each interval once even when it replays a rejected window.
#[test]
fn reflux_replay_full_state() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [rail, clk, plate] = ["vdd", "clk", "plate"].map(|s| b.node(s));
    b.voltage(rail, GROUND, Source::Dc(VDD));
    b.voltage(
        clk,
        GROUND,
        Source::Pwl(vec![(0., 0.), (80. * PS, 0.), (92. * PS, VDD)]),
    );
    for lane in 0..6 {
        let mut drive = if lane == 0 { clk } else { rail };
        for j in 0..3 {
            let y = b.node(&format!("inv{lane}_{j}"));
            inverter(&mut b, rail, drive, y);
            drive = y;
        }
        if lane == 0 {
            b.vccs(GROUND, plate, drive, GROUND, 1e-4);
        }
    }
    b.resistor(plate, GROUND, 1e4);
    b.capacitor(plate, GROUND, 0.5e-12);
    let c = b.build()?;
    let mut reference = Vec::new();
    for workers in [1, 4, 8] {
        let mut bits = Vec::new();
        let driver = c.clone().vx_transient(config(workers), rail, &[])?;
        let mut time = 0.0_f64;
        let mut final_v = 0.;
        let stats = driver.run(STOP, |step| {
            assert_eq!(step.start.to_bits(), time.to_bits());
            time = step.end;
            final_v = step.last[plate.0];
            capture(&mut bits, step);
        })?;
        assert_eq!(stats.calibration_workers, workers);
        assert!(stats.reflux_steps > 0 && stats.transferred > 0. && stats.wakes > 0);
        assert_eq!(stats.imbalance, 0.);
        assert_eq!(time, STOP);
        assert!((1.0..1.1).contains(&final_v));
        bits.extend([
            stats.transferred.to_bits(),
            stats.reflux_steps as u64,
            stats.wakes as u64,
        ]);
        if workers == 1 {
            reference = bits;
        } else {
            compare(&reference, &bits);
        }
    }
    if std::env::var_os("VX_DUMP_BITS").is_some() {
        println!("reflux {reference:x?}");
    }
    Ok(())
}
