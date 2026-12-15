//! Synthetic 1.2 V PWM DAC with resistive metal, via loops, lateral coupling
//! between adjacent routes, and a common integrating capacitor.
use std::time::Instant;
use zams_solve::{
    linear::Backend,
    profiling::{Stage, StageTimings},
    *,
};

const PERIOD: f64 = 1. / (1_u64 << 29) as f64;
const TICK: f64 = PERIOD / 64.;

fn pwm_dac(segments: usize) -> (CircuitBuilder, Node) {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.capacitor(out, GROUND, 2e-12);
    let mut previous = Vec::new();
    for lane in 0..8 {
        let pad = b.private_node();
        b.voltage(
            pad,
            GROUND,
            Source::Pulse(PulseWaveform {
                lo: 0.,
                hi: 1.2,
                delay: 2. * TICK,
                rise: TICK,
                fall: TICK,
                width: (7 + 6 * lane) as f64 * TICK,
                period: PERIOD,
            }),
        );
        let mut track = Vec::new();
        let mut last = pad;
        for i in 0..segments {
            let node = b.private_node();
            let skew = ((lane * 11 + i * 7) % 13) as f64;
            b.resistor(last, node, if i == 0 { 48. } else { 0.025 + skew * 0.07 });
            b.capacitor(node, GROUND, (0.4 + skew * 0.12) * 1e-15);
            if i % 7 == 5 {
                b.resistor(track[i - 2], node, 1.3);
            }
            if lane > 0 && i % 3 == 1 {
                b.capacitor(previous[i], node, 0.35e-15);
            }
            track.push(node);
            last = node;
        }
        b.resistor(last, out, 8e3);
        previous = track;
    }
    (b, out)
}

fn run(
    segments: usize,
    workers: usize,
    adaptive: bool,
    mode: SparseLuMode,
    stop: f64,
) -> Result<Vec<u64>> {
    let (builder, out) = pwm_dac(segments);
    let config = Config {
        method: if adaptive {
            Method::Gear2
        } else {
            Method::BackwardEuler
        },
        backend: Backend::Sparse,
        sparse_lu_mode: mode,
        initial_step: TICK,
        max_step: if adaptive { 8. * TICK } else { TICK },
        osdi_workers: workers,
        adaptive,
        ..Config::default()
    };
    let mut sim = Simulator::new(builder.build()?, config, vec![], true)?;
    let mut trace = Vec::new();
    let mut reused = 0;
    let mut timings = StageTimings::default();
    let start = Instant::now();
    while sim.time < stop {
        timings.measure(|| sim.step(stop))?;
        trace.push(sim.time.to_bits());
        assert!(sim.x.iter().all(|v| v.is_finite()));
        trace.extend(sim.x.iter().map(|v| v.to_bits()));
        reused += u64::from(sim.stats.last_linear.reused_factor);
        assert!(sim.stats.accepted < 16000);
    }
    let (factors, refactors) = sim.circuit.sparse_calls();
    let stats = &sim.stats;
    eprintln!("{workers}T n={} {mode:?} adaptive={adaptive} wall={:?} accepted={} rejected={} reused={reused} calls=({factors},{refactors}) factor={:?} refactor={:?} solve={:?} Vout={}",
        sim.x.len(), start.elapsed(), stats.accepted, stats.rejected,
        timings.elapsed(Stage::Factor), timings.elapsed(Stage::Refactor),
        timings.elapsed(Stage::Solve), sim.voltage(out));
    assert_eq!(sim.time, stop);
    assert_eq!(stats.rejected, stats.lte_rejected);
    if stop == 2. * PERIOD {
        // A first-order estimate neglecting metal parasitics gives ~0.38 V
        // at the end of the second low plateau (8 kOhm / 8, 2 pF).
        assert!((sim.voltage(out) - 0.38).abs() < 0.01);
    }
    if mode == SparseLuMode::FullFactorPerStage {
        assert_eq!((factors, refactors), (stats.accepted + stats.rejected, 0));
        assert_eq!(reused, 0);
    } else if adaptive {
        assert!(stats.rejected < stats.accepted / 4);
        assert!(refactors > stats.accepted / 2);
    } else {
        assert_eq!(stats.accepted, 128);
        assert_eq!(reused, stats.accepted - 1);
        assert_eq!((factors, refactors), (1, 0));
    }
    trace.extend([stats.rejected, sim.trajectory_hash]);
    Ok(trace)
}

#[test]
fn routed_pwm_dac() -> Result<()> {
    // Cover both long fixed-step routes and frequent adaptive updates.
    for (segments, adaptive) in [(80, false), (24, true)] {
        let simulate = |workers, mode| run(segments, workers, adaptive, mode, 2. * PERIOD);
        let reference = simulate(1, SparseLuMode::CrossStageRefactor)?;
        assert!(reference == simulate(20, SparseLuMode::CrossStageRefactor)?);
        if !adaptive {
            assert!(reference == simulate(1, SparseLuMode::FullFactorPerStage)?);
        }
    }
    Ok(())
}

#[test]
fn adaptive_edge_matches_fresh_numeric_analysis() -> Result<()> {
    let run = |mode| run(24, 1, true, mode, 5. * TICK);
    assert!(run(SparseLuMode::FullFactorPerStage)? == run(SparseLuMode::CrossStageRefactor)?);
    Ok(())
}

#[test]
fn parallel_refactors_match_both_tr_bdf2_stages() -> Result<()> {
    // More than 2048 unknowns with narrow elimination levels.
    // Split the rising edge at irregular intervals so k changes between
    // steps but stays fixed between the two stages of each step.
    let simulate = |osdi_workers, sparse_lu_mode| -> Result<_> {
        let (b, _) = pwm_dac(256);
        let config = Config {
            method: Method::TrBdf2,
            osdi_workers,
            sparse_lu_mode,
            adaptive: false,
            initial_step: TICK,
            max_step: TICK,
            ..Config::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        let mut trace = Vec::new();
        for quarter in [4, 8, 9, 11, 12, 15, 16, 20] {
            let stop = quarter as f64 * TICK / 4.;
            while sim.time < stop {
                let (step, _) = sim.step(stop)?;
                trace.extend([step.middle.to_bits(), step.end.to_bits()]);
                trace.extend(
                    step.stage
                        .iter()
                        .chain(step.last.iter())
                        .map(|v| v.to_bits()),
                );
            }
        }
        assert_eq!(sim.stats.rejected, 0);
        if sparse_lu_mode == SparseLuMode::CrossStageRefactor {
            let (full, updates) = sim.circuit.sparse_calls();
            assert_eq!(full, 1);
            assert!(updates >= 4);
        }
        Ok(trace)
    };
    let fresh = simulate(1, SparseLuMode::FullFactorPerStage)?;
    for workers in [1, 20] {
        assert!(fresh == simulate(workers, SparseLuMode::CrossStageRefactor)?);
    }
    Ok(())
}

#[test]
fn loaded_pwm_dac_converges_and_conserves_output_charge() -> Result<()> {
    let run = |workers| -> Result<_> {
        let (mut b, out) = pwm_dac(24);
        b.diode(out, GROUND, 2e-11, 0.026);
        let config = Config {
            method: Method::BackwardEuler,
            initial_step: TICK,
            max_step: TICK,
            adaptive: false,
            osdi_workers: workers,
            ..Config::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        let mut trace = Vec::new();
        while sim.time < 2. * PERIOD {
            let before = sim.voltage(out);
            let (step, _) = sim.step(2. * PERIOD)?;
            let current = sim.circuit.flow(sim.time, &sim.x)?[out.0];
            let stored = 2e-12 * (sim.voltage(out) - before) / (step.end - step.start);
            assert!((current + stored).abs() < 1e-12);
            trace.extend(sim.x.iter().map(|v| v.to_bits()));
        }
        assert_eq!(sim.stats.rejected, 0);
        assert_eq!(sim.stats.accepted, 128);
        assert!((0.2..0.37).contains(&sim.voltage(out)));
        trace.push(sim.trajectory_hash);
        Ok(trace)
    };
    assert!(run(1)? == run(20)?);
    Ok(())
}

#[test]
fn long_routes_alternate_refactors_and_rhs_only_steps() -> Result<()> {
    let simulate = |osdi_workers| -> Result<_> {
        let (builder, out) = pwm_dac(512);
        let config = Config {
            method: Method::BackwardEuler,
            backend: Backend::Sparse,
            sparse_lu_mode: SparseLuMode::CrossStageRefactor,
            initial_step: TICK,
            max_step: TICK,
            adaptive: false,
            osdi_workers,
            ..Config::default()
        };
        let mut sim = Simulator::new(builder.build()?, config, vec![], true)?;
        let mut timings = StageTimings::default();
        let mut bits = Vec::new();
        let mut reused = 0;
        let start = Instant::now();
        for i in 0..96 {
            let dt = if i % 4 < 2 { TICK } else { TICK / 2. };
            let stop = sim.time + dt;
            timings.measure(|| sim.step(stop))?;
            assert_eq!(sim.time, stop);
            assert!(sim.x.iter().all(|x| x.is_finite()));
            bits.extend(sim.x.iter().map(|x| x.to_bits()));
            reused += u64::from(sim.stats.last_linear.reused_factor);
        }
        eprintln!(
            "{osdi_workers}T n={} wall={:?} refactor={:?} solve={:?} reused={reused} calls={:?} hash={:x}",
            sim.x.len(),
            start.elapsed(),
            timings.elapsed(Stage::Refactor),
            timings.elapsed(Stage::Solve),
            sim.circuit.sparse_calls(),
            sim.trajectory_hash
        );
        assert!(sim.voltage(out) > 0.);
        assert_eq!(sim.stats.rejected, 0);
        assert_eq!(sim.circuit.sparse_calls(), (1, 47));
        assert_eq!(reused, 48);
        bits.push(sim.trajectory_hash);
        Ok(bits)
    };
    assert!(simulate(1)? == simulate(20)?);
    Ok(())
}
