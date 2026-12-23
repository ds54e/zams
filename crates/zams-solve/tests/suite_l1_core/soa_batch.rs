use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use std::time::{Duration, Instant};
use zams_solve::{
    linear::Backend, AnalyticWaveform, CircuitBuilder, Config, Method, Node, Result, Simulator,
    SoaPeak, Source, TabulatedPassive, GROUND,
};

const H: f64 = 1. / 64.;

fn config(method: Method) -> Config {
    Config {
        method,
        adaptive: false,
        max_step: H,
        initial_step: H,
        ..Config::default()
    }
}

// Different RC delays give neighboring probes distinct extrema in the same step.
fn filter_bank(method: Method) -> Result<(Simulator, Vec<(Node, Node)>)> {
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let wave = AnalyticWaveform::parse("sin", &[0.1, 1., 1., 0., 0., 7.], H, 1.)?;
    let branch = b.voltage(input, GROUND, Source::Analytic(wave));
    let mut nodes = Vec::new();
    for i in 0..8 {
        let node = b.node(&format!("rc{i}"));
        b.resistor(input, node, 1.);
        b.capacitor(node, GROUND, (i as f64 + 1.) * H / 3.);
        nodes.push(node);
    }
    let mut probes = Vec::new();
    for (i, &node) in nodes.iter().enumerate() {
        probes.extend([
            (node, GROUND),
            (input, node),
            (node, nodes[(i + 1) % nodes.len()]),
            if i == 0 {
                (branch, GROUND)
            } else {
                (nodes[(i + 3) % nodes.len()], node)
            },
        ]);
    }
    Ok((
        Simulator::new(b.build()?, config(method), vec![], true)?,
        probes,
    ))
}

fn bits(p: SoaPeak) -> (u64, u64) {
    (p.time.to_bits(), p.value.to_bits())
}

fn compare_32(method: Method) -> Result<(Duration, Duration)> {
    let (mut batch, probes) = filter_bank(method)?;
    let start = Instant::now();
    let peaks = batch.peak_soa_batch(&probes, 1.)?;
    let batch_time = start.elapsed();
    assert_eq!(peaks.len(), 32);
    assert!(
        peaks.iter().any(|p| (p.time / H).fract() != 0.),
        "{method:?}: {peaks:?}"
    );

    let mut single_time = Duration::ZERO;
    for (peak, &(p, n)) in peaks.into_iter().zip(&probes) {
        let (mut single, _) = filter_bank(method)?;
        let start = Instant::now();
        let expected = single.peak_soa(p, n, 1.)?;
        single_time += start.elapsed();
        assert_eq!(bits(peak), bits(expected), "{method:?} {p:?} {n:?}");
    }
    Ok((batch_time, single_time))
}

#[test]
fn batch_matches_32_signed_single_peaks_bit_for_bit() -> Result<()> {
    for method in [Method::BackwardEuler, Method::Gear2, Method::TrBdf2] {
        compare_32(method)?;
    }
    Ok(())
}

#[test]
fn batch_takes_at_most_twenty_percent_of_32_single_runs() -> Result<()> {
    let mut batch = Duration::ZERO;
    let mut single = Duration::ZERO;
    for _ in 0..5 {
        let (b, s) = compare_32(Method::BackwardEuler)?;
        batch += b;
        single += s;
    }
    println!(
        "32 probes, five runs: batch {batch:?}, singles {single:?} ({:.2}%)",
        100. * batch.as_secs_f64() / single.as_secs_f64()
    );
    assert!(batch * 5 <= single);
    Ok(())
}

#[test]
fn opaque_mesh_and_chord_replay_are_shared() -> Result<()> {
    fn run(k: usize) -> Result<(usize, Vec<SoaPeak>)> {
        let calls = Arc::new(AtomicUsize::new(0));
        let count = calls.clone();
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.resistor(p, GROUND, 1.);
        b.smooth_current(GROUND, p, move |t| {
            count.fetch_add(1, Ordering::Relaxed);
            (t, 1.)
        });
        let mut s = Simulator::new(b.build()?, config(Method::BackwardEuler), vec![], true)?;
        let peaks = s.peak_soa_batch(&vec![(p, GROUND); k], H)?;
        assert_eq!(s.stats.accepted, 1);
        Ok((calls.load(Ordering::Relaxed), peaks))
    }
    let (single_calls, single) = run(1)?;
    let (batch_calls, batch) = run(32)?;
    assert_eq!(batch_calls, single_calls);
    assert_eq!(batch, vec![single[0]; 32]);
    assert_eq!(bits(single[0]), (H.to_bits(), H.to_bits()));
    Ok(())
}

#[test]
fn main_sparse_workspace_and_continuation_match_bare_advance() -> Result<()> {
    fn circuit() -> Result<(Simulator, Node)> {
        let mut b = CircuitBuilder::new();
        let p = b.node("in");
        let wave = AnalyticWaveform::parse("sin", &[0., 0.1, 1., 0., 0., 7.], H, 1.)?;
        b.voltage(p, GROUND, Source::Analytic(wave));
        for i in 0..32 {
            let n = b.node(&format!("load{i}"));
            b.resistor(p, n, 1.);
            b.capacitor(n, GROUND, H);
            b.diode(n, GROUND, 1e-6, 0.026);
        }
        let mut cfg = config(Method::SpiceTrap);
        cfg.backend = Backend::Sparse;
        Ok((Simulator::new(b.build()?, cfg, vec![], true)?, p))
    }
    let (mut batch, p) = circuit()?;
    let (mut bare, _) = circuit()?;
    batch.advance(H)?;
    bare.advance(H)?;
    let peaks = batch.peak_soa_batch(&[(p, GROUND), (GROUND, p)], 0.5)?;
    assert!((peaks[0].time / H).fract() != 0.);
    assert_eq!(peaks[0].value, -peaks[1].value);
    bare.advance(0.5)?;
    for stop in [0.5, 0.75] {
        batch.advance(stop)?;
        bare.advance(stop)?;
        let calls = bare.circuit.sparse_calls();
        assert!(calls.0 + calls.1 > 0);
        assert_eq!(batch.circuit.sparse_calls(), calls);
        assert_eq!(batch.stats.accepted, bare.stats.accepted);
        assert_eq!(batch.stats.rejected, bare.stats.rejected);
        assert_eq!(batch.trajectory_hash, bare.trajectory_hash);
        assert!(batch
            .x
            .iter()
            .zip(bare.x.iter())
            .all(|(a, b)| a.to_bits() == b.to_bits()));
    }
    Ok(())
}

#[test]
fn invalid_batch_is_rejected_before_advancing_and_empty_batch_advances() -> Result<()> {
    let (mut s, probes) = filter_bank(Method::Trapezoidal)?;
    for (pairs, stop) in [
        (vec![probes[0], (GROUND, Node(s.x.len()))], H),
        (vec![], f64::NAN),
        (vec![], -H),
    ] {
        assert!(s.peak_soa_batch(&pairs, stop).is_err());
        assert_eq!(s.time, 0.);
    }
    assert!(s.peak_soa_batch(&[], H)?.is_empty());
    assert_eq!(s.time, H);
    let (p, n) = probes[0];
    let peaks = s.peak_soa_batch(&[(p, n), (p, p)], H)?;
    assert_eq!(bits(peaks[0]), (H.to_bits(), s.voltage(p).to_bits()));
    assert_eq!(bits(peaks[1]), (H.to_bits(), 0));
    Ok(())
}

#[test]
fn exp_peak_is_resolved_on_the_main_mesh_and_replays_exactly() -> Result<()> {
    let deck = zams_solve::parse_spice_str(
        "EXP stress\nV1 out 0 EXP(0 1 10u 1n 10u 10n)\nR1 out 0 1k\n.tran 1u 100u",
        None,
    )?;
    let build = |min_step, workers| -> Result<Simulator> {
        let mut cfg = deck.transient_config()?;
        cfg.min_step = min_step;
        cfg.osdi_workers = workers;
        Simulator::new(unsafe { deck.build_circuit()? }, cfg, vec![], true)
    };
    let mut batch = build(1e-21, 1)?;
    let out = batch.circuit.node("out").unwrap();
    let stop = 100e-6;
    let peaks = batch.peak_soa_batch(&[(out, GROUND), (GROUND, out)], stop)?;
    let peak = peaks[0];
    let dt = 10_f64.ln() / (1e9 - 1e8);
    let expected = (-dt * 1e8).exp() - (-dt * 1e9).exp();
    assert!(peak.time_resolved && peak.value > 0.5, "{peak:?}");
    assert!((peak.time - (10e-6 + dt)).abs() < 15e-12, "{peak:?}");
    assert!((peak.value - expected).abs() < 1e-5, "{peak:?}");
    assert_eq!(peaks[1].value, -peak.value);
    assert_eq!(peaks[1].time, peak.time);
    assert!(batch.stats.accepted < 1000, "{}", batch.stats.accepted);

    let mut bare = build(1e-21, 1)?;
    bare.advance(stop)?;
    assert_eq!(batch.trajectory_hash, bare.trajectory_hash);
    assert_eq!(batch.stats.accepted, bare.stats.accepted);
    let mut parallel = build(1e-21, 20)?;
    assert_eq!(bits(peak), bits(parallel.peak_soa(out, GROUND, stop)?));
    assert_eq!(batch.trajectory_hash, parallel.trajectory_hash);

    let mut limited = build(1e-9, 1)?;
    assert!(limited.peak_soa(out, GROUND, 9e-6)?.time_resolved);
    let observed = limited.peak_soa(out, GROUND, stop)?;
    assert!(
        !observed.time_resolved && observed.value > 0.5,
        "{observed:?}"
    );
    let missed = build(1e-6, 1)?.peak_soa(out, GROUND, stop)?;
    assert!(!missed.time_resolved && missed.value < 0.5, "{missed:?}");
    Ok(())
}

#[test]
fn soa_includes_outgoing_capacitor_current_at_ramp_corner() -> Result<()> {
    let deck = zams_solve::parse_spice_str(
        "Supply ramp with a falling load
V1 rail 0 PWL(0 1 1u 1 1.01u 2)
C1 rail 0 10p
I1 rail 0 PWL(0 1m 1u 1m 1.01u 0)
.tran 100n 2u",
        None,
    )?;
    let run = |workers| -> Result<_> {
        let mut cfg = deck.transient_config()?;
        cfg.osdi_workers = workers;
        let mut sim = Simulator::new(unsafe { deck.build_circuit()? }, cfg, vec![], true)?;
        let branch = sim.circuit.branch("v1").unwrap();
        let peak = sim.peak_soa(branch, GROUND, 2e-6)?;
        // At the corner the load still draws 1 mA and C dV/dt adds another 1 mA.
        assert!(
            peak.time_resolved && (peak.value + 2e-3).abs() < 1e-14,
            "{peak:?}"
        );
        assert_eq!(peak.time, 1e-6);
        Ok((bits(peak), sim.trajectory_hash))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn soa_retains_accepted_peak_missed_by_opaque_replay() -> Result<()> {
    let run = |workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.resistor(out, GROUND, 1.);
        b.smooth_current(GROUND, out, |t| {
            let u = (t - 128e-9) / 1e-9;
            let pulse = (-u * u).exp();
            (pulse, -2e9 * u * pulse)
        });
        let cfg = Config {
            osdi_workers: workers,
            method: Method::SpiceTrap,
            initial_step: 1e-9,
            max_step: 100e-9,
            ..Config::default()
        };
        let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
        let peak = sim.peak_soa(out, GROUND, 10e-6)?;
        assert!(!peak.time_resolved);
        assert_eq!((peak.time, peak.value), (128e-9, 1.));
        Ok((bits(peak), sim.trajectory_hash))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn nonlinear_window_only_refines_time_driven_memoryless_stress() -> Result<()> {
    let run = |width: f64, cap, dc, osdi_workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        let drive = if dc {
            Source::Dc(0.25)
        } else {
            Source::Pwl(vec![(0., 0.), (1e-9, 1.)])
        };
        let src = b.voltage(input, GROUND, drive);
        // A resistance dip at 250 mV is invisible at both endpoints and
        // the midpoint of the nominal step, even for the wider window.
        b.device(Box::new(TabulatedPassive::resistor(
            [input, GROUND],
            300.,
            &[0.25 - width / 2., 0.25, 0.25 + width / 2.],
            &[300.],
            &[1e6, 100., 1e6],
        )?));
        if cap {
            b.capacitor(input, GROUND, 10e-15);
        }
        let cfg = Config {
            initial_step: 1e-9,
            max_step: 1e-9,
            osdi_workers,
            ..config(Method::BackwardEuler)
        };
        let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
        assert!(sim.peak_soa(src, GROUND, 0.)?.time_resolved);
        let mark = sim.snapshot()?;
        let peak = sim.peak_soa(src, GROUND, 1e-9)?;
        assert_eq!(peak.time_resolved, dc, "{peak:?}");
        // The ideal ramp adds 10 µA through C, but the original mesh still
        // misses the 2.5 mA conduction peak. Check both on the refined mesh.
        let ramp_current = if cap && !dc { 10e-6 } else { 0. };
        assert!(
            (peak.value + 2.5e-3 + ramp_current).abs() < 1e-11,
            "{peak:?}"
        );
        let hash = sim.trajectory_hash;
        sim.restore(&mark)?;
        sim.advance(1e-9)?;
        assert_eq!(sim.trajectory_hash, hash);
        Ok((bits(peak), hash))
    };
    for width in [0.2, 0.01] {
        for (cap, dc) in [(false, false), (true, false), (false, true)] {
            assert_eq!(run(width, cap, dc, 1)?, run(width, cap, dc, 20)?);
        }
    }
    Ok(())
}

#[test]
fn soa_diode_clamp_resolves_the_drive_peak_between_samples() -> Result<()> {
    let run = |workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        let vt = 0.02585;
        let isat = 1e-14;
        let current = 2.316e-3_f64;
        let amplitude = vt * (current / isat).ln_1p();
        let wave = AnalyticWaveform::parse("sin", &[0., amplitude, 1e6], 30e-9, 1e-6)?;
        let src = b.voltage(input, GROUND, Source::Analytic(wave));
        b.diode(input, GROUND, isat, vt);
        let cfg = Config {
            initial_step: 0.3e-9,
            max_step: 500e-9,
            method: Method::SpiceTrap,
            osdi_workers: workers,
            ..Config::default()
        };
        let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
        let mark = sim.snapshot()?;
        let peak = sim.peak_soa(src, GROUND, 1e-6)?;
        assert!(!peak.time_resolved && peak.value.abs() > 2e-3, "{peak:?}");
        assert!((peak.value + current).abs() < 1e-12, "{peak:?}");
        assert!((peak.time - 250e-9).abs() < 1e-15, "{peak:?}");
        let hash = sim.trajectory_hash;
        sim.restore(&mark)?;
        sim.advance(1e-6)?;
        assert_eq!(hash, sim.trajectory_hash);
        Ok((bits(peak), hash))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}
