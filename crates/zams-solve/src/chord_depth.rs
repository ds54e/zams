use super::*;
use crate::{Config, Method, Simulator};

#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Counts {
    pub stages: usize,
    pub modifiable: usize,
    pub solves: usize,
    pub deepest: u8,
    pub rollbacks: usize,
    pub entry_probes: usize,
    pub entries: usize,
    pub accepted: usize,
    pub advanced: usize,
    pub small_advanced: usize,
    pub entry_rollbacks: usize,
    pub failed: usize,
}

fn counts(c: &Circuit) -> Counts {
    c.workspace.lock().unwrap().chords
}

fn resistor() -> Result<(CircuitBuilder, Node)> {
    let mut b = CircuitBuilder::with_mock_resistor()?;
    let out = b.node("out");
    b.add_osdi_instance("resistor", &[], &[], &[], &[out, GROUND], 25.)?;
    Ok((b, out))
}

struct Law<F>([Node; 1], F);
impl<F: Fn(f64, f64) -> (f64, f64) + Send + Sync> DeviceEval for Law<F> {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
        (s.f[0], s.jf[0]) = self.1(p.x[0], p.time);
        Default::default()
    }
}

#[test]
fn smooth_osdi_chain_saves_a_refactor() -> Result<()> {
    let (mut b, out) = resistor()?;
    b.device(Box::new(Law([out], |v, _| (v + 0.5 * v * v, 1. + v))));
    let c = b.build()?;
    let run = |depth, full| -> Result<_> {
        let mut c = c.worker_clone()?;
        c.chord_depth = depth;
        c.workspace.lock().unwrap().full_newton = full;
        let (x, report) = c
            .factored_stage(1., &[0.], 1., &[0.004], &Backend::Sparse, &mut None)
            .map_err(|e| e.cause)?;
        let calls = c.sparse_calls();
        let work = counts(&c);
        eprintln!(
            "depth {depth} full {full} iterations {} calls {calls:?} {work:?}",
            report.iterations
        );
        assert_eq!(report.iterations, 3);
        Ok((x[0], work.solves, calls.1))
    };
    let full = run(1, true)?;
    let one = run(1, false)?;
    let three = run(3, false)?;
    assert!(three.1 > one.1 && three.2 < one.2);
    let error = (three.0 - full.0).abs();
    eprintln!("smooth error {error:e}");
    let [reltol, abstol, vntol] = c.core.tolerances;
    assert!(error <= vntol + reltol * full.0.abs());
    let current = 1.001 * three.0 + 0.5 * three.0 * three.0;
    assert!((current - 0.004).abs() <= abstol + reltol * (current.abs() + 0.004));
    Ok(())
}

#[test]
fn switching_chord_widens_only_after_the_first_update() -> Result<()> {
    // Newton first moves to 1/16 V, then takes a second, undamped
    // step to the root. Only that second step may seed a wider chord.
    for change in [0.03125, 0.125, 0.15625] {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        let root = 0.0625 + change;
        b.device(Box::new(Law([out], move |v, _| {
            if v < 0.0625 {
                (v - 0.0625, 1.)
            } else {
                (v - root, 1.)
            }
        })));
        let c = b.build()?;
        for depth in [1, 4] {
            let mut c = c.worker_clone()?;
            c.chord_depth = depth;
            let (x, _) = c.stage(1., &[0.], 1., &[0.], &Backend::Sparse)?;
            assert_eq!(x[0], root);
            assert_eq!(counts(&c).solves, usize::from(depth > 1 && change <= 0.15));
        }
    }
    Ok(())
}

#[test]
fn divergent_second_chord_retries_from_its_input() -> Result<()> {
    // In units of H the first solve reaches 65536, then chords reach
    // 65280 and 65282. The last update overshoots the root at 65280.5.
    const H: f64 = 1. / 16777216.;
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    let trace = Arc::new(std::sync::Mutex::new(Vec::new()));
    let inputs = trace.clone();
    b.device(Box::new(Law([out], move |v: f64, _| {
        let x = v / H;
        inputs.lock().unwrap().push(x);
        if x < 65000. {
            (v, 1.)
        } else if x < 65280. {
            let g = 534. / 280.;
            ((65000. + g * (x - 65000.)) * H, g)
        } else if x < 65284. {
            ((65534. + 4. * (x - 65280.)) * H, 4.)
        } else {
            let g = 242. / 252.;
            ((65550. + g * (x - 65284.)) * H, g)
        }
    })));
    let mut c = b.build()?;
    c.chord_depth = 3;
    let (x, _) = c.stage(1., &[0.], 1., &[65536. * H], &Backend::Sparse)?;
    let inputs = trace.lock().unwrap();
    assert_eq!(x[0], 65280.5 * H);
    assert_eq!(counts(&c).rollbacks, 1);
    assert_eq!(counts(&c).deepest, 2);
    assert!(
        inputs.windows(3).any(|w| w == [65282., 65280., 65280.5]),
        "{inputs:?}"
    );
    Ok(())
}

fn fixed(depth: u8) -> Config {
    Config {
        backend: Backend::Sparse,
        initial_step: 1.,
        max_step: 1.,
        adaptive: false,
        chord_depth: depth,
        ..Config::default()
    }
}

#[test]
fn entry_chain_respects_each_depth() -> Result<()> {
    // The first stage has unit slope. A 0.9% change at the second
    // stage qualifies each successive correction for another probe.
    let (mut b, out) = resistor()?;
    b.device(Box::new(Law([out], |v, t| {
        if t < 1. {
            (0.999 * v, 0.999)
        } else {
            (1.008 * v - 0.008, 1.008)
        }
    })));
    let c = b.build()?;
    for depth in 2..=4 {
        let mut sim = Simulator::new(c.worker_clone()?, fixed(depth), vec![], true)?;
        let step = sim.step(1.)?.0;
        let work = counts(&sim.circuit);
        assert_eq!(work.entries, 1);
        assert_eq!(work.deepest, depth, "{work:?}");
        assert_eq!(work.failed, 0);
        assert!((step.last[out.0] - 0.008 / 1.009).abs() < 1e-10);
    }
    Ok(())
}

#[test]
fn entry_skips_distant_and_failed_predictors() -> Result<()> {
    // The first stage reaches m. Extrapolation predicts about 1.71 m,
    // but at the endpoint the slope quadruples and the root is 1.5 m.
    for (m, cutoff) in [(0.005, false), (0.05, false), (0.005, true)] {
        let (mut b, out) = resistor()?;
        b.device(Box::new(Law([out], move |v, t| {
            if t < 1. {
                (0.999 * v - if t == 0. { 0. } else { m }, 0.999)
            } else if cutoff && v > 1.6 * m {
                (f64::NAN, f64::NAN)
            } else {
                (3.999 * v - 6. * m, 3.999)
            }
        })));
        let c = b.build()?;
        let run = |depth| -> Result<_> {
            let mut sim = Simulator::new(
                c.worker_clone()?,
                Config {
                    adaptive: true,
                    atol: 0.1,
                    ..fixed(depth)
                },
                vec![],
                true,
            )?;
            let step = sim.step(1.)?.0;
            let work = counts(&sim.circuit);
            assert_eq!(step.end, 1.);
            assert_eq!(sim.stats.rejection_reasons.newton, u64::from(cutoff));
            assert!((step.last[out.0] - 1.5 * m).abs() < 1e-14);
            let probe = depth > 1 && m == 0.005;
            assert_eq!(
                work.entry_probes,
                usize::from(probe),
                "{m} {cutoff} {work:?}"
            );
            assert_eq!(work.entry_rollbacks, usize::from(probe && !cutoff));
            Ok(step.last[out.0].to_bits())
        };
        let expected = run(1)?;
        for depth in 2..=4 {
            assert_eq!(run(depth)?, expected);
        }
    }
    Ok(())
}

#[test]
fn failed_attempt_discards_the_tangent() -> Result<()> {
    let (mut b, out) = resistor()?;
    b.device(Box::new(Law([out], |v, t| {
        if t < 1. {
            (v, 1.)
        } else {
            (f64::NAN, f64::NAN)
        }
    })));
    let mut sim = Simulator::new(b.build()?, fixed(3), vec![], true)?;
    assert!(sim.step(1.).is_err());
    let w = sim.circuit.workspace.lock().unwrap();
    assert_eq!(w.chords.entry_probes, 1);
    assert_eq!(w.chords.entries, 0);
    assert!(w.stage_tangent.is_none());
    Ok(())
}

#[test]
fn zero_and_nonfinite_history_on_an_armed_tangent() -> Result<()> {
    let circuit = resistor()?.0.build()?;
    for history in [0., -0., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let run = |workers, depth| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.chord_depth = depth;
            c.set_osdi_workers(workers);
            let (mid, _) = c.stage(0.5, &[0.], 2., &[0.], &Backend::Sparse)?;
            c.arm_stage_tangent();
            let result = c.stage(1., &mid, 2., &[history], &Backend::Sparse);
            let w = c.workspace.lock().unwrap();
            assert_eq!(w.chords.entry_probes, usize::from(depth > 1));
            if history.is_finite() {
                let (x, _) = result?;
                assert_eq!(x[0], 0.);
                Ok(Ok(x[0].to_bits()))
            } else {
                assert_eq!(w.chords.entries, 0);
                assert!(w.stage_tangent.is_none());
                Ok(Err(result.unwrap_err().to_string()))
            }
        };
        let fresh = run(1, 1)?;
        for workers in [1, 4, 8] {
            assert_eq!(run(workers, 4)?, fresh);
        }
    }
    Ok(())
}

#[test]
fn entry_failure_retries_the_predictor_without_cutback() -> Result<()> {
    // The second stage quadruples the conductance. The old tangent
    // predicts 4 mV, tripling the residual instead of reducing it.
    let (mut b, out) = resistor()?;
    b.device(Box::new(Law([out], |v, t| {
        if t < 1. {
            (0., 0.)
        } else {
            (0.003 * v - 4e-6, 0.003)
        }
    })));
    let c = b.build()?;
    let run = |depth, full| -> Result<_> {
        let mut sim = Simulator::new(c.worker_clone()?, fixed(depth), vec![], true)?;
        sim.circuit.workspace.lock().unwrap().full_newton = full;
        let mut steps = vec![];
        while sim.time < 2. {
            let step = sim.step(2.)?.0;
            steps.push((step.end.to_bits(), step.last[out.0].to_bits()));
        }
        let work = counts(&sim.circuit);
        eprintln!("entry rollback depth {depth} full {full} {work:?}");
        assert_eq!(sim.stats.rejection_reasons.newton, 0);
        assert_eq!(work.failed, 0);
        if depth > 1 && !full {
            assert_eq!(work.entry_rollbacks, 1);
        }
        Ok(steps)
    };
    let steps = run(3, false)?;
    assert_eq!(steps, run(1, false)?);
    assert_eq!(steps, run(3, true)?);
    Ok(())
}

#[test]
fn small_entry_requires_the_correction_estimate() -> Result<()> {
    // A 0.5 uV update passes the voltage and current tests. With a 1 nS
    // tangent the 1.5 fA residual still implies a 1.5 uV correction.
    let (mut b, _) = resistor()?;
    let weak = b.node("weak");
    b.device(Box::new(Law([weak], |v, t| {
        if t < 1. {
            (1e-9 * v, 1e-9)
        } else {
            (4e-9 * v - 5e-16, 4e-9)
        }
    })));
    let mut sim = Simulator::new(b.build()?, fixed(3), vec![], true)?;
    let step = sim.step(1.)?.0;
    let work = counts(&sim.circuit);
    eprintln!("small entry {work:?}");
    assert_eq!(work.small_advanced, 1);
    assert_eq!(work.accepted, 0);
    assert_eq!(work.failed, 0);
    assert!((step.last[weak.0] - 1.25e-7).abs() < 1e-18);
    Ok(())
}

#[test]
fn entry_requires_live_matching_factor() -> Result<()> {
    let (b, _) = resistor()?;
    let c = b.build()?;
    let run = |depth, change| -> Result<_> {
        let mut c = c.worker_clone()?;
        c.chord_depth = depth;
        let k = 2.;
        let (mid, _) = c.stage(0.5, &[0.], k, &[1e-6], &Backend::Sparse)?;
        if depth > 1 {
            let mut w = c.workspace.lock().unwrap();
            assert!(w.direct_factor_current(k));
            let carry = w.stage_tangent.as_mut().unwrap();
            assert!(!carry.armed);
            carry.armed = true;
            match change {
                "reset" => {
                    drop(w);
                    c.reset_replay_caches();
                    assert!(c.workspace.lock().unwrap().stage_tangent.is_none());
                }
                "stamp" => {
                    let slot = &mut w.native.as_mut().unwrap().jr[0];
                    *slot = slot.next_up();
                }
                "invalidate" => w.sparse.sparse[0]
                    .as_mut()
                    .unwrap()
                    .factorization
                    .sparse_numeric()
                    .unwrap()
                    .invalidate_numeric(),
                "coefficient" => carry.k_bits = k.next_up().to_bits(),
                _ => {}
            }
        }
        let (last, _) = c.stage(1., &mid, k, &[2e-6], &Backend::Sparse)?;
        let expected = usize::from(depth > 1 && change == "none");
        assert_eq!(counts(&c).entry_probes, expected, "{change}");
        assert_eq!(counts(&c).entries, expected);
        Ok(last[0].to_bits())
    };
    let default = run(1, "none")?;
    for change in ["none", "reset", "stamp", "coefficient", "invalidate"] {
        assert_eq!(run(3, change)?, default);
    }
    Ok(())
}

#[test]
fn trap_and_gear_builtin_entry_keeps_the_tight_predictor_radius() -> Result<()> {
    // The unlimited check for a built-in law leaves the row matrix active.
    // Its saved sparse tangent is still valid for a nearby prediction.
    for slope in [1. / 128., 1. / 64.] {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.device(Box::new(Law([out], move |v, t| {
            let offset = if t == 3. { 1. / 1024. } else { 0. };
            (v - (slope * t + offset), 1.)
        })));
        let c = b.build()?;
        for method in [Method::SpiceTrap, Method::Gear2] {
            let config = Config {
                method,
                adaptive: true,
                atol: 0.01,
                ..fixed(4)
            };
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            sim.advance(3.)?;
            assert_eq!(sim.stats.accepted, 3);
            assert_eq!(sim.voltage(out), 3. * slope + 1. / 1024.);
            let work = counts(&sim.circuit);
            assert_eq!(
                work.entries,
                usize::from(slope <= 0.01),
                "{method:?} {work:?}"
            );
            assert_eq!(work.entry_rollbacks, 0);
        }
    }
    Ok(())
}

#[test]
fn only_second_tr_bdf2_stage_probes_on_entry_and_replays() -> Result<()> {
    let c = CircuitBuilder::mock_rc_ramp(129, false)?;
    let make = |method, chord_depth, osdi_workers| {
        Simulator::new(
            c.worker_clone()?,
            Config {
                method,
                chord_depth,
                osdi_workers,
                backend: Backend::Sparse,
                initial_step: 5e-12,
                max_step: 10e-12,
                ..Default::default()
            },
            vec![],
            true,
        )
    };
    let trace = |sim: &mut Simulator, bits: &mut Vec<u64>| -> Result<()> {
        bits.clear();
        while sim.time < 0.5e-9 {
            let s = sim.step(0.5e-9)?.0;
            bits.extend([s.end.to_bits(), sim.stats.rejected, sim.trajectory_hash]);
            for row in [
                &s.stage[..],
                &s.last,
                sim.accepted_charge(),
                sim.accepted_qdot(),
            ] {
                bits.extend(row.iter().map(|x| x.to_bits()));
            }
        }
        Ok(())
    };
    for method in [Method::Gear2, Method::SpiceTrap, Method::TrBdf2] {
        let mut sim = make(method, 1, 1)?;
        sim.advance(0.5e-9)?;
        let work = counts(&sim.circuit);
        assert_eq!(work.entry_probes, 0);
        assert_eq!(work.entries, 0);
        assert!(sim
            .circuit
            .workspace
            .lock()
            .unwrap()
            .stage_tangent
            .is_none());
    }
    // On a new segment Trap and Gear have no matching tangent until
    // two consecutive second-order steps use the same coefficient.
    for method in [Method::Gear2, Method::SpiceTrap] {
        let mut sim = make(method, 3, 1)?;
        let h = 2_f64.powi(-38);
        sim.config.max_step = h;
        for i in 1..=4 {
            let before = counts(&sim.circuit);
            sim.step(5. * h)?;
            assert_eq!(sim.time, f64::from(i) * h);
            let work = counts(&sim.circuit);
            // Gear's startup capacitance evaluation overwrites the CSC
            // until the charge controller has its full history.
            let eligible = i == 4 || (i == 3 && method == Method::SpiceTrap);
            assert_eq!(
                work.entry_probes - before.entry_probes,
                usize::from(eligible),
                "{method:?} {work:?}"
            );
            assert_eq!(work.entries, work.entry_probes);
        }
    }
    let mut sim = make(Method::TrBdf2, 3, 1)?;
    sim.advance(0.1e-9)?;
    let snapshot = sim.snapshot()?;
    let mut disk = Vec::new();
    sim.save_analog(&mut disk)?;
    let mut expected = Vec::new();
    trace(&mut sim, &mut expected)?;
    let mut actual = Vec::with_capacity(expected.len());
    let work = counts(&sim.circuit);
    eprintln!(
        "RC ramp {work:?}, correction solves {}",
        sim.circuit.newton_timing().chord_solves
    );
    assert!(work.entries > 0 && work.accepted > 0);
    assert_eq!(work.stages, work.modifiable);
    assert_eq!(work.stages, 2 * work.entry_probes);
    assert_eq!(work.entry_probes, work.entries);
    assert_eq!(work.failed, 0);
    assert_eq!(sim.stats.rejection_reasons.newton, 0);
    sim.restore(&snapshot)?;
    assert!(sim
        .circuit
        .workspace
        .lock()
        .unwrap()
        .stage_tangent
        .is_none());
    trace(&mut sim, &mut actual)?;
    assert_eq!(actual, expected);
    let mut restarted = make(Method::TrBdf2, 3, 1)?;
    restarted.step(0.1e-9)?;
    assert!(restarted
        .circuit
        .workspace
        .lock()
        .unwrap()
        .stage_tangent
        .is_some());
    restarted.restart_analog(disk.as_slice())?;
    assert!(restarted
        .circuit
        .workspace
        .lock()
        .unwrap()
        .stage_tangent
        .is_none());
    trace(&mut restarted, &mut actual)?;
    assert_eq!(actual, expected);
    for workers in [2, 4, 7, 8, 20] {
        let mut sim = make(Method::TrBdf2, 3, workers)?;
        sim.advance(0.1e-9)?;
        trace(&mut sim, &mut actual)?;
        assert_eq!(actual, expected);
    }
    let combined = |workers, bits: &mut Vec<u64>| -> Result<()> {
        let mut sim = make(Method::TrBdf2, 4, workers)?;
        sim.config.step_ladder = true;
        trace(&mut sim, bits)?;
        assert!(counts(&sim.circuit).accepted > 0);
        Ok(())
    };
    combined(1, &mut expected)?;
    combined(20, &mut actual)?;
    assert_eq!(actual, expected);
    Ok(())
}

#[test]
fn validates_depth_and_hashes_config_before_first_step() -> Result<()> {
    let make = |chord_depth| {
        Simulator::new(
            crate::parse_netlist("V1 in 0 1")?,
            Config {
                chord_depth,
                ..Default::default()
            },
            vec![],
            true,
        )
    };
    for bad in [0, 5, u8::MAX] {
        assert!(make(bad)
            .err()
            .unwrap()
            .to_string()
            .contains("invalid chord depth"));
    }
    assert_eq!(Config::default().chord_depth, 1);
    let mut sim = make(1)?;
    let default = sim.checkpoint(&[])?;
    for depth in 2..=4 {
        sim.config.chord_depth = depth;
        let cp = sim.checkpoint(&[])?;
        let base = make(1)?.test_params_with_policy(Some(&sim))?;
        assert_ne!(base, default.static_params_hash());
        let tagged = |tag, value| {
            let mut hash = crate::fingerprint::Digest(base);
            hash.words(&[u64::from_le_bytes(tag), value]);
            hash.0
        };
        assert_eq!(cp.static_params_hash(), tagged(*b"CHORDDEP", depth.into()));
        assert_ne!(cp.static_params_hash(), default.static_params_hash());
        for (tag, value) in [(*b"STEPGRID", 8), (*b"TRALCERT", 1), (*b"CONDENSE", 1)] {
            assert_ne!(cp.static_params_hash(), tagged(tag, value));
        }
        assert!(sim.resume(&default).is_err());
        assert!(make(1)?.resume(&cp).is_err());
        make(depth)?.resume(&cp)?;
    }
    let depth = sim.checkpoint(&[])?;
    sim.config.step_ladder = true;
    sim.config.condense = true;
    let mut all = crate::fingerprint::Digest(make(1)?.test_params_with_policy(Some(&sim))?);
    for (tag, value) in [(*b"STEPGRID", 8), (*b"CHORDDEP", 4), (*b"CONDENSE", 1)] {
        all.words(&[u64::from_le_bytes(tag), value]);
    }
    assert_eq!(sim.checkpoint(&[])?.static_params_hash(), all.0);
    assert!(sim.resume(&depth).is_err());
    Ok(())
}

#[test]
fn tral_chord_requires_frozen_anchors_and_preserves_negative_zero() -> Result<()> {
    let c = resistor()?.0.build()?;
    for workers in [1, 20] {
        for depth in [1, 2] {
            let mut c = c.worker_clone()?;
            c.chord_depth = depth;
            c.configure_tral(Some(TralConfig::default()));
            c.set_osdi_workers(workers);
            c.begin_tral(None, 0., false);
            c.charges_at(0., &[-0.])?;
            let anchor = c.finish_tral().unwrap();
            for sync in [true, false] {
                c.begin_tral(Some(&anchor), 1., sync);
                c.stage(0.5, &[-0.], 1., &[0.], &Backend::Sparse)?;
                c.arm_stage_tangent();
                let before = c.newton_timing().osdi_newton_evals;
                let (end, _) = c.stage(1., &[-0.], 1., &[0.], &Backend::Sparse)?;
                let reused = depth > 1 && !sync;
                assert_eq!(counts(&c).accepted, usize::from(reused));
                assert_eq!(
                    c.newton_timing().osdi_newton_evals - before,
                    u64::from(!reused)
                );
                if reused {
                    assert_eq!(end[0].to_bits(), (-0_f64).to_bits());
                }
                c.finish_tral();
            }
        }
    }
    Ok(())
}

#[test]
fn tral_chord_refreshes_on_predictor_or_endpoint_wake() -> Result<()> {
    let radius = 2f64.powi(-23);
    for guess in [0., 2. * radius] {
        let mut c = resistor()?.0.build()?;
        c.chord_depth = 4;
        c.configure_tral(Some(TralConfig {
            rho_v: radius,
            ..Default::default()
        }));
        c.begin_tral(None, 0., false);
        c.charges_at(0., &[0.])?;
        let anchor = c.finish_tral().unwrap();
        c.begin_tral(Some(&anchor), 1., false);
        c.stage(0.5, &[0.], 1., &[0.], &Backend::Sparse)?;
        c.arm_stage_tangent();
        let before = c.newton_timing().osdi_newton_evals;
        let (end, _) = c.stage(1., &[guess], 1., &[0.001 * 2. * radius], &Backend::Sparse)?;
        let work = counts(&c);
        assert_eq!(work.entry_probes, 1);
        assert_eq!(work.entries, usize::from(guess == 0.));
        assert_eq!(work.accepted, 0);
        assert!(c.newton_timing().osdi_newton_evals > before);
        assert!(c.workspace.lock().unwrap().stage_tangent.is_none());
        assert_eq!(c.tral_stats().wake_events, 1);
        assert_eq!(end[0].to_bits(), (2. * radius).to_bits());
        let refreshed = c.finish_tral().unwrap();
        assert_eq!(refreshed.anchors[0].as_ref().unwrap().step, refreshed.step);
    }
    Ok(())
}

#[test]
fn tral_chord_skips_partially_active_networks_even_without_active_columns() -> Result<()> {
    for grounded in [false, true] {
        let (mut b, out) = resistor()?;
        let pin = if grounded { GROUND } else { out };
        b.add_osdi_instance("resistor", &[], &[], &[], &[pin, GROUND], 25.)?;
        let mut c = b.build()?;
        c.chord_depth = 4;
        c.configure_tral(Some(TralConfig::default()));
        c.begin_tral(None, 0., false);
        c.charges_at(0., &[0.])?;
        let mut image = c.finish_tral().unwrap();
        Arc::make_mut(&mut image.anchors)[1] = None;
        c.begin_tral(Some(&image), 1., false);
        c.stage(0.5, &[0.], 1., &[0.], &Backend::Sparse)?;
        c.arm_stage_tangent();
        c.stage(1., &[0.], 1., &[0.], &Backend::Sparse)?;
        assert!(c.tral_stats().latent_hits > 0);
        assert_eq!(counts(&c).entry_probes, 0);
    }
    Ok(())
}

#[test]
fn certified_tral_chord_retries_a_large_update_with_a_fresh_tangent() -> Result<()> {
    let mut c = resistor()?.0.build()?;
    c.chord_depth = 4;
    c.configure_tral(Some(TralConfig {
        certify: true,
        ..Default::default()
    }));
    c.begin_tral(None, 0., false);
    c.charges_at(0., &[0.])?;
    let image = c.finish_tral().unwrap();
    c.begin_tral(Some(&image), 1., false);
    c.stage(0.5, &[0.], 1., &[0.], &Backend::Sparse)?;
    c.arm_stage_tangent();
    // Inside rho_v but too large to certify immediately.
    let v = 2f64.powi(-12);
    let before = c.newton_timing().osdi_newton_evals;
    let (end, _) = c.stage(1., &[0.], 1., &[0.001 * v], &Backend::Sparse)?;
    assert_eq!(end[0].to_bits(), v.to_bits());
    assert_eq!(counts(&c).entries, 1);
    assert_eq!(counts(&c).accepted, 0);
    assert!(c.newton_timing().osdi_newton_evals > before);
    assert_eq!(c.tral_stats().wake_events, 0);
    Ok(())
}

#[test]
fn tral_chord_and_ladder_replay_across_scatter_batches() -> Result<()> {
    fn compare(a: &[u64], b: &[u64]) {
        assert_eq!(a.len(), b.len());
        for (i, (left, right)) in a.iter().zip(b).enumerate() {
            assert_eq!(left, right, "trace word {i}");
        }
    }
    let circuit = CircuitBuilder::mock_rc_ramp(20 * 64 + 1, false)?;
    let run = |osdi_workers, certify| -> Result<_> {
        let config = Config {
            backend: Backend::Sparse,
            tral: Some(TralConfig {
                certify,
                ..Default::default()
            }),
            chord_depth: 4,
            step_ladder: true,
            osdi_workers,
            initial_step: 5e-12,
            max_step: 10e-12,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        sim.step(1e-9)?;
        let saved = sim.snapshot()?;
        let trace = |sim: &mut Simulator| -> Result<_> {
            let mut bits = Vec::with_capacity(6 * (4 + 5 * sim.x.len()));
            for _ in 0..6 {
                let s = sim.step(1e-9)?.0;
                bits.extend([
                    s.middle.to_bits(),
                    s.end.to_bits(),
                    sim.stats.rejected,
                    sim.trajectory_hash,
                ]);
                for row in [
                    &s.first[..],
                    &s.stage,
                    &s.last,
                    sim.accepted_charge(),
                    sim.accepted_qdot(),
                ] {
                    bits.extend(row.iter().map(|x| x.to_bits()));
                }
            }
            Ok(bits)
        };
        let expected = trace(&mut sim)?;
        // Work counters include speculative passes and survive snapshot restore.
        let stats = sim.tral_stats();
        assert!(stats.latent_hits > 0);
        assert_eq!(stats.certify_evals > 0, certify);
        assert!(counts(&sim.circuit).accepted > 0);
        sim.restore(&saved)?;
        compare(&trace(&mut sim)?, &expected);
        Ok((expected, stats))
    };
    for certify in [false, true] {
        let (serial, stats) = run(1, certify)?;
        let (parallel, parallel_stats) = run(20, certify)?;
        compare(&serial, &parallel);
        assert_eq!(stats, parallel_stats);
    }
    Ok(())
}

#[test]
fn tral_chord_resumes_after_an_off_ladder_sync_stop() -> Result<()> {
    let h = 2_f64.powi(-38);
    let limit = 16. * h;
    let mut b = CircuitBuilder::with_mock_resistor()?;
    let mut pads = Vec::new();
    for _ in 0..20 * 64 + 1 {
        let pad = b.private_node();
        b.add_osdi_instance("resistor", &[], &[], &[], &[pad, GROUND], 25.)?;
        pads.push(pad);
    }
    // Only the partial final scatter batch has a changing charge.
    let (&tail, idle) = pads.split_last().unwrap();
    b.capacitor(tail, GROUND, 1e-12);
    b.current(GROUND, tail, Source::Pwl(vec![(0., 0.), (limit, 1e-9)]));
    let circuit = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            backend: Backend::Sparse,
            method: Method::TrBdf2,
            tral: Some(TralConfig {
                certify: true,
                ..Default::default()
            }),
            chord_depth: 4,
            step_ladder: true,
            initial_step: 1.0625 * h,
            max_step: 2. * h,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        let mut trace = Vec::with_capacity(4 * (3 + 5 * sim.x.len()));
        for i in 0..4 {
            let stop = if i == 2 { sim.time + 0.75 * h } else { limit };
            let before = counts(&sim.circuit);
            let step = sim.step(stop)?.0;
            let after = counts(&sim.circuit);
            if i == 0 {
                assert_eq!(step.end.to_bits(), h.to_bits());
            }
            if i == 2 {
                assert_eq!(step.end.to_bits(), stop.to_bits());
                assert_eq!(sim.tral_stats().wake_events, pads.len() as u64);
            }
            if i == 0 || i == 2 {
                assert_eq!(sim.active_tral_rows(), pads);
                assert_eq!(after.entry_probes, before.entry_probes);
            } else {
                assert!(sim.active_tral_rows().is_empty());
                assert_eq!(after.accepted, before.accepted + 1);
            }
            assert!(step.last[tail.0] > step.first[tail.0]);
            for &pad in idle {
                assert_eq!(sim.accepted_qdot()[pad.0].to_bits(), (-0_f64).to_bits());
            }
            trace.extend([
                step.middle.to_bits(),
                step.end.to_bits(),
                sim.trajectory_hash,
            ]);
            for row in [
                &step.first[..],
                &step.stage,
                &step.last,
                sim.accepted_charge(),
                sim.accepted_qdot(),
            ] {
                trace.extend(row.iter().map(|v| v.to_bits()));
            }
        }
        assert_eq!(sim.stats.rejected, 0);
        assert!(sim.tral_stats().certify_evals > 0);
        Ok((trace, sim.tral_stats()))
    };
    let (serial, stats) = run(1)?;
    let (parallel, parallel_stats) = run(20)?;
    assert_eq!(stats, parallel_stats);
    assert_eq!(serial.len(), parallel.len());
    for (i, (a, b)) in serial.iter().zip(&parallel).enumerate() {
        assert_eq!(a, b, "trace word {i}");
    }
    Ok(())
}

#[test]
fn ladder_floors_newton_cutback_after_off_grid_stop() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.device(Box::new(Law([out], |v, t| {
        if t > 0.5 {
            (f64::NAN, f64::NAN)
        } else {
            (v, 1.)
        }
    })));
    let c = b.build()?;
    for step_ladder in [false, true] {
        let config = Config {
            adaptive: true,
            initial_step: 2.,
            max_step: 2.,
            step_ladder,
            ..fixed(1)
        };
        let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
        let step = sim.step(1.32)?.0;
        assert_eq!(sim.stats.rejection_reasons.newton, 1);
        let expected: f64 = if step_ladder {
            1.2968395546510096 / 4.
        } else {
            1.32 / 4.
        };
        assert_eq!(step.end.to_bits(), expected.to_bits());
    }
    Ok(())
}

#[test]
fn shamanskii_private_chains_skip_jacobians_and_replay_zero_ulp() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    b.set_newton_tolerances(1e-10, 1e-15, 1e-13)?;
    let pin = b.node("pin");
    // A nonlinear boundary shared by twenty batches of two-row private
    // devices. Nonzero private history exercises both RHS pivot replay and
    // expansion on every chord.
    let count = 20 * 16 + 1;
    for _ in 0..count {
        b.add_osdi_instance("series", &[], &[], &[], &[pin, GROUND], 27.)?;
    }
    b.diode(pin, GROUND, count as f64 * 1e-5, 0.026);
    let circuit = b.build()?;
    let guess = circuit.initial();
    let mut history = vec![1e-10; guess.len()];
    history[pin.0] = count as f64 * 3e-6;
    let run = |workers, depth| -> Result<_> {
        let mut c = circuit.worker_clone()?;
        c.reduced_newton = true;
        c.chord_depth = depth;
        c.set_osdi_workers(workers);
        let (x, report) = c.reduced_stage(1., &guess, 1., &history)?.unwrap();
        let balance = report.balance.unwrap();
        let timing = c.newton_timing();
        assert_eq!(timing.condense_fallbacks, 0);
        assert_eq!(timing.condensed_rows, 2 * count);
        if depth > 0 {
            assert_eq!(counts(&c).deepest, depth);
            assert!(timing.osdi_residual_evals >= u64::from(depth));
            assert!(timing.osdi_newton_evals + u64::from(depth) <= report.iterations as u64);
        }
        let trace = x
            .iter()
            .chain(&balance.flow)
            .chain(&balance.builtin_charge)
            .map(|v| v.to_bits())
            .collect::<Vec<_>>();
        Ok((trace, timing.chord_solves, timing.osdi_newton_evals))
    };
    let reference = run(1, 0)?;
    for depth in [1, 3, 4] {
        let serial = run(1, depth)?;
        assert_eq!(serial, run(20, depth)?);
        for (&a, &b) in serial.0.iter().zip(&reference.0) {
            assert!((f64::from_bits(a) - f64::from_bits(b)).abs() < 1e-12);
        }
    }
    Ok(())
}

#[test]
fn shamanskii_active_charge_and_cooling_writer_replay_zero_ulp() -> Result<()> {
    use crate::disk_io::{Decoder, Encoder};
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    b.set_newton_tolerances(1e-10, 1e-15, 1e-13)?;
    let [a, idle, mid] = ["a", "idle", "mid"].map(|name| b.node(name));
    for pin in [a, idle] {
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        b.resistor(pin, GROUND, 1.);
    }
    b.resistor(mid, GROUND, 1.);
    let circuit = b.build()?;
    let run = |workers, cooling, current| -> Result<_> {
        let mut c = circuit.worker_clone()?;
        c.reduced_newton = true;
        c.chord_depth = 3;
        c.set_osdi_workers(workers);
        let zero = c.initial();
        if cooling {
            c.configure_tral(Some(TralConfig::default()));
            c.begin_tral(None, 0., false);
            c.charges_at(0., &zero)?;
            let mut image = c.finish_tral().unwrap();
            image.cooldown_until = Some([image.step + 8, 0].into());
            let mut disk = Encoder(Vec::new());
            image.encode(&mut disk);
            let mut r = Decoder(&disk.0);
            let decoded: TralImage = c.decode_tral(&mut r)?;
            assert!(r.0.is_empty());
            assert_eq!(decoded.cooldown_until, image.cooldown_until);
            let restored = TralImage::unpack(&c, &decoded.pack())?;
            assert_eq!(restored.cooldown_until, image.cooldown_until);
            c.begin_tral(Some(&restored), 1., false);
        }
        // k Q = v^2. At 0.05 the residual contracts rapidly, while
        // at 0.5 the first probe must decline and refresh the tangent.
        let (x, report) = c
            .reduced_stage(1., &zero, 2f64.powi(20), &[current, 0., 0.])?
            .unwrap();
        let v = x[a.0];
        assert!(((1. + 2f64.powi(-26)) * v + v * v - current).abs() < 1e-12);
        assert!(report.balance.is_some());
        if cooling {
            let stats = c.tral_arena_stats();
            assert!(stats[0].active_evals > 1 && stats[1].latent_hits > 0);
            assert_eq!(c.tral_stats().wake_events, 0);
        }
        let timing = c.newton_timing();
        assert_eq!(timing.condense_fallbacks, 0);
        assert_eq!(counts(&c).deepest, 3);
        if current == 0.5 {
            assert!(timing.osdi_residual_evals > timing.chord_solves + 1);
        }
        Ok((v.to_bits(), timing.chord_solves, timing.osdi_newton_evals))
    };
    for current in [0.05, 0.5] {
        let exact = run(1, false, current)?;
        assert_eq!(exact, run(20, false, current)?);
        assert_eq!(exact, run(1, true, current)?);
        assert_eq!(exact, run(20, true, current)?);
    }
    Ok(())
}
