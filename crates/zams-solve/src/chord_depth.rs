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
                "invalidate" => w.sparse[0]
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
    let trace = |sim: &mut Simulator| -> Result<_> {
        let mut bits = vec![];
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
        Ok(bits)
    };
    for (method, depth) in [
        (Method::Gear2, 3),
        (Method::SpiceTrap, 3),
        (Method::TrBdf2, 1),
    ] {
        let mut sim = make(method, depth, 1)?;
        trace(&mut sim)?;
        let work = counts(&sim.circuit);
        assert_eq!(work.entry_probes, 0);
        assert_eq!(work.entries, 0);
        if depth == 1 {
            assert!(sim
                .circuit
                .workspace
                .lock()
                .unwrap()
                .stage_tangent
                .is_none());
        }
    }
    let mut sim = make(Method::TrBdf2, 3, 1)?;
    sim.advance(0.1e-9)?;
    let snapshot = sim.snapshot()?;
    let mut disk = Vec::new();
    sim.save_analog(&mut disk)?;
    let expected = trace(&mut sim)?;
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
    assert_eq!(trace(&mut sim)?, expected);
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
    assert_eq!(trace(&mut restarted)?, expected);
    for workers in [2, 7, 20] {
        let mut sim = make(Method::TrBdf2, 3, workers)?;
        sim.advance(0.1e-9)?;
        assert_eq!(trace(&mut sim)?, expected);
    }
    let combined = |workers| -> Result<_> {
        let mut sim = make(Method::TrBdf2, 4, workers)?;
        sim.config.step_ladder = true;
        let bits = trace(&mut sim)?;
        assert!(counts(&sim.circuit).accepted > 0);
        Ok(bits)
    };
    assert_eq!(combined(1)?, combined(20)?);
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
        let tagged = |tag, value| {
            let mut hash = crate::fingerprint::Digest(default.static_params_hash());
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
    let mut all = crate::fingerprint::Digest(default.static_params_hash());
    for (tag, value) in [(*b"STEPGRID", 8), (*b"CHORDDEP", 4), (*b"CONDENSE", 1)] {
        all.words(&[u64::from_le_bytes(tag), value]);
    }
    assert_eq!(sim.checkpoint(&[])?.static_params_hash(), all.0);
    assert!(sim.resume(&depth).is_err());
    Ok(())
}
