use zams_solve::{
    adjoint::{DefectEvaluator, ErrorLedger},
    *,
};

#[path = "../../../zams-osdi/tests/support/bsim4_ecl.rs"]
pub(super) mod bsim4;
#[allow(unused_imports)]
use crate::osdi_dir;

fn simulator(deck: &SpiceDeck, workers: usize) -> Result<Simulator> {
    let mut config = deck.transient_config()?;
    config.osdi_workers = workers;
    configured_simulator(deck, config)
}

fn configured_simulator(deck: &SpiceDeck, config: Config) -> Result<Simulator> {
    Simulator::new(unsafe { deck.build_circuit()? }, config, vec![], true)
}

#[test]
fn bsim4_modified_newton_after_gate_step() -> Result<()> {
    use std::fmt::Write;
    let Some(path) = bsim4::library() else {
        return Ok(());
    };
    let mut src = String::from(
        "gate steps
.model dut bsim4_ecl type=1 vth0=0.55 k1=0.53 k2=-0.0186
Vd d 0 0.8
Vg g 0 PWL(0 1.58 20p 1.592 40p 1.604)
",
    );
    for bank in 0..20 {
        writeln!(src, "R{bank} d d{bank} 10").unwrap();
        for i in 0..64 {
            writeln!(src, "M{bank}_{i} d{bank} g 0 0 dut w=1u l=0.5u").unwrap();
        }
    }
    let mut deck = parse_spice_str(&src, None)?;
    deck.libraries.push(path);
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            backend: linear::Backend::Sparse,
            method: Method::BackwardEuler,
            osdi_workers,
            adaptive: false,
            initial_step: 20e-12,
            max_step: 20e-12,
            ..Default::default()
        };
        let mut sim = configured_simulator(&deck, config)?;
        // Each 12 mV gate step exceeds the chord seed radius. The
        // second full solve should need just the unlimited endpoint
        // sample and a correction estimate with its existing factors.
        let mark = sim.snapshot()?;
        let trace = |sim: &mut Simulator| -> Result<_> {
            let before = sim.circuit.newton_timing();
            let mut bits = vec![];
            for t in [20e-12, 40e-12] {
                sim.step(t)?;
                assert_eq!(sim.time, t);
                bits.push(sim.trajectory_hash);
                for row in [
                    &sim.x[..],
                    sim.accepted_charge(),
                    sim.accepted_qdot(),
                    sim.accepted_osdi_states(0).unwrap(),
                    sim.accepted_osdi_states(1279).unwrap(),
                ] {
                    bits.extend(row.iter().map(|v| v.to_bits()));
                }
            }
            let after = sim.circuit.newton_timing();
            assert_eq!(after.newton_iters_total() - before.newton_iters_total(), 4);
            assert_eq!(after.osdi_newton_evals - before.osdi_newton_evals, 4);
            assert_eq!(after.osdi_residual_evals - before.osdi_residual_evals, 2);
            assert_eq!(after.chord_solves - before.chord_solves, 2);
            Ok(bits)
        };
        let expected = trace(&mut sim)?;
        sim.restore(&mark)?;
        assert_eq!(trace(&mut sim)?, expected);
        Ok(expected)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn bsim4_condensed_chords_with_partial_batch_replay_bitwise() -> Result<()> {
    use std::fmt::Write;
    let Some(path) = bsim4::library() else {
        return Ok(());
    };
    let mut src = String::from(
        "shared supply with one switching bank and a partial final batch
.model dut bsim4_ecl type=1 vth0=0.55 k1=0.53 k2=-0.0186
Vd d 0 0.8
Vbias bias 0 0.2
Vg g 0 PWL(0 0.2 20p 0.2005 40p 0.201 60p 0.2005)
",
    );
    for i in 0..1281 {
        let gate = if i % 64 == 63 || i == 1280 {
            "g"
        } else {
            "bias"
        };
        writeln!(src, "M{i} d {gate} 0 0 dut w=1u l=0.5u").unwrap();
    }
    // Force a Schur solve on the same Newton passes as the limiter probes.
    for i in 0..512 {
        writeln!(src, "R{i} g p{i} 1k\nC{i} p{i} 0 1f").unwrap();
    }
    let mut deck = parse_spice_str(&src, None)?;
    deck.libraries.push(path);
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            backend: linear::Backend::Sparse,
            method: Method::BackwardEuler,
            condense: true,
            osdi_workers,
            adaptive: false,
            initial_step: 20e-12,
            max_step: 20e-12,
            ..Default::default()
        };
        let mut sim = configured_simulator(&deck, config)?;
        let mark = sim.snapshot()?;
        let trace = |sim: &mut Simulator| -> Result<_> {
            let mut bits = Vec::new();
            let before = sim.circuit.newton_timing();
            let initial = sim.circuit.tral_arena_stats();
            for t in [20e-12, 40e-12, 60e-12] {
                sim.advance(t)?;
                bits.push(sim.trajectory_hash);
                bits.extend(
                    sim.x
                        .iter()
                        .chain(sim.accepted_charge())
                        .chain(sim.accepted_qdot())
                        .map(|v| v.to_bits()),
                );
                for i in [0, 63, 64, 1279, 1280] {
                    bits.extend(
                        sim.accepted_osdi_states(i)
                            .unwrap()
                            .iter()
                            .map(|v| v.to_bits()),
                    );
                }
            }
            let after = sim.circuit.newton_timing();
            // A residual-only Newton iteration uses the previous factor.
            // A small update can converge without an extra defect solve.
            let iterations = after.newton_iters_total() - before.newton_iters_total();
            let jacobians = after.osdi_newton_evals - before.osdi_newton_evals;
            assert!(iterations > jacobians, "{before:?} -> {after:?}");
            assert!(after.condensed_rows >= 512);
            assert_eq!(after.condense_fallbacks, before.condense_fallbacks);
            // The switching devices at bit 63 and in the tail need new
            // probes while their fixed-bias neighbors can replay.
            let final_stats = sim.circuit.tral_arena_stats();
            let calls = |i: usize| final_stats[i].active_evals - initial[i].active_evals;
            assert!(calls(0) < calls(63), "{} vs {}", calls(0), calls(63));
            assert_eq!(calls(63), calls(1280));
            Ok(bits)
        };
        let bits = trace(&mut sim)?;
        sim.restore(&mark)?;
        assert_eq!(trace(&mut sim)?, bits);
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn pulse_transition_current() -> Result<()> {
    struct Transition([Node; 2]);
    impl DeviceEval for Transition {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            let q = p.x[1];
            s.f[0] = -0.04 * q * (1. - q);
            s.jf[1] = -0.04 * (1. - 2. * q);
            EvalFlags::default()
        }
    }
    let deck = parse_spice_str(
        "pulse
V1 q 0 PULSE(0 1 10n 100p 100p 2n 20n)
C1 out 0 1n
R1 out 0 100
.tran 1n 13n 0 2n",
        None,
    )?;
    for method in [Method::SpiceTrap, Method::Gear2] {
        let run = |workers| -> Result<_> {
            let mut b = unsafe { deck.circuit_builder()? };
            let q = b.node("q");
            let out = b.node("out");
            b.device(Box::new(Transition([out, q])));
            let mut sim = Simulator::new(
                b.build()?,
                Config {
                    method,
                    osdi_workers: workers,
                    ..deck.transient_config()?
                },
                vec![],
                true,
            )?;
            // Exercise both a roundoff-merged rising corner and the
            // ordinary falling corner on the same trajectory.
            sim.advance(10e-9_f64.next_up())?;
            sim.advance(13e-9)?;
            let v = sim.voltage(out);
            // Integral per edge is 40 mA * 100 ps / 6, with a 100 ns decay.
            assert!((1.24e-3..1.32e-3).contains(&v), "{method:?} {v}");
            Ok(sim.trajectory_hash)
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn floating_capacitor_holds_common_mode() -> Result<()> {
    let deck = parse_spice_str(
        "dividers
V1 v 0 5
R1 v a 1g
R2 a 0 999.12meg
R3 v b 1g
R4 b 0 1g
C1 a b 2.2u
.tran 1n 20n",
        None,
    )?;
    let run = |workers| -> Result<_> {
        let mut sim = simulator(&deck, workers)?;
        let initial = sim.x.clone();
        let [a, b] = ["a", "b"].map(|name| sim.circuit.node(name).unwrap());
        assert!((sim.voltage(a) - 2.4989).abs() < 1e-6);
        while sim.time < 20e-9 {
            sim.step(20e-9)?;
            for n in [a, b] {
                assert!(
                    (sim.voltage(n) - initial[n.0]).abs() < 1e-9,
                    "{} {n:?} {} vs {}",
                    sim.time,
                    sim.voltage(n),
                    initial[n.0]
                );
            }
        }
        Ok(sim.trajectory_hash)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn capacitor_ramp_ledger() -> Result<()> {
    let deck = parse_spice_str("ramp\nV1 p 0 PWL(0 0 1u 1)\nC1 p 0 1n\n.tran 10n 1u", None)?;
    for adaptive in [true, false] {
        let run = |workers| -> Result<_> {
            let start = |scale| {
                let mut cfg = deck.transient_config()?;
                cfg.adaptive = adaptive;
                cfg.osdi_workers = workers;
                cfg.initial_step = if adaptive {
                    cfg.initial_step * scale
                } else {
                    cfg.max_step * scale
                };
                cfg.max_step *= scale;
                Simulator::new(unsafe { deck.build_circuit()? }, cfg, vec![], true)
            };
            let mut sim = start(1.)?;
            let mut replay = start(0.5)?;
            let mut objective = vec![0.; sim.x.len()];
            objective[sim.circuit.branch("v1").unwrap().0] = 1.;
            let report = DefectEvaluator {
                decision_threshold: Some(-500e-6),
                ..Default::default()
            }
            .evaluate(&mut sim, &mut replay, 500e-9, &objective)?;
            let ErrorLedger::Estimated {
                value,
                correction,
                windows,
            } = report
            else {
                panic!("{report:?}")
            };
            assert!(
                (value + 1e-3).abs() < 1e-13 && correction.abs() < 1e-13,
                "{value} +/- {correction}"
            );
            assert!(windows.len() > 2);
            assert!(windows.iter().all(|w| w.correction.abs() < 1e-13));
            Ok((sim.trajectory_hash, correction.to_bits()))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn reverse_recovery_does_not_publish_alternating_peaks() -> Result<()> {
    let deck = parse_spice_str(
        "clipper
V1 in 0 PULSE(1 -1 1u 10n 10n 5u 10u)
D1 in out dmod
R1 out 0 1k
.model dmod D(is=1.7p tt=2u)
.tran 10n 5u",
        None,
    )?;
    let run = |workers| -> Result<_> {
        let mut sim = simulator(&deck, workers)?;
        let n = sim.circuit.node("out").unwrap();
        let mut peak = f64::NEG_INFINITY;
        let mut trough = 0_f64;
        while sim.time < 5e-6 {
            let s = sim.step(5e-6)?.0;
            // Include the interior extremum used by dense MAX measurements.
            let q = Quadratic::through(s.first[n.0], s.stage[n.0], s.last[n.0], s.middle);
            let vertex = -q.b / (2. * q.a);
            for u in [s.middle, 1., vertex] {
                if !(0. ..=1.).contains(&u) {
                    continue;
                }
                let v = s.node_at(n, u);
                peak = peak.max(v);
                trough = trough.min(v);
                if s.time_at(u) > 1.01e-6 {
                    assert!(v < 1e-5, "spurious peak at {} was {v}", s.time_at(u));
                }
                if s.time_at(u) > 2e-6 {
                    assert!(
                        v.abs() < 1e-5,
                        "reverse leakage at {} was {v}",
                        s.time_at(u)
                    );
                }
            }
        }
        // Forward DC drop from the diode equation, followed by a real
        // negative excursion while the stored diffusion charge drains.
        assert!((peak - 0.496).abs() < 1e-3, "peak={peak}");
        assert!(trough < -1.4);
        Ok((sim.trajectory_hash, peak.to_bits()))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn tank_lte_uses_individual_capacitor_voltages() -> Result<()> {
    // With fixed rails both axes obey C=2 nF and omega=gm/C=1 Mrad/s.
    // Changing the DC offset of one plate cannot change the phase.
    let run = |rail, workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let x = b.node("x");
        let y = b.node("y");
        let supply = b.node("supply");
        b.voltage(supply, GROUND, Source::Dc(rail));
        b.ic(supply, rail);
        b.ic(x, 0.32);
        for node in [x, y] {
            b.capacitor(node, GROUND, 1e-9);
            b.capacitor(node, supply, 1e-9);
        }
        b.vccs(x, GROUND, y, GROUND, 2e-3);
        b.vccs(GROUND, y, x, GROUND, 2e-3);
        let config = Config {
            method: Method::SpiceTrap,
            initial_step: 1e-10,
            max_step: 1e-6,
            osdi_workers: workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], false)?;
        sim.advance(101.1e-6)?;
        Ok((
            sim.trajectory_hash,
            sim.voltage(x).to_bits(),
            sim.voltage(y).to_bits(),
        ))
    };
    let grounded = run(0., 1)?;
    let biased = run(3.3, 1)?;
    assert_eq!(grounded, run(0., 20)?);
    assert_eq!(biased, run(3.3, 20)?);
    let x = f64::from_bits(biased.1);
    assert!((0.31..=0.321).contains(&x), "{x}");
    assert!((x - f64::from_bits(grounded.1)).abs() < 1e-8);
    assert!((f64::from_bits(biased.2) - f64::from_bits(grounded.2)).abs() < 1e-8);
    Ok(())
}

#[test]
fn floating_kcl_preserves_lattice_ac_pattern() -> Result<()> {
    let deck = parse_spice_str(
        "lattice
.temp 16.85
R1 in a 10
L1 a out 10n
R2 0 b 10
L2 b ret 10n
R3 in ret 250
C3 in ret 4p
R4 0 out 250
C4 0 out 4p",
        None,
    )?;
    let mut b = unsafe { deck.circuit_builder()? };
    let [input, out, ret] = ["in", "out", "ret"].map(|name| b.node(name));
    b.rf_port(input, GROUND, 50., 0.)?;
    b.rf_port(out, ret, 50., 0.)?;
    let c = b.build()?;
    // The schema v1 lattice reference depends on the original sparse
    // ordering. Extra structural zeros in the KCL row change these bits.
    for workers in [1, 20] {
        let p = c.port_sweep_with_workers(&[1e6], workers, &linear::Backend::Auto)?;
        assert_eq!(
            p[0].s[0][0],
            Complex64::new(-5.551115123125783e-17, -1.8399521000200489e-19)
        );
        assert_eq!(
            p[0].s[1][0],
            Complex64::new(0.6666648389641523, -0.001745327338028732)
        );
    }
    Ok(())
}
