use zams_solve::{
    adjoint::{DefectEvaluator, ErrorLedger},
    *,
};

fn simulator(deck: &SpiceDeck, workers: usize) -> Result<Simulator> {
    let mut config = deck.transient_config()?;
    config.osdi_workers = workers;
    Simulator::new(unsafe { deck.build_circuit()? }, config, vec![], true)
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
