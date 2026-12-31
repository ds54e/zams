use zams_solve::*;

// K cards reach the solver as a mutual flux law on the winding currents.
struct Mutual([Node; 2], f64);

impl DeviceEval for Mutual {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        false
    }
    fn has_nonlinear_charge(&self) -> bool {
        true
    }
    fn charge_conserving_terminals(&self) -> bool {
        false
    }
    fn charge_entry(&self, r: usize, c: usize) -> bool {
        r != c
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        s.q.copy_from_slice(&[-self.1 * p.x[1], -self.1 * p.x[0]]);
        s.jq[1] = -self.1;
        s.jq[2] = -self.1;
        EvalFlags::default()
    }
}

fn couple(b: &mut CircuitBuilder, a: Node, c: Node, l: f64, k: f64) {
    b.record_sens_mutual("k1", (a, c), (l, 4. * l), k);
    b.device(Box::new(Mutual([a, c], k * l.sqrt() * (4. * l).sqrt())));
}

#[test]
fn tight_and_loose_transformers_preserve_flux_bits() -> Result<()> {
    let tight = f64::from_bits(1f64.to_bits() - 1);
    for k in [1., tight, 0.125, -0.125, -tight, -1.] {
        let mut b = CircuitBuilder::new();
        let [p, s] = ["p", "s"].map(|name| b.node(name));
        let ip = b.inductor(p, GROUND, 1.);
        let is = b.inductor(s, GROUND, 4.);
        couple(&mut b, ip, is, 1., k);
        let circuit = b.build()?;
        let mut x = circuit.initial();
        x[ip.0] = 1.;
        x[is.0] = -0.5;
        let q = circuit.charges(&x)?;
        let (_, jac) = circuit.transient_jacobians(0., &x)?;
        // M = 2k. Opposing currents expose even one bit of lost leakage flux.
        assert_eq!(q[ip.0].to_bits(), (k - 1.).to_bits());
        assert_eq!(q[is.0].to_bits(), (2. - 2. * k).to_bits());
        assert_eq!(jac.get(ip.0, is.0).to_bits(), (-2. * k).to_bits());
        assert_eq!(jac.get(is.0, ip.0).to_bits(), (-2. * k).to_bits());
    }
    Ok(())
}

#[test]
fn perfect_transformer_jump_with_both_windings_shunted_by_capacitors() -> Result<()> {
    let run = |workers, l, k| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [p, s] = ["p", "s"].map(|name| b.node(name));
        b.current(GROUND, p, Source::Dc(1.));
        let ip = b.inductor(p, GROUND, l);
        let is = b.inductor(s, GROUND, 4. * l);
        couple(&mut b, ip, is, l, k);
        b.capacitor(p, GROUND, 1.);
        b.capacitor(s, GROUND, 1.);
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let x = c.solve_consistent_ic_at_jump(0., &c.initial(), &linear::Backend::Auto)?;
        // Zero flux fixes ip + 2k*is. KCL and vs' = 2k*vp' fix the split.
        assert_eq!([x[p.0], x[s.0]], [0., 0.]);
        assert!((x[ip.0] - 0.8).abs() < 1e-14, "{x:?}");
        assert!((x[is.0] + k * 0.4).abs() < 1e-14, "{x:?}");
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    for (l, k) in [(1., 1.), (1., -1.), (1e-3, 1.)] {
        assert_eq!(run(1, l, k)?, run(20, l, k)?);
    }
    Ok(())
}

#[test]
fn ideal_transformer_keeps_the_signed_turns_ratio_on_sparse_lu_reuse() -> Result<()> {
    // A binary step reuses one factor while the flux history changes.
    let h = 1. / (1_u64 << 42) as f64;
    let run = |osdi_workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [p, s] = ["p", "s"].map(|name| b.node(name));
        b.current(GROUND, p, Source::Pwl(vec![(0., 0.), (16. * h, 0.02)]));
        let ip = b.inductor(p, GROUND, 1.);
        let is = b.inductor(s, GROUND, 2.);
        b.mutual_inductance("k1", (is, ip), (2., 1.), -1.);
        b.capacitor(p, GROUND, 100e-12);
        b.capacitor(s, GROUND, 50e-12);
        let config = Config {
            method: Method::BackwardEuler,
            backend: linear::Backend::Sparse,
            osdi_workers,
            adaptive: false,
            initial_step: h,
            max_step: h,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], false)?;
        let mut trace = Vec::new();
        for i in 1..=16 {
            sim.step(16. * h)?;
            let vp = sim.voltage(p);
            let vs = sim.voltage(s);
            assert!(vp > 0. && (vs + 2_f64.sqrt() * vp).abs() < 1e-14 * vp);
            assert_eq!(sim.time, i as f64 * h);
            trace.extend(sim.x.iter().map(|x| x.to_bits()));
        }
        assert!(sim.circuit.linear_lu_hits() > 0);
        Ok(trace)
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn perfect_transformer_switch_closure() -> Result<()> {
    let run = |workers, l| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [rail, p, s] = ["rail", "p", "s"].map(|name| b.node(name));
        b.voltage(rail, GROUND, Source::Dc(1.));
        let sw = b.switch(Switch {
            p: rail,
            n: p,
            control: None,
            ron: 1.,
            roff: 1e9,
            threshold: 0.,
            hysteresis: 0.,
            on: false,
        });
        let i1 = b.inductor(p, GROUND, l);
        let i2 = b.inductor(s, GROUND, 4. * l);
        b.resistor(s, GROUND, 200.);
        couple(&mut b, i1, i2, l, 1.);
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                osdi_workers: workers,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.circuit.switch_mut(sw).on = true;
        sim.jump()?;
        // The 1:2 windings reflect 200 ohms as 50 ohms. The initial
        // magnetizing current of 1 nA survives the switch closure.
        let primary = (1. - 1e-9) / 1.02;
        assert!((sim.voltage(p) - primary).abs() < 1e-12, "{:?}", sim.x);
        assert!((sim.voltage(s) - 2. * primary).abs() < 1e-12);
        assert!((sim.voltage(i1) + 2. * sim.voltage(i2) - 1e-9).abs() < 1e-14);
        Ok(sim.x.iter().map(|x| x.to_bits()).collect::<Vec<_>>())
    };
    for l in [1e-3, 1., 1e-6] {
        assert_eq!(run(1, l)?, run(20, l)?);
    }
    Ok(())
}

#[test]
fn zero_coupling_preserves_ramp_current() -> Result<()> {
    let run = |workers, add_k, method| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [rail, p, s] = ["rail", "p", "s"].map(|name| b.node(name));
        let supply = b.voltage(rail, GROUND, Source::Pwl(vec![(0., 0.), (1e-6, 1.)]));
        b.capacitor(rail, GROUND, 1e-9);
        let i1 = b.inductor(p, GROUND, 1.);
        let i2 = b.inductor(s, GROUND, 4.);
        b.resistor(p, GROUND, 100.);
        b.resistor(s, GROUND, 200.);
        if add_k {
            couple(&mut b, i1, i2, 1., 0.);
        }
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                method,
                osdi_workers: workers,
                initial_step: 1e-9,
                max_step: 1e-7,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.advance(1e-6)?;
        // The left limit is -C dV/dt = -1 mA. Dense output on the
        // outgoing step must start at zero, including on Euler restart.
        assert!((sim.voltage(supply) + 1e-3).abs() < 1e-14);
        let (step, _) = sim.step(2e-6)?;
        let current = [0., 0.5, 1.].map(|u| step.node_at(supply, u));
        assert!(current.iter().all(|i| i.abs() < 1e-14), "{current:?}");
        Ok((current.map(f64::to_bits), sim.trajectory_hash))
    };
    for method in [Method::SpiceTrap, Method::Gear2] {
        let reference = run(1, false, method)?;
        let coupled = run(1, true, method)?;
        assert_eq!(reference.0[0], coupled.0[0]);
        assert_eq!(reference, run(20, false, method)?);
        assert_eq!(coupled, run(20, true, method)?);
    }
    Ok(())
}

#[test]
fn sinusoidal_current_starts_secondary_at_mutual_voltage() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [p, s] = ["p", "s"].map(|name| b.node(name));
    b.current(
        GROUND,
        p,
        Source::Analytic(AnalyticWaveform::parse(
            "sin",
            &[0., 0.01, 1e3],
            1e-6,
            1e-3,
        )?),
    );
    let ip = b.inductor(p, GROUND, 0.01);
    let is = b.inductor(s, GROUND, 0.04);
    couple(&mut b, ip, is, 0.01, 0.99);
    let c = b.build()?;
    let omega = std::f64::consts::TAU * 1000.;
    let peak = 0.99 * 0.02 * 0.01 * omega;
    for method in [
        Method::SpiceTrap,
        Method::BackwardEuler,
        Method::TrBdf2,
        Method::Gear2,
    ] {
        let run = |osdi_workers| -> Result<_> {
            let mut sim = Simulator::new(
                c.clone(),
                Config {
                    method,
                    osdi_workers,
                    initial_step: 1e-8,
                    max_step: 1e-6,
                    rtol: 1e-4,
                    atol: 1e-6,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            assert_eq!(sim.voltage(s), 0.);
            let mut step = sim.step(1e-3)?.0;
            let first = step.node_at(s, 0.);
            assert!((first - peak).abs() < 1e-12, "{method:?} {first}");
            // Sample the default method on the FFT grid, including t = 0+.
            if method == Method::SpiceTrap {
                for i in 0..512 {
                    let t = i as f64 * 1e-3 / 512.;
                    while t >= step.end {
                        step = sim.step(1e-3)?.0;
                    }
                    let v = step.node_at(s, (t - step.start) / (step.end - step.start));
                    assert!((v - peak * (omega * t).cos()).abs() < 1e-4, "{i}: {v}");
                }
            }
            sim.advance(1e-3)?;
            assert!((sim.voltage(s) - peak).abs() < 1e-3);
            Ok((first.to_bits(), sim.trajectory_hash))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn issue_1444_trap_resolves_secondary_voltage_after_a_source_corner() -> Result<()> {
    // Two-pole step response of the winding equations, averaged over the
    // 200 ns rise time for the ramp.
    // Sample dense output so the observation times cannot shorten a trial step.
    for (edge, k, samples) in [
        (
            10e-6,
            0.95,
            &[(10.01e-6, 0.8010), (10.02e-6, 0.7309), (10.1e-6, 0.3511)][..],
        ),
        (
            10e-6,
            0.5,
            &[(10.01e-6, 0.3422), (10.02e-6, 0.3975), (10.1e-6, 0.1980)],
        ),
        (10.2e-6, 0.95, &[(10.3e-6, 0.1609)]),
    ] {
        let run = |workers, tight| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let [input, a, z] = ["in", "a", "z"].map(|name| b.node(name));
            b.voltage(
                input,
                GROUND,
                Source::Pwl(vec![(0., 0.), (10e-6, 0.), (edge, 1.)]),
            );
            b.resistor(input, a, 100.);
            let la = b.inductor(a, GROUND, 10e-6);
            let lb = b.inductor(z, GROUND, 10e-6);
            b.mutual_inductance("kx", (la, lb), (10e-6, 10e-6), k);
            b.resistor(z, GROUND, 1e3);
            let mut config =
                parse_spice_str("* transformer\n.tran 2u 100u", None)?.transient_config()?;
            config.osdi_workers = workers;
            if tight {
                config.rtol = 1e-6;
            }
            let tolerance = if tight { 2e-4 } else { 3e-3 };
            let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
            let mut step = sim.step(100e-6)?.0;
            let mut trace = Vec::new();
            for &(time, expected) in samples {
                while step.end < time {
                    step = sim.step(100e-6)?.0;
                }
                let v = step.node_at(z, (time - step.start) / (step.end - step.start));
                assert!((v - expected).abs() < tolerance, "k={k} t={time} v={v}");
                trace.push((v.to_bits(), sim.trajectory_hash));
            }
            Ok(trace)
        };
        for tight in [false, true] {
            let reference = run(1, tight)?;
            for workers in [4, 8] {
                assert_eq!(reference, run(workers, tight)?);
            }
        }
    }
    Ok(())
}

#[test]
fn fast_ramp_from_rest_tracks_both_transformer_modes() -> Result<()> {
    // L/R is 20 ns on each side. In turns-normalized coordinates the
    // sum and difference modes have time constants 37 ns and 3 ns.
    let response = |tau: f64| -tau * (-0.5 / tau).exp_m1();
    let (slow, fast) = (response(37.), response(3.));
    for k in [-0.85_f64, 0.85] {
        let mut b = CircuitBuilder::new();
        let [drive, p, s] = ["drive", "p", "s"].map(|name| b.node(name));
        b.voltage(
            drive,
            GROUND,
            Source::Pwl(vec![(0., 0.), (1e-9, 0.), (2e-9, 1.)]),
        );
        b.resistor(GROUND, s, 200.);
        b.resistor(p, drive, 50.);
        let ls = b.inductor(s, GROUND, 4e-6);
        let lp = b.inductor(p, GROUND, 1e-6);
        b.mutual_inductance("k", (ls, lp), (4e-6, 1e-6), k);
        b.set_newton_tolerances(1e-4, 1e-12, 1e-6)?;
        let config = parse_spice_str("* ramp\n.tran 500p 24n 0 50p", None)?.transient_config()?;
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        loop {
            let step = sim.step(24e-9)?.0;
            if step.end >= 1.5e-9 {
                let u = (1.5e-9 - step.start) / (step.end - step.start);
                assert!((step.node_at(p, u) - (slow + fast) / 2.).abs() < 3e-6);
                assert!((step.node_at(s, u) - k.signum() * (slow - fast)).abs() < 5e-6);
                break;
            }
        }
    }
    Ok(())
}

#[test]
fn issue_1444_slow_ramp_resolves_secondary_flux_from_rest() -> Result<()> {
    // Each L/R is 1 us. The 100 us ramp starts after a quiet interval
    // so the first adaptive step can span the 0.2 us leakage mode.
    let mut b = CircuitBuilder::new();
    let [drive, p, s] = ["drive", "p", "s"].map(|name| b.node(name));
    b.voltage(
        drive,
        GROUND,
        Source::Pwl(vec![(0., 0.), (10e-6, 0.), (110e-6, 1.)]),
    );
    b.resistor(drive, p, 100.);
    b.resistor(s, GROUND, 100.);
    let lp = b.inductor(p, GROUND, 100e-6);
    let ls = b.inductor(s, GROUND, 100e-6);
    b.mutual_inductance("k", (lp, ls), (100e-6, 100e-6), 0.8);
    b.set_newton_tolerances(1e-3, 1e-12, 1e-6)?;
    let circuit = b.build()?;
    let times_us = [
        10.1, 10.2, 10.5, 11., 12., 15., 60., 110., 110.2, 111., 115.,
    ];
    let run = |max_step: f64| -> Result<_> {
        let config = Config {
            method: Method::SpiceTrap,
            rtol: 1e-3,
            atol: 1e-6,
            initial_step: max_step * 0.01,
            max_step,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.clone(), config, vec![], true)?;
        let mut step = sim.step(120e-6)?.0;
        let mut trace = Vec::new();
        // Dense samples leave the adaptive mesh unconstrained.
        for us in times_us {
            let time = us * 1e-6;
            while step.end < time {
                step = sim.step(120e-6)?.0;
            }
            trace.push(step.node_at(s, (time - step.start) / (step.end - step.start)));
        }
        Ok(trace)
    };
    let reference = run(5e-9)?;
    // After 50 us the steady induced voltage is M/R times the 10 kV/s slope.
    let plateau = 8e-3;
    assert!((reference[6] - plateau).abs() < 1e-8);
    for ((us, v), expected) in times_us.into_iter().zip(run(5e-6)?).zip(reference) {
        assert!(
            (v - expected).abs() < 1e-3 * plateau,
            "{us} us: {v} vs {expected}"
        );
    }
    Ok(())
}
