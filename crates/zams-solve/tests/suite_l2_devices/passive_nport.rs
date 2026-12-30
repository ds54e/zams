use std::sync::Arc;
use zams_solve::{linear::Backend, passive::PassiveModel, Complex64 as C, *};

// An asymmetric cyclic transfer with one real pole. At n=1 it reduces
// to a dispersive reflection. Frequencies are normalized to the pole.
fn response(n: usize, f: f64) -> Vec<C> {
    let mut s = vec![C::default(); n * n];
    for i in 0..n {
        s[i * n + i].re = -0.12;
        s[i * n + (i + 1) % n] += C::new(0.42 + 0.01 * i as f64, 0.) / C::new(1., f);
    }
    s
}

#[test]
fn positive_frequency_fit_and_loaded_ac_for_every_port_count() -> Result<()> {
    let hz: Vec<_> = (1..=31).map(|i| i as f64 * 0.12).collect();
    let grid = [0., 0.07, 0.44, 1.01, 2.38, 3.7];
    for n in 1..=16 {
        let data: Vec<_> = hz.iter().flat_map(|&f| response(n, f)).collect();
        let model = PassiveModel::fit(n, &hz, &data, 1, Some(&vec![0.; n]))?;
        for &f in &grid {
            for (got, want) in model.scattering(f).into_iter().zip(response(n, f)) {
                assert!((got - want).abs() <= 0.02, "{n} ports at {f} Hz");
            }
        }

        let mut b = CircuitBuilder::new();
        let mut ports = Vec::new();
        let mut incident = Vec::new();
        for i in 0..n {
            let p = b.node(&format!("p{i}"));
            let ret = b.node(&format!("n{i}"));
            let z0 = 25. + 7. * i as f64;
            let a = C::new(0.1 + i as f64 * 0.025, -0.15);
            b.voltage(ret, GROUND, Source::Dc(0.25 * i as f64));
            b.resistor(p, ret, z0);
            // A matched Norton source fixes a independently of the reflection.
            b.named_current(
                &format!("drive{i}"),
                ret,
                p,
                Source::Dc(0.),
                a * (2. / z0.sqrt()),
            )?;
            ports.push((p, ret, z0));
            incident.push(a);
        }
        b.passive_nport(&ports, Arc::new(model))?;
        let circuit = b.build()?;
        circuit.map_ac_frequencies(&grid, None, 1, &Backend::Auto, |pt| {
            let expected = response(n, pt.frequency_hz);
            for (i, &(p, ret, z0)) in ports.iter().enumerate() {
                let reflected = (pt.x[p.0] - pt.x[ret.0]) * z0.sqrt().recip() - incident[i];
                let want = expected[i * n..(i + 1) * n]
                    .iter()
                    .zip(&incident)
                    .fold(C::default(), |sum, (&s, &a)| sum + s * a);
                assert!(
                    (reflected - want).abs() < 1e-3,
                    "{n} ports, row {i}, {reflected:?} vs {want:?}"
                );
            }
        })?;
    }
    Ok(())
}

#[test]
fn flat_scattering_roundoff_does_not_create_a_transient_delay() -> Result<()> {
    let hz = [1e7, 1e9, 2e9, 3e9, 4e9, 5e9];
    let samples = [1e-18, -4e-18, 8e-16, -1e-16, 2e-16, -1e-15].map(|im| C::new(1. / 3., im));
    let flat = PassiveModel::fit(1, &hz, &samples, 0, None)?;
    assert_eq!(flat.delays(), &[0.]);
    assert!((flat.scattering(0.)[0].re - 1. / 3.).abs() < 1e-14);

    // Supplied reference planes are authoritative even below the fit tolerance.
    let given = PassiveModel::fit(1, &hz, &samples, 0, Some(&[1e-26]))?;
    assert_eq!(given.delays(), &[1e-26]);

    // A real, short delay is measurable via the round trip in S11.
    let delay = 1e-16;
    let shifted = hz.map(|f| {
        let (s, c) = (-2. * std::f64::consts::TAU * f * delay).sin_cos();
        C::new(c / 3., s / 3.)
    });
    let fit = PassiveModel::fit(1, &hz, &shifted, 0, None)?;
    assert!((fit.delays()[0] / delay - 1.).abs() < 1e-10);
    Ok(())
}

#[test]
fn explicit_dc_checks_imaginary_scattering_amplitude_by_port_pair() -> Result<()> {
    let hz = [0., 1.];
    let mut data = [C::new(0.1, 0.); 8];
    for sign in [-1., 1.] {
        data[2].im = sign * 0.02;
        let model = PassiveModel::fit(2, &hz, &data, 0, Some(&[0.; 2]))?;
        assert_eq!(model.scattering(0.)[2], C::new(0.1, 0.));
        data[2].im = sign * 0.02001;
        let err = PassiveModel::fit(2, &hz, &data, 0, None)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("DC") && err.contains("imaginary") && err.contains("S(2,1)"),
            "{err}"
        );
    }
    Ok(())
}

#[test]
fn dc_extrapolation_checks_even_and_odd_convergence() -> Result<()> {
    let hz = [0.3, 0.4, 0.5, 0.8, 1.2, 1.7];
    let measured: Vec<_> = hz.iter().flat_map(|&f| response(1, f)).collect();
    let dc = response(1, 0.)[0];
    assert!((measured[0].re - dc.re).abs() > 0.02);
    let fit = PassiveModel::fit(1, &hz, &measured, 1, Some(&[0.]))?;
    assert!((fit.scattering(0.)[0] - dc).abs() < 0.002);

    for bad in [
        hz.map(|f| C::new(0.28 / f, 0.)),
        hz.map(|f| C::new(0.1, 0.15 + 0.01 * f)),
    ] {
        let err = PassiveModel::fit(1, &hz, &bad, 1, Some(&[0.])).unwrap_err();
        assert!(err.to_string().contains("DC sample required"), "{err}");
    }
    Ok(())
}

#[test]
fn common_mode_terminal_currents_below_one_picoamp() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let mut branches = Vec::new();
    let mut ports = Vec::new();
    for i in 0..3 {
        let p = b.node(&format!("p{i}"));
        let n = b.node(&format!("n{i}"));
        let dc = 1.2 - 0.75 * i as f64;
        let ac = C::new(dc, -0.3);
        for (k, node) in [p, n].into_iter().enumerate() {
            branches.push(b.named_voltage(
                &format!("cm{i}_{k}"),
                node,
                GROUND,
                Source::Dc(dc),
                ac,
            )?);
        }
        ports.push((p, n, [25., 50., 93.][i]));
    }
    let direct = response(3, 0.).iter().map(|z| z.re).collect();
    let model = PassiveModel::from_modes(vec![0., 0.1, 0.2], direct, vec![])?;
    b.passive_nport(&ports, Arc::new(model))?;
    let c = b.build()?;
    let dc = c.dc(0., &Backend::Auto)?;
    for branch in &branches {
        assert!(dc[branch.0].abs() <= 1e-12);
    }
    c.map_ac_frequencies(&[0.6, 3.], None, 1, &Backend::Auto, |pt| {
        for branch in &branches {
            assert!(pt.x[branch.0].abs() <= 1e-12);
        }
    })?;
    Ok(())
}

#[test]
fn exact_open_short_and_through_have_regular_loaded_dc_systems() -> Result<()> {
    for (s, want_v) in [(1., 2.), (-1., 0.)] {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let n = b.node("return");
        let bias = b.voltage(n, GROUND, Source::Dc(0.4));
        b.resistor(p, n, 50.);
        b.current(n, p, Source::Dc(2. / 50.));
        let model = PassiveModel::from_modes(vec![0.1], vec![s], vec![])?;
        b.passive_nport(&[(p, n, 50.)], Arc::new(model))?;
        let x = b.build()?.dc(0., &Backend::Auto)?;
        assert!((x[p.0] - x[n.0] - want_v).abs() < 1e-12);
        // The source, termination, and DUT form a differential loop.
        assert!(x[bias.0].abs() <= 1e-12);
    }
    let mut b = CircuitBuilder::new();
    let tx = b.node("tx");
    let rx = b.node("rx");
    let ret = b.node("return");
    b.voltage(ret, GROUND, Source::Dc(-0.25));
    b.resistor(tx, GROUND, 36.);
    b.current(GROUND, tx, Source::Dc(2. / 36.));
    b.resistor(rx, ret, 81.);
    let model = PassiveModel::from_modes(vec![0., 0.1], vec![0., 1., 1., 0.], vec![])?;
    b.passive_nport(&[(tx, GROUND, 36.), (rx, ret, 81.)], Arc::new(model))?;
    let x = b.build()?.dc(0., &Backend::Auto)?;
    assert!((x[tx.0] - 1.).abs() < 1e-12);
    assert!((x[rx.0] - x[ret.0] - 1.5).abs() < 1e-12);
    Ok(())
}

#[test]
fn matched_load_transient_energy_is_in_joules() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    b.voltage(n, GROUND, Source::Dc(0.7));
    b.voltage(p, n, Source::Dc(2.));
    let model = PassiveModel::from_modes(vec![0.], vec![0.], vec![])?;
    let id = b.passive_nport(&[(p, n, 25.)], Arc::new(model))?;
    let cfg = Config {
        initial_step: 1e-9,
        max_step: 1e-9,
        adaptive: false,
        ..Default::default()
    };
    let mut sim = Simulator::new(b.build()?, cfg, vec![], false)?;
    sim.advance(5e-9)?;
    let joules = 5e-9 * 4. / 25.;
    assert!((sim.passive_channel_energy(id) - joules).abs() < joules * 1e-12);
    Ok(())
}

#[test]
fn switched_matched_through_preserves_the_flight_front() -> Result<()> {
    const TD: f64 = 2e-9;
    let run = |model: Option<&PassiveModel>, h: f64, adaptive: bool| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [rail, gate, tx, rx] = ["rail", "gate", "tx", "rx"].map(|s| b.node(s));
        b.voltage(rail, GROUND, Source::Dc(1.));
        b.voltage(gate, GROUND, Source::Pwl(vec![(0., 0.), (1.8e-9, 1.)]));
        b.switch(Switch {
            p: rail,
            n: tx,
            control: Some((gate, GROUND)),
            ron: 50.,
            roff: 1e15,
            threshold: 0.5,
            hysteresis: 0.,
            on: false,
        });
        b.resistor(rx, GROUND, 50.);
        let channel = if let Some(m) = model {
            Some(b.passive_nport(&[(tx, GROUND, 50.), (rx, GROUND, 50.)], Arc::new(m.clone()))?)
        } else {
            b.tline(Tline {
                p1: tx,
                n1: GROUND,
                p2: rx,
                n2: GROUND,
                z0: 50.,
                td: TD,
            })?;
            None
        };
        let cfg = Config {
            initial_step: h,
            max_step: h,
            adaptive,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
        sim.advance(2.8e-9)?;
        let mut disk = vec![];
        sim.save_analog(&mut disk)?;
        let mut arrival = None;
        while sim.time < 3.1e-9 {
            let (s, _) = sim.step(3.1e-9)?;
            if sim.voltage(rx) > 0.25 && arrival.is_none() {
                arrival = Some(sim.time);
                assert!(s.last[rx.0].abs() < 1e-12);
            }
            if let Some(id) = channel {
                let e = sim.passive_channel_energy(id);
                assert!((-1e-24..=1.01e-11).contains(&e), "{e}");
            }
        }
        let hash = sim.trajectory_hash;
        sim.restart_analog(disk.as_slice())?;
        let peak = sim.peak_soa(rx, GROUND, 3.1e-9)?;
        assert!(peak.time_resolved && peak.value.abs() < 0.52);
        assert_eq!(sim.trajectory_hash, hash);
        Ok((arrival.unwrap(), peak.value))
    };
    let through = PassiveModel::from_modes(vec![0.7e-9, 1.3e-9], vec![0., 1., 1., 0.], vec![])?;
    let mut models = vec![through];
    for count in [10, 200] {
        let hz: Vec<_> = (0..=count).map(|i| i as f64 * 1e9 / count as f64).collect();
        let data: Vec<_> = hz.iter().flat_map(|&f| models[0].scattering(f)).collect();
        let fit = PassiveModel::fit(2, &hz, &data, 0, None)?;
        assert_eq!(fit.pole_count(), 0);
        assert!((fit.delays().iter().sum::<f64>() - TD).abs() < 1e-21);
        assert_eq!(fit.scattering(0.), models[0].scattering(0.));
        models.push(fit);
    }
    for (h, adaptive) in [(10e-12, false), (0.5e-12, false), (37e-12, true)] {
        let reference = run(None, h, adaptive)?;
        assert!((reference.0 - 2.9e-9).abs() < 1e-21);
        assert!((reference.1 - 0.5).abs() < 1e-12);
        for m in &models {
            let (arrival, peak) = run(Some(m), h, adaptive)?;
            assert!((arrival - reference.0).abs() < 1e-21);
            assert!((peak - reference.1).abs() < 1e-12);
        }
    }
    Ok(())
}

#[test]
fn delayed_pole_drives_a_capacitive_receiver_without_launch_steps() -> Result<()> {
    check_delayed_pole(&[0., 1., 50., 200.], false)
}

#[test]
fn delayed_pole_drives_clamps_without_junction_charge() -> Result<()> {
    check_delayed_pole(&[0.], true)
}

fn check_delayed_pole(loads_ff: &[f64], clamps: bool) -> Result<()> {
    // Fit the matched channel on the Touchstone importer's training grid.
    let hz: Vec<_> = (0..=1000)
        .filter(|k| k % 5 != 3)
        .map(|k| f64::from(k) * 2e7)
        .collect();
    let data: Vec<_> = hz
        .iter()
        .flat_map(|&f| {
            let w = std::f64::consts::TAU * f;
            let (s, c) = (-w * 310e-12).sin_cos();
            let h = C::new(c, s) / C::new(1., w * 25e-12);
            [C::default(), h, h, C::default()]
        })
        .collect();
    let model = Arc::new(PassiveModel::fit(2, &hz, &data, 1, None)?);
    for &ff in loads_ff {
        let mut b = CircuitBuilder::new();
        let [src, tx, rx] = ["src", "tx", "rx"].map(|name| b.node(name));
        b.voltage(
            src,
            GROUND,
            Source::Pulse(PulseWaveform {
                lo: 0.,
                hi: 2.,
                delay: 500e-12,
                rise: 100e-12,
                fall: 100e-12,
                width: 2e-9,
                period: 5e-9,
            }),
        );
        b.resistor(src, tx, 50.);
        b.resistor(rx, GROUND, 50.);
        if ff > 0. {
            b.capacitor(rx, GROUND, ff * 1e-15);
        }
        b.passive_nport(&[(tx, GROUND, 50.), (rx, GROUND, 50.)], model.clone())?;
        let diode = DiodeModel {
            vt: 300.15 * (1.380649e-23 / 1.602176634e-19),
            rs: 2.,
            ..Default::default()
        };
        if clamps {
            let rail = b.node("vdd");
            b.voltage(rail, GROUND, Source::Dc(0.4));
            b.diode_model(rx, rail, diode)?;
            b.diode_model(GROUND, rx, diode)?;
        }
        let circuit = b.build()?;
        // Unit ramp through the channel pole and (50 || 50) ohms times C,
        // in ps. The falling edge starts 2100 ps after the rising edge.
        let (p, q) = (25., 0.025 * ff);
        let ramp = |t: f64| {
            let lag = |tau: f64| {
                if tau == 0. {
                    0.
                } else {
                    tau * tau * (-t / tau).exp_m1()
                }
            };
            if t <= 0. {
                0.
            } else {
                (t + (lag(p) - lag(q)) / (p - q)) / 100.
            }
        };
        let exact = |ps: f64| {
            let t = ps - 810.;
            let wave = ramp(t) - ramp(t - 100.) - ramp(t - 2100.) + ramp(t - 2200.);
            if !clamps {
                return wave;
            }
            // The matched load sees a 25 ohm Thevenin resistance. Solve
            // the upper clamp's Shockley law including its series drop.
            // Reverse leakage shifts the terminal voltage by less than 1 pV.
            let r = 25. + diode.rs;
            let mut i = 0.;
            for _ in 0..5 {
                let current = diode.isat * ((wave - 0.4 - r * i) / diode.vt).exp();
                i += (current - i) / (1. + r * current / diode.vt);
            }
            wave - 25. * i
        };
        for method in [
            Method::SpiceTrap,
            Method::Gear2,
            Method::BackwardEuler,
            Method::TrBdf2,
        ] {
            let run = |osdi_workers, rtol| -> Result<_> {
                let config = Config {
                    method,
                    rtol,
                    max_step: 20e-12,
                    osdi_workers,
                    ..Default::default()
                };
                let mut sim = Simulator::new(circuit.clone(), config, vec![], true)?;
                let mut peak = 0_f64;
                let mut crossing = 0.;
                let mut ps = 20.;
                while sim.time < 3.3e-9 {
                    let (step, _) = sim.step(3.3e-9)?;
                    let (a, b) = (step.first[rx.0], step.last[rx.0]);
                    if a < 0.5 && b >= 0.5 {
                        crossing = step.time_at((0.5 - a) / (b - a)) * 1e12;
                    }
                    peak = peak.max((b - exact(step.end * 1e12)).abs());
                    while ps * 1e-12 <= step.end {
                        let u = (ps * 1e-12 - step.start) / (step.end - step.start);
                        peak = peak.max((step.node_at(rx, u) - exact(ps)).abs());
                        ps += 20.;
                    }
                }
                let limit = if clamps { 2e-4 } else { 1e-3 };
                assert!(peak < limit, "{method:?} {ff} fF clamps={clamps}: {peak} V");
                if ff == 50. {
                    assert!((crossing - 884.936).abs() < 0.1, "{method:?} {crossing} ps");
                }
                Ok((sim.trajectory_hash, peak.to_bits()))
            };
            for rtol in [1e-4, 1e-6] {
                assert_eq!(run(1, rtol)?, run(4, rtol)?);
            }
        }
    }
    Ok(())
}

#[test]
fn prescribed_current_restarts_the_inductive_port_at_each_corner() -> Result<()> {
    // At Z0=1, a series 10 mOhm + 1 nH has S=1-2/(1.01+s*1e-9).
    let model = PassiveModel::from_modes(
        vec![0.],
        vec![1.],
        vec![passive::Mode {
            pole: C::new(-1.01e9, 0.),
            residue: vec![C::new(-2. / 1.01, 0.)],
        }],
    )?;
    let mut b = CircuitBuilder::new();
    let port = b.node("a");
    b.current(
        port,
        GROUND,
        Source::Pwl(vec![(0., 0.), (1e-9, 0.), (2e-9, 1.), (4e-9, 1.)]),
    );
    let id = b.passive_nport(&[(port, GROUND, 1.)], Arc::new(model))?;
    let c = b.build()?;
    for method in [Method::SpiceTrap, Method::Gear2] {
        let config = Config {
            method,
            initial_step: 50e-12,
            max_step: 50e-12,
            ..Config::default()
        };
        let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
        while sim.time < 4e-9 {
            sim.step(4e-9)?;
            let t = sim.time;
            // The voltage includes -L di/dt only during the ramp.
            let expected = if t > 1e-9 && t <= 2e-9 {
                -1. - 0.01 * (t - 1e-9) / 1e-9
            } else if t > 2e-9 {
                -0.01
            } else {
                0.
            };
            let v = sim.voltage(port);
            assert!((v - expected).abs() < 1e-5, "{method:?} t={t} v={v}");
            assert!(sim.passive_channel_energy(id) >= -1e-20);
        }
    }
    Ok(())
}

#[test]
fn mismatched_resonant_one_port_stays_passive_on_coarse_steps() -> Result<()> {
    // S = d (s² - 2s + 2)/(s² + 2s + 2) has constant magnitude d.
    // With 100 ohms in series, Vport/Vsrc = (1 + S)/(101 - 99 S).
    // Its poles are -0.010050505 and -198.994975, so the fast mode
    // is far outside the resolution of a 125 ms step.
    let model = PassiveModel::from_modes(
        vec![0.],
        vec![0.9999],
        vec![passive::Mode {
            pole: C::new(-1., 1.),
            residue: vec![C::new(-1.9998, -1.9998)],
        }],
    )?;
    let mut b = CircuitBuilder::new();
    let [src, port] = ["src", "port"].map(|name| b.node(name));
    let sin = AnalyticWaveform::parse("sin", &[0., 1., 0.25], 0.125, 4.)?;
    b.voltage(src, GROUND, Source::Analytic(sin));
    b.resistor(src, port, 100.);
    let id = b.passive_nport(&[(port, GROUND, 1.)], Arc::new(model))?;
    let circuit = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            initial_step: 0.125,
            max_step: 0.125,
            adaptive: false,
            osdi_workers,
            ..Config::default()
        };
        let mut sim = Simulator::new(circuit.clone(), config, vec![], true)?;
        let mut trace = Vec::new();
        while sim.time < 4. {
            sim.step(4.)?;
            let v = sim.voltage(port);
            let energy = sim.passive_channel_energy(id);
            assert!(
                v.abs() < 0.02 && energy >= -1e-18,
                "t={} v={v} energy={energy}",
                sim.time
            );
            trace.push((v.to_bits(), energy.to_bits()));
        }
        assert_eq!(trace.len(), 32);
        let v = sim.voltage(port);
        // Inverse Laplace transform for a unit sine at pi/2 rad/s.
        assert!((v - 0.007603789223605438).abs() < 4e-5, "{v}");
        Ok((sim.trajectory_hash, trace))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn fitted_notch_transient_preserves_depth_and_phase() -> Result<()> {
    use std::f64::consts::TAU;
    // Touchstone samples of a series RLC shunt between 50 ohm ports.
    // At resonance its one ohm loss gives S21 = 1/26, loaded Q = 100.
    let hz: Vec<_> = (0..=200).map(|i| f64::from(i) * 1e6).collect();
    let data: Vec<_> = hz
        .iter()
        .flat_map(|&f| {
            let r = if f == 0. {
                C::default()
            } else {
                let u = f / 1e8;
                C::new(-25., 0.) / C::new(26., 2600. * (u - u.recip()))
            };
            let t = C::new(1., 0.) + r;
            [r, t, t, r]
        })
        .collect();
    let model = PassiveModel::fit(2, &hz, &data, 2, None)?;
    let target = C::new(1. / 52., 0.);
    assert!((model.scattering(1e8)[2] * 0.5 - target).abs() < 1e-5);
    let mut b = CircuitBuilder::new();
    b.set_newton_tolerances(1e-8, 1e-16, 1e-10)?;
    let [src, tx, rx] = ["src", "tx", "rx"].map(|n| b.node(n));
    let sin = AnalyticWaveform::parse("sin", &[0., 1., 1e8], 1e-10, 5e-6)?;
    b.voltage(src, GROUND, Source::Analytic(sin));
    b.resistor(src, tx, 50.);
    b.resistor(rx, GROUND, 50.);
    b.passive_nport(&[(tx, GROUND, 50.), (rx, GROUND, 50.)], Arc::new(model))?;
    let c = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let mut sim = Simulator::new(
            c.clone(),
            Config {
                initial_step: 1e-10,
                max_step: 1e-10,
                adaptive: false,
                rtol: 1e-8,
                atol: 1e-10,
                osdi_workers,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        // Settle for fourteen decay times. A restart must preserve the
        // incident-wave history as well as the complex pole states.
        sim.advance(4.49e-6)?;
        if osdi_workers == 20 {
            let mut image = vec![];
            sim.save_analog(&mut image)?;
            sim.restart_analog(image.as_slice())?;
        }
        let mut phasor = C::default();
        for i in 0..100 {
            sim.advance(f64::from(45000 + i) * 1e-10)?;
            let phase = TAU * f64::from(i) / 100.;
            phasor += C::new(phase.sin(), phase.cos()) * (sim.voltage(rx) / 50.);
        }
        assert!((phasor - target).abs() < 2e-5, "{phasor:?}");
        Ok((
            phasor.re.to_bits(),
            phasor.im.to_bits(),
            sim.trajectory_hash,
        ))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

// With purely resistive terminations the only storage is inside the channel.
// Match the deck reader by applying RELTOL to both Newton and step control.
fn check_pulse_refinement(
    stamp: impl Fn(&mut CircuitBuilder, Node, Node) -> Result<()>,
    pulse: [f64; 7],
    print_step: f64,
    times_ns: &[f64],
    reference: Option<&[f64]>,
) -> Result<()> {
    let stop = times_ns.last().unwrap() * 1e-9;
    let pulse = PulseWaveform::from_spice(&pulse, print_step, stop)?;
    let run = |method, rtol, atol, max_step, osdi_workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(rtol, 1e-12, atol)?;
        let [src, a, out] = ["in", "a", "b"].map(|name| b.node(name));
        b.voltage(src, GROUND, Source::Pulse(pulse));
        b.resistor(src, a, 30.);
        b.resistor(out, GROUND, 120.);
        stamp(&mut b, a, out)?;
        let config = Config {
            method,
            rtol,
            atol,
            initial_step: print_step * 0.01,
            max_step,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        let mut trace = Vec::new();
        // Observe the print grid without forcing steps at reflections.
        let mut times = times_ns.iter().map(|ns| ns * 1e-9).peekable();
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            while let Some(t) = times.next_if(|&t| t <= step.end) {
                let u = (t - step.start) / (step.end - step.start);
                trace.push(step.node_at(out, u).to_bits());
            }
        }
        assert_eq!(trace.len(), times_ns.len());
        Ok((sim.stats.accepted, sim.trajectory_hash, trace))
    };
    // Isolate integration error from the distributed line's fit residual.
    // Refine voltage tolerance as well as TMAX to retain weak reflections.
    let expected = match reference {
        Some(v) => v.to_vec(),
        None => run(Method::SpiceTrap, 1e-8, 1e-12, 0.25e-12, 1)?
            .2
            .into_iter()
            .map(f64::from_bits)
            .collect(),
    };
    for method in [Method::SpiceTrap, Method::Gear2] {
        let error = |rtol| -> Result<_> {
            let result = run(method, rtol, 1e-6, print_step, 1)?;
            assert_eq!(result, run(method, rtol, 1e-6, print_step, 4)?);
            let peak = result
                .2
                .iter()
                .zip(&expected)
                .map(|(&bits, b)| (f64::from_bits(bits) - b).abs())
                .fold(0., f64::max);
            Ok((result.0, peak))
        };
        let loose = error(1e-3)?;
        let tight = error(1e-6)?;
        assert!(
            tight.0 > loose.0 && tight.1 < loose.1 / 10. && tight.1 < 5e-6,
            "{method:?} loose {loose:?}, tight {tight:?}"
        );
    }
    Ok(())
}

#[test]
fn multipole_nport_tracks_reltol_on_a_resistive_load() -> Result<()> {
    // Two 5 ohm + 5 nH arms with a 2 pF shunt between them. The odd
    // half-circuit sees a short at the centre, the even one sees 1 pF.
    let hz: Vec<_> = (0..=400)
        .filter(|k| k % 5 != 3)
        .map(|k| f64::from(k) * 5e7)
        .collect();
    let data: Vec<_> = hz
        .iter()
        .flat_map(|&f| {
            let s = C::new(0., std::f64::consts::TAU * f);
            let z = C::new(5., 0.) + s * 5e-9;
            let r = C::new(50., 0.);
            let odd = (z - r) / (z + r);
            let even = (s * (z - r) + C::new(1e12, 0.)) / (s * (z + r) + C::new(1e12, 0.));
            let (a, b) = ((even + odd) * 0.5, (even - odd) * 0.5);
            [a, b, b, a]
        })
        .collect();
    let model = Arc::new(PassiveModel::fit(2, &hz, &data, 3, None)?);
    let pulse = [0., 1., 1e-9, 5e-10, 5e-10, 6e-9, 1e-7];
    // Independent RK4 integration of the loaded ladder at 0.5 ps.
    let times = [1.5, 2., 2.5, 8., 8.5, 9.];
    let reference = [
        0.5824855141,
        0.7418116577,
        0.7498867604,
        0.1675144859,
        0.0081883423,
        0.0001132396,
    ];
    let stamp = |b: &mut CircuitBuilder, a, out| {
        b.passive_nport(&[(a, GROUND, 50.), (out, GROUND, 50.)], model.clone())?;
        Ok(())
    };
    check_pulse_refinement(stamp, pulse, 5e-10, &times, Some(&reference))
}

#[test]
fn skin_loss_line_tracks_reltol_on_a_resistive_load() -> Result<()> {
    let mut line = passive::RlgcLine::single(0.4, 0., 250e-9, 0., 100e-12);
    line.rs = Some(vec![1e-3]);
    let model = line.transient_model(None)?;
    let pulse = [0., 1., 1e-9, 3e-10, 3e-10, 2e-8, 1e-6];
    let times = [3., 4., 7., 8., 11., 12., 24., 27., 28.];
    let stamp = |b: &mut CircuitBuilder, a, out| {
        model.stamp(b, &[(a, GROUND), (out, GROUND)])?;
        Ok(())
    };
    check_pulse_refinement(stamp, pulse, 1e-9, &times, None)
}

#[test]
fn fitted_pole_responds_to_a_cold_start_and_a_pwl_jump() -> Result<()> {
    // A matched Norton source steps the incident wave to 1 without a
    // finite ramp. The reflected wave relaxes to 0.5 with a 1 ns pole.
    let model = PassiveModel::from_modes(
        vec![0.],
        vec![0.],
        vec![passive::Mode {
            pole: C::new(-1e9, 0.),
            residue: vec![C::new(0.5, 0.)],
        }],
    )?
    .with_measured_band(1e9)?;
    let model = Arc::new(model);
    let jump = Source::Pwl(vec![(0., 0.), (1e-9, 0.), (1e-9, 2.)]);
    for (source, dc, stop) in [(Source::Dc(2.), false, 1e-9), (jump, true, 2e-9)] {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-6, 1e-12, 1e-6)?;
        let p = b.node("p");
        b.current(GROUND, p, source);
        b.resistor(p, GROUND, 1.);
        b.passive_nport(&[(p, GROUND, 1.)], model.clone())?;
        let config = Config {
            method: Method::SpiceTrap,
            rtol: 1e-6,
            initial_step: 1e-9,
            max_step: 1e-9,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], dc)?;
        sim.advance(stop)?;
        let v = sim.voltage(p);
        assert!((v - (1.5 - 0.5 * (-1_f64).exp())).abs() < 1e-5, "{dc} {v}");
    }
    Ok(())
}
