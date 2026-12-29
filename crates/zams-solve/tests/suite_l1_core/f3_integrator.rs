use std::f64::consts::TAU;
use zams_solve::{
    parse_spice_str, CircuitBuilder, Config, Method, Result, Simulator, Switch, GROUND,
};

fn fixed(method: Method, h: f64) -> Config {
    Config {
        method,
        adaptive: false,
        initial_step: h,
        max_step: h,
        ..Config::default()
    }
}

#[test]
fn netlist_gear_uses_nonuniform_charge_history_and_restarts() -> Result<()> {
    let deck = parse_spice_str(
        "Gear RC\n.option method=GEAR\nR1 v 0 1\nC1 v 0 1\n.ic V(v)=1\n.tran 1 2\n.end",
        None,
    )?;
    let cfg = deck.transient_config()?;
    assert_eq!(cfg.method, Method::Gear2);
    let c = unsafe { deck.build_circuit()? }; // Built-in R and C only.
    let v = c.node("v").unwrap();
    let mut s = Simulator::new(c, fixed(cfg.method, 1.), vec![], false)?;
    assert_eq!(s.step(0.2)?.0.method, Method::BackwardEuler);
    let mark = s.snapshot()?;
    let cp = s.checkpoint(&[])?;
    let run = |s: &mut Simulator| -> Result<u64> {
        let (mut older, mut left, mut previous_h) = (1., 1. / 1.2, 0.2);
        for end in [0.3, 0.475, 0.55, 0.67] {
            let h = end - s.time;
            let r = h / previous_h;
            let expected = ((1. + r).powi(2) * left - r * r * older) / (1. + 2. * r + (1. + r) * h);
            let step = s.step(end)?.0;
            assert_eq!(step.method, Method::Gear2);
            assert_eq!(step.end, end);
            assert!((s.voltage(v) - expected).abs() < 2e-14);
            (older, left, previous_h) = (left, expected, h);
        }
        Ok(s.trajectory_hash)
    };
    let hash = run(&mut s)?;
    s.restore(&mark)?;
    assert_eq!(run(&mut s)?, hash);
    let mut worker = s.worker_clone(&cp)?;
    assert_eq!(run(&mut worker)?, hash);
    s.jump()?;
    assert_eq!(s.step(0.73)?.0.method, Method::BackwardEuler);
    Ok(())
}

#[test]
fn coupled_rc_rejects_the_first_trap_undershoot_after_restart() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("cap");
    let reference = b.node("reference");
    b.voltage(reference, GROUND, zams_solve::Source::Dc(0.));
    b.capacitor(n, reference, 1.);
    b.resistor(n, GROUND, 1.);
    b.ic(n, 1.);
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            adaptive: true,
            ..fixed(Method::SpiceTrap, 3.)
        },
        vec![],
        false,
    )?;
    sim.jump()?;
    // Prescribe the coarse Euler step that sets up the undershoot. Allow
    // refinement again for the Trap step whose ringing we want to detect.
    let min_step = sim.config.min_step;
    sim.config.min_step = sim.config.max_step;
    let restart = sim.step(3.)?.0;
    sim.config.min_step = min_step;
    assert_eq!(restart.method, Method::BackwardEuler);
    assert!((sim.voltage(n) - 0.25).abs() < 1e-10);
    // On this mesh Trap multiplies the voltage by -1/5, while two
    // half steps both decay towards zero. The first undershoot is spurious.
    sim.step(6.)?;
    assert!(sim.stats.rejection_reasons.ringing > 0);
    assert!((0. ..0.25).contains(&sim.voltage(n)));
    Ok(())
}

#[test]
fn coupled_capacitor_accepts_a_driven_current_reversal_after_restart() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("cap");
    let reference = b.node("reference");
    b.voltage(reference, GROUND, zams_solve::Source::Dc(0.));
    b.capacitor(n, reference, 1.);
    b.current(
        GROUND,
        n,
        zams_solve::Source::Pwl(vec![(0., 2.5), (3., -2.)]),
    );
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            adaptive: true,
            // The second step must span [1, 2] to straddle the reversal.
            min_step: 1.,
            ..fixed(Method::SpiceTrap, 1.)
        },
        vec![],
        false,
    )?;
    assert_eq!(sim.step(1.)?.0.method, Method::BackwardEuler);
    let before = sim.voltage(n);
    // The imposed current falls from 1 to -0.5. Trap and its two half
    // steps integrate the same 0.25 C through the physical turning point.
    let step = sim.step(2.)?.0;
    assert_eq!(step.method, Method::SpiceTrap);
    assert_eq!(step.end, 2.);
    assert!((sim.voltage(n) - before - 0.25).abs() < 1e-10);
    assert_eq!(sim.stats.rejection_reasons.ringing, 0);
    Ok(())
}

#[test]
fn switched_rc_publishes_no_sawtooth() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("cap");
    b.capacitor(n, GROUND, 1e-12);
    b.ic(n, 1.);
    let switch = b.switch(Switch {
        p: n,
        n: GROUND,
        control: None,
        ron: 1.,
        roff: 1e12,
        threshold: 0.,
        hysteresis: 0.,
        on: false,
    });
    let mut s = Simulator::new(
        b.build()?,
        Config {
            atol: 1e-14,
            ..fixed(Method::SpiceTrap, 1e-9)
        },
        vec![],
        false,
    )?;
    s.advance(2e-9)?;
    s.circuit.switch_mut(switch).on = true;
    s.jump()?;
    let mut gear = 0;
    let mut trap_after_gear = false;

    while s.time < 16e-9 {
        let step = s.step(16e-9)?.0;
        gear += usize::from(step.method == Method::Gear2);
        trap_after_gear |= gear > 0 && step.method == Method::SpiceTrap;
        // A quadratic is monotone on the entire interval iff its endpoint
        // derivatives have the same sign; this also checks between mesh points.
        let left = step.node_at(n, 0.);
        let mid = step.node_at(n, 0.5);
        let right = step.node_at(n, 1.);
        let slopes = [4. * mid - 3. * left - right, 3. * right + left - 4. * mid];
        assert!(
            right >= -1e-12 && slopes.iter().all(|&d| d <= 1e-12),
            "nonmonotone capacitor discharge: {step:?}"
        );
    }
    assert!(gear > 0 && trap_after_gear);
    assert!(s.voltage(n).abs() < 1e-12);
    Ok(())
}

#[test]
fn high_q_rlc_tracks_the_analytic_envelope_and_phase_for_1000_cycles() -> Result<()> {
    const Q: f64 = 10_000.;
    let (l, c) = (1e-9_f64, 1e-9_f64);
    let omega = (l * c).sqrt().recip();
    let alpha = omega / (2. * Q);
    let wd = (omega * omega - alpha * alpha).sqrt();
    let period = TAU / wd;
    let mut b = CircuitBuilder::new();
    let v = b.node("tank");
    let i = b.inductor(v, GROUND, l);
    b.capacitor(v, GROUND, c);
    b.resistor(v, GROUND, Q * (l / c).sqrt());
    b.ic(v, 1.);
    let mut s = Simulator::new(
        b.build()?,
        Config {
            method: Method::SpiceTrap,
            rtol: 1e-9,
            initial_step: period / 1024.,
            max_step: period / 64.,
            ..Default::default()
        },
        vec![],
        false,
    )?;
    let (mut max_amp, mut max_phase) = (0.0_f64, 0.0_f64);
    let mut turns = 0;
    let mut prev_sin = 0.;
    let end = 1000. * period;
    while s.time < end {
        s.step(end)?;
        let cos = s.voltage(v) + alpha * l * s.voltage(i);
        let sin = wd * l * s.voltage(i);
        if prev_sin >= 0. && sin < 0. {
            turns += 1;
        }
        prev_sin = sin;
        let phase = sin.atan2(cos) / TAU + turns as f64;
        max_phase = max_phase.max((phase - s.time / period).abs());
        max_amp = max_amp.max((cos.hypot(sin) * (alpha * s.time).exp() - 1.).abs());
    }
    eprintln!("1000-cycle maximum relative amplitude error {max_amp:.8e}, phase error {max_phase:.8e} cycles");
    assert!(max_amp <= 0.002 && max_phase <= 0.01);
    assert_eq!(s.stats.damping_steps, 0);
    Ok(())
}

#[test]
fn adaptive_gear_retries_preserve_nonlinear_charge_and_land_on_corners() -> Result<()> {
    use zams_solve::{NonlinearCapacitor, Source};
    let mut b = CircuitBuilder::new();
    let v = b.node("v");
    b.nonlinear_capacitor(NonlinearCapacitor::new(v, GROUND, 1., 2.));
    b.resistor(v, GROUND, 1.);
    b.current(
        GROUND,
        v,
        Source::Pwl(vec![(0., 0.), (0.31, 0.), (0.6, 1.)]),
    );
    b.ic(v, 0.8);
    let mut s = Simulator::new(
        b.build()?,
        Config {
            adaptive: true,
            rtol: 1e-5,
            ..fixed(Method::Gear2, 0.2)
        },
        vec![],
        false,
    )?;
    let mut previous = None;
    let mut restarted_at_corner = false;
    while s.time < 0.6 {
        let t = s.time;
        let left = s.accepted_charge()[v.0];
        let step = s.step(0.6)?.0;
        let h = s.time - t;
        let delta = s.accepted_charge()[v.0] - left;
        let derivative = if let Some((older_h, older_q)) = previous.filter(|_| t != 0.31) {
            assert_eq!(step.method, Method::Gear2);
            let r = h / older_h;
            ((1. + 2. * r) * delta - r * r * (left - older_q)) / ((1. + r) * h)
        } else {
            assert_eq!(step.method, Method::BackwardEuler);
            restarted_at_corner |= t == 0.31;
            delta / h
        };
        assert!((derivative - s.accepted_qdot()[v.0]).abs() < 1e-9);
        previous = Some((h, left));
    }
    assert!(restarted_at_corner && s.stats.lte_rejected > 0);
    Ok(())
}

#[test]
fn fixed_steps_snap_only_roundoff_sized_endpoint_gaps() -> Result<()> {
    let h = 1e-9;
    for (gap, max_step, expected) in [
        (1e-13, 2. * h, h * (1. + 1e-13)),
        (1e-13, h, 0.5 * h),
        (1e-9, h, h),
        (1e-9, 2. * h, h),
    ] {
        let c = zams_solve::parse_netlist("V1 in 0 1\nR1 in 0 1k")?;
        let config = Config {
            max_step,
            ..fixed(Method::BackwardEuler, h)
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        let limit = h * (1. + gap);
        let (step, _) = sim.step(limit)?;
        assert!(step.end - step.start <= max_step);
        assert_eq!(step.end, expected);
    }
    Ok(())
}

#[test]
fn spice_trap_bounds_first_step_on_zero_delay_ramp() -> Result<()> {
    let run = |workers| -> Result<_> {
        let c = zams_solve::parse_netlist("V1 in 0 PWL(0 0 3p 1)\nR1 in out 1k\nC1 out 0 1f")?;
        let out = c.node("out").unwrap();
        let mut sim = Simulator::new(
            c,
            Config {
                method: Method::SpiceTrap,
                initial_step: 1e-12,
                osdi_workers: workers,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let ramp = 3e-12;
        let first = sim.step(ramp)?.0;
        assert_eq!(first.method, Method::BackwardEuler);
        assert_eq!(first.end, ramp * 0.01);
        let first_v = sim.voltage(out);
        // For a unit ramp, Vout = (t - tau * (1 - exp(-t/tau))) / ramp.
        let tau = 1e-12;
        let exact = |t: f64| (t + tau * (-t / tau).exp_m1()) / ramp;
        assert!((first_v - exact(first.end)).abs() < 2e-4);
        sim.advance(1e-12)?;
        assert!(
            (sim.voltage(out) - exact(1e-12)).abs() < 1e-3,
            "v={} expected={}",
            sim.voltage(out),
            exact(1e-12)
        );
        Ok((
            first.end.to_bits(),
            first_v.to_bits(),
            sim.voltage(out).to_bits(),
            sim.trajectory_hash,
        ))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn short_source_ramps_bound_restart_charge() -> Result<()> {
    use zams_solve::{PulseWaveform, Source};
    const START: f64 = 10e-9;
    const RISE: f64 = 2e-12;
    const HIGH: f64 = START + RISE;
    const FALL: f64 = START + 5e-12;
    const END: f64 = START + 13e-12;
    const C: f64 = 1e-12;
    let run = |source: Source, method, workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        let v = b.node("cap");
        b.voltage(input, GROUND, source);
        b.resistor(input, v, 1000.);
        b.capacitor(v, GROUND, C);
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                method,
                osdi_workers: workers,
                initial_step: 1e-12,
                max_step: 1e-9,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let mut trace = Vec::new();
        for (time, area) in [(START, 0.), (HIGH, RISE / 2.), (FALL, 4e-12), (END, 8e-12)] {
            sim.advance(time)?;
            let q = sim.accepted_charge()[v.0];
            // The input supplies at most integral(Vin/R). The exact RC
            // convolution is bounded below by the oldest decay factor.
            let bound = area / 1000.;
            assert!(
                q <= bound * 1.0002 && q >= bound * ((START - time) / 1e-9).exp() * 0.9998,
                "{method:?} t={time:e} q={q:e} bound={bound:e}"
            );
            trace.push((sim.trajectory_hash, q.to_bits()));
        }
        Ok(trace)
    };
    for source in [
        Source::Pwl(vec![
            (0., 0.),
            (START, 0.),
            (HIGH, 1.),
            (FALL, 1.),
            (END, 0.),
        ]),
        Source::Pulse(PulseWaveform {
            lo: 0.,
            hi: 1.,
            delay: START,
            rise: RISE,
            fall: 8e-12,
            width: 3e-12,
            period: 20e-9,
        }),
    ] {
        for method in [Method::SpiceTrap, Method::Gear2] {
            assert_eq!(
                run(source.clone(), method, 1)?,
                run(source.clone(), method, 20)?
            );
        }
    }
    Ok(())
}

#[test]
fn issue_2096_rounded_pwl_stop_preserves_both_sides_of_the_wrap() -> Result<()> {
    let c = zams_solve::parse_netlist("V1 p 0 PWL(0 0 1u 0 11u 1) r=1u\nR1 p 0 1k")?;
    let p = c.node("p").unwrap();
    let stop = 51e-6_f64;
    let edge = c.next_break(50e-6).unwrap();
    assert_eq!(edge, stop.next_down());
    // Point evaluation remains right of the discontinuity one ulp later.
    assert!(c.dc(stop, &zams_solve::linear::Backend::Auto)?[p.0].abs() < 1e-14);
    for adaptive in [false, true] {
        let mut sim = Simulator::new(
            c.clone(),
            Config {
                adaptive,
                ..fixed(Method::SpiceTrap, 0.5e-6)
            },
            vec![],
            true,
        )?;
        sim.advance(stop)?;
        assert_eq!(sim.time, stop);
        assert_eq!(sim.voltage(p), 1.);
        let next = sim.step(52e-6)?.0;
        assert!(next.first[p.0].abs() < 1e-14);
        assert!((next.last[p.0] - (next.end - edge) / 10e-6).abs() < 1e-14);
    }
    Ok(())
}

#[test]
fn issue_2096_pwl_wraps_share_a_stop_with_another_reset() -> Result<()> {
    let stop = 51e-6_f64;
    let late = stop.next_down();
    let early = late.next_down();
    for pulse in [false, true] {
        // The second source either resets at the exact stop or wraps one
        // ulp before Va. Check the dense step and the published state.
        let other = if pulse {
            "PULSE(0 2 0 51u 1u 0 51u)".to_owned()
        } else {
            format!("PWL(0 0 {early} 2) r=0")
        };
        let c =
            zams_solve::parse_netlist(&format!("Va a 0 PWL(0 0 1u 0 11u 1) r=1u\nVb b 0 {other}"))?;
        let [a, b] = ["a", "b"].map(|name| c.node(name).unwrap());
        let edge = c.next_break(50e-6).unwrap();
        assert_eq!(edge, if pulse { late } else { early });
        assert_eq!(c.next_break(edge), Some(if pulse { stop } else { late }));
        for adaptive in [false, true] {
            let mut sim = Simulator::new(
                c.clone(),
                Config {
                    adaptive,
                    ..fixed(Method::SpiceTrap, 0.5e-6)
                },
                vec![],
                true,
            )?;
            sim.advance(50.75e-6)?;
            let last = sim.step(stop)?.0;
            assert_eq!(last.end, stop);
            assert_eq!(last.last[a.0], 1.);
            assert_eq!(last.last[b.0], 2.);
            assert_eq!(sim.voltage(a), 1.);
            assert_eq!(sim.voltage(b), if pulse { 0. } else { 2. });
            let next = sim.step(52e-6)?.0;
            assert!(next.first[a.0].abs() < 1e-14);
            assert!(next.first[b.0].abs() < 1e-14);
        }
    }
    Ok(())
}

#[test]
fn issue_2099_pulse_distinguishes_roundoff_from_a_real_gap_or_reset() -> Result<()> {
    for (rise, fall, period) in [(0.49e-9, 0.26e-9, 0.75e-9), (64e-9, 61e-9, 125e-9)] {
        let circuit = |period| {
            zams_solve::parse_netlist(&format!("V1 p 0 PULSE(0 1 0 {rise} {fall} 0 {period})"))
        };
        let c = circuit(period)?;
        assert_eq!(c.next_break(rise), Some(period));
        assert_eq!(c.next_pulse_reset(0.), None);
        assert_eq!(c.min_source_interval(), fall);
        let longer = circuit(period * 1.000001)?;
        assert_eq!(longer.next_break(rise), Some(rise + fall));
        assert_eq!(longer.next_break(rise + fall), Some(period * 1.000001));
        let shorter = circuit(period * 0.999999)?;
        assert_eq!(shorter.next_pulse_reset(0.), Some(period * 0.999999));
    }
    Ok(())
}

#[test]
fn computed_pulse_edge_merges_only_with_a_roundoff_tail() -> Result<()> {
    // 2 us + 8 us rounds one ulp below the decimal stop.
    let deck = parse_spice_str(
        "ramp\nV1 p 0 pulse(0 1 2u 8u 1u 1u 20u)\nC1 p 0 1n\n.tran 1u 10u",
        None,
    )?;
    let stop = deck.tran.unwrap().1;
    let c = unsafe { deck.build_circuit()? };
    let branch = c.branch("v1").unwrap();
    let edge = c.next_break(2e-6).unwrap();
    assert_eq!(edge, stop.next_down());
    let run = |workers| -> Result<_> {
        let mut sim = Simulator::new(
            c.clone(),
            Config {
                osdi_workers: workers,
                ..deck.transient_config()?
            },
            vec![],
            true,
        )?;
        sim.advance(stop)?;
        let current = sim.x[branch.0];
        assert!((current + 1.25e-4).abs() < 1e-15, "{current}");
        assert_eq!(sim.step(11e-6)?.0.method, Method::BackwardEuler);
        Ok((current.to_bits(), sim.trajectory_hash))
    };
    assert_eq!(run(1)?, run(20)?);
    let mut sim = Simulator::new(c, fixed(Method::BackwardEuler, 1e-6), vec![], true)?;
    sim.advance(9.5e-6)?;
    assert_eq!(sim.step(stop + 1e-12)?.0.end, edge);
    Ok(())
}

#[test]
fn inductor_flux_error_uses_abstol_for_branch_current() -> Result<()> {
    let run = |workers, abstol: &str| -> Result<_> {
        let deck = parse_spice_str(&format!(
            "RL ramp\nV1 in 0 PWL(0 0 10n 1m)\nR1 in x 0.1\nL1 x 0 100u\n.options method=be reltol=1e-6 abstol={abstol} vntol=1e-8\n.tran 2n 10n"
        ), None)?;
        let c = unsafe { deck.build_circuit()? };
        let branch = c.branch("l1").unwrap();
        let mut cfg = deck.transient_config()?;
        cfg.osdi_workers = workers;
        let mut sim = Simulator::new(c, cfg, vec![], true)?;
        sim.advance(10e-9)?;
        Ok((
            sim.x[branch.0].to_bits(),
            sim.trajectory_hash,
            sim.stats.accepted,
        ))
    };
    let loose = run(1, "1e-8")?;
    let tight = run(1, "1e-15")?;
    assert_eq!(tight, run(20, "1e-15")?);
    assert!(tight.2 > loose.2);
    // i(t) = (s/R) * (t + tau * expm1(-t/tau)).
    let exact = 1e6 * (1e-8 + 1e-3 * (-1e-5_f64).exp_m1());
    let current = f64::from_bits(tight.0);
    assert!((current - exact).abs() < 0.001 * exact, "{current:e}");
    Ok(())
}

#[test]
fn trap_peak_detector_resolves_conduction_on_a_coarse_mesh() -> Result<()> {
    let deck = parse_spice_str(
        "Peak detector
V1 in 0 SIN(0 6 300k)
D1 in out 1e-14 0.02585
C1 out 0 150p
.options method=trap
.tran 10n 3u 0 500n",
        None,
    )?;
    // y = exp(Vout/Vt) gives y' = a (exp(Vin/Vt) - y).
    // Integrate the exact integrating-factor solution independently.
    let vt = 0.02585;
    let a = 1e-14 / (150e-12 * vt);
    let stop = 3e-6_f64;
    let dt = stop / 4096.;
    let integral = (0..4096)
        .map(|i| {
            let t = (f64::from(i) + 0.5) * dt;
            let input = 6. * (TAU * 300e3 * t).sin();
            (input / vt + a * t).exp()
        })
        .sum::<f64>()
        * dt;
    let exact = vt * ((a * integral).ln_1p() - a * stop);
    let run = |workers| -> Result<_> {
        let mut cfg = deck.transient_config()?;
        cfg.osdi_workers = workers;
        let c = unsafe { deck.build_circuit()? };
        let out = c.node("out").unwrap();
        let mut sim = Simulator::new(c, cfg, vec![], true)?;
        sim.advance(stop)?;
        let held = sim.voltage(out);
        assert!((held - exact).abs() < 1e-4, "{held} vs {exact}");
        Ok((held.to_bits(), sim.trajectory_hash))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}
