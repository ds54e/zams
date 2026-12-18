//! Adaptive transient accuracy on biased, oscillating and switched circuits.
use std::f64::consts::TAU;
use zams_solve::{
    parse_spice_str, AnalyticWaveform, CircuitBuilder, Config, DeviceEval, EvalFlags, EvalPoint,
    LocalStamp, Method, Node, Quadratic, Result, Simulator, Source, Switch, GROUND,
};

// Include every accepted time and MNA state in the comparison, as well
// as the measured quantity (which may use interior dense samples).
fn deterministic<T: std::fmt::Debug + Eq>(run: impl Fn(usize) -> Result<(u64, T)>) -> Result<()> {
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

fn deck_sim(text: &str, workers: usize, dc: bool) -> Result<Simulator> {
    let deck = parse_spice_str(text, None)?;
    let mut cfg = deck.transient_config()?;
    cfg.osdi_workers = workers;
    // The test decks contain only built-in elements.
    Simulator::new(unsafe { deck.build_circuit()? }, cfg, vec![], dc)
}

#[test]
fn coarse_print_step_preserves_initial_tank_energy() -> Result<()> {
    deterministic(|workers| {
        let mut sim = deck_sim(
            "Q=100 parallel tank
L1 a 0 1u
C1 a 0 1n
R1 a 0 3162.277660168379
.ic v(a)=1
.tran 1u 10u 0 20n",
            workers,
            false,
        )?;
        let a = sim.circuit.node("a").unwrap();
        let i = sim.circuit.branch("l1").unwrap();
        let omega = 1e-15_f64.sqrt().recip();
        let alpha = omega / 200.;
        let wd = (omega * omega - alpha * alpha).sqrt();
        let period = TAU / wd;
        sim.step(period)?;
        // These two quadratures are exp(-alpha*t) times cos and sin.
        let cos = sim.voltage(a) + alpha * 1e-6 * sim.voltage(i);
        let sin = wd * 1e-6 * sim.voltage(i);
        let amplitude = cos.hypot(sin) * (alpha * sim.time).exp();
        assert!((amplitude - 1.).abs() < 2e-4, "first step {amplitude}");
        sim.advance(period)?;
        let v = sim.voltage(a);
        assert!((v - (-alpha * period).exp()).abs() < 0.001, "{v}");
        Ok((sim.trajectory_hash, [amplitude.to_bits(), v.to_bits()]))
    })
}

#[test]
fn latch_release_preserves_the_sign_of_a_small_offset() -> Result<()> {
    struct Feedback([Node; 1]);
    impl DeviceEval for Feedback {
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
            let gain = (10. * (p.x[0] - 0.5)).tanh();
            s.f[0] = 1e-4 * (p.x[0] - 0.5 - 0.45 * gain);
            s.jf[0] = 1e-4 * (1. - 4.5 * (1. - gain * gain));
            EvalFlags::default()
        }
    }
    for sign in [1., -1.] {
        deterministic(|osdi_workers| {
            let mut b = CircuitBuilder::new();
            let [q, rail, enable] = ["q", "rail", "enable"].map(|n| b.node(n));
            let initial = 0.5 + sign * 100e-6;
            b.capacitor(q, GROUND, 1e-12);
            b.ic(q, initial);
            b.voltage(rail, GROUND, Source::Dc(initial));
            // Release at 5 ns. The end of the ramp at 10 ns cuts history
            // while the state is still very close to the unstable midpoint.
            b.voltage(enable, GROUND, Source::Pwl(vec![(0., 1.), (10e-9, 0.)]));
            b.switch(Switch {
                p: q,
                n: rail,
                control: Some((enable, GROUND)),
                threshold: 0.5,
                hysteresis: 0.,
                ron: 1.,
                roff: 1e12,
                on: true,
            });
            b.device(Box::new(Feedback([q])));
            let cfg = Config {
                method: Method::SpiceTrap,
                initial_step: 1e-10,
                max_step: 250e-9,
                atol: 1e-6,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(b.build()?, cfg, vec![], false)?;
            while sim.time < 1e-6 {
                sim.step(1e-6)?;
                assert!(
                    sign * (sim.voltage(q) - 0.5) > 0.,
                    "rail reversal at {}",
                    sim.time
                );
            }
            let v = sim.voltage(q);
            assert!((v - (0.5 + sign * 0.45)).abs() < 0.001, "{v}");
            Ok((sim.trajectory_hash, v.to_bits()))
        })?;
    }
    Ok(())
}

#[test]
fn gear_retains_slow_bias_after_a_thousand_cycles() -> Result<()> {
    deterministic(|workers| {
        let mut sim = deck_sim(
            "Two-pole RC
V1 dc 0 1.4024
R1 dc a 1meg
C1 a 0 1n
R2 a b 1k
C2 b 0 1p
I1 0 a SIN(0 1m 1meg)
.options method=gear
.tran 50n 1m 0 100n",
            workers,
            true,
        )?;
        sim.advance(1e-3)?;
        let v = sim.voltage(sim.circuit.node("a").unwrap());
        // Z_a(s) = (s + 1e9) / (C1 * (s + slow) * (s + fast)).
        // Convolve each real pole with the sine at an integer cycle.
        let sum = 1e9_f64 + 1e6 + 1e3;
        let fast = 0.5 * (sum + (sum * sum - 4e12).sqrt());
        let slow = 1e12 / fast;
        let weight = (1e9 - slow) / (fast - slow);
        let w = TAU * 1e6;
        let response = |rate: f64| w * (-rate * 1e-3).exp_m1() / (rate * rate + w * w);
        let exact = 1.4024 + 1e6 * (weight * response(slow) + (1. - weight) * response(fast));
        assert!((v - exact).abs() < 0.001, "{v} vs {exact}");
        Ok((sim.trajectory_hash, v.to_bits()))
    })
}

#[test]
fn locked_charge_pump_pll_resolves_dense_clock_edges() -> Result<()> {
    struct Detector([Node; 3]);
    impl DeviceEval for Detector {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            // Identical reference and VCO limiters. Their difference drives
            // the pump, so the locked solution has zero filter voltage.
            let clock = |phase: f64| (100. * (TAU * phase).sin()).tanh();
            let y = clock(p.x[0]);
            s.f[1] = 1e-5 * (p.x[2] - clock(p.time * 1e6));
            s.jf[5] = 1e-5;
            s.f[2] = p.x[2] - y;
            s.jf[6] = -100. * TAU * (TAU * p.x[0]).cos() * (1. - y * y);
            s.jf[8] = 1.;
            EvalFlags::default()
        }
    }
    deterministic(|osdi_workers| {
        let mut b = CircuitBuilder::new();
        let [phase, ctrl, out] = ["phase", "ctrl", "out"].map(|n| b.node(n));
        b.capacitor(phase, GROUND, 1e-12);
        b.current(GROUND, phase, Source::Dc(1e-6));
        b.vccs(GROUND, phase, ctrl, GROUND, 1e-6);
        b.capacitor(ctrl, GROUND, 1e-9);
        b.resistor(ctrl, GROUND, 1e4);
        b.device(Box::new(Detector([phase, ctrl, out])));
        let cfg = Config {
            method: Method::SpiceTrap,
            initial_step: 1e-10,
            max_step: 20e-9,
            atol: 1e-6,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, cfg, vec![], false)?;
        let mut edges = vec![];
        // Vary the position of each edge within its enclosing step.
        for k in 1..=27 {
            let limit = f64::from(k) * 1.137e-6;
            while sim.time < limit {
                let s = sim.step(limit)?.0;
                if s.first[out.0] < 0. && s.last[out.0] >= 0. {
                    let q =
                        Quadratic::through(s.first[out.0], s.stage[out.0], s.last[out.0], s.middle);
                    edges.push(s.time_at(q.roots()[0]));
                }
            }
        }
        assert_eq!(edges.len(), 30);
        for pair in edges.windows(2) {
            let period = pair[1] - pair[0];
            assert!((period - 1e-6).abs() < 0.1e-9, "{period:e}");
        }
        Ok((
            sim.trajectory_hash,
            edges.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
        ))
    })
}

#[test]
fn doubler_preserves_output_charge_at_phase_two_crossings() -> Result<()> {
    // The first ramp puts the threshold just beyond a computed step.
    // The second aligns the end of one clock with the next clock's start.
    for (rise, width) in [(1.26, 400), (5., 490)] {
        deterministic(|workers| {
            let mut sim = deck_sim(
                &format!(
                    "Doubler
V1 in 0 1
V2 phi1 0 PULSE(0 1 0 {rise}n {rise}n {width}n 1u)
V3 phi2 0 PULSE(0 1 500n {rise}n {rise}n {width}n 1u)
S1 in top phi1 0 1 1e10 0.5 0
S2 bot 0 phi1 0 1 1e10 0.5 0
S3 in bot phi2 0 1 1e10 0.5 0
S4 top out phi2 0 1 1e10 0.5 0
C1 top bot 1n
C2 out 0 10n
R1 out 0 1meg
.tran 1n 25u 0 20n"
                ),
                workers,
                true,
            )?;
            let out = sim.circuit.node("out").unwrap();
            // Each complete charge transfer closes 1/11 of the distance
            // to 2 V. Allow for the 10 ms load time constant.
            let ideal = |n| 2. * (1. - (10_f64 / 11.).powi(n));
            while sim.time < 25e-6 {
                let s = sim.step(25e-6)?.0;
                let cycle = (s.start / 1e-6 + 0.25).floor() as i32;
                // A finite switch resistance admits no impulse into Cout.
                assert!((s.last[out.0] - sim.voltage(out)).abs() < 1e-9);
                for v in [s.stage[out.0], sim.voltage(out)] {
                    assert!(
                        (ideal(cycle) - 0.01..=ideal(cycle + 1) + 0.01).contains(&v),
                        "{} {v}",
                        sim.time
                    );
                }
            }
            assert!(
                sim.stats.min_accepted > 1e-16,
                "{:e}",
                sim.stats.min_accepted
            );
            let v = sim.voltage(out);
            assert!((v - ideal(25)).abs() < 0.01, "{v}");
            Ok((sim.trajectory_hash, v.to_bits()))
        })?;
    }
    Ok(())
}

#[test]
fn switched_rc_recovers_after_short_control_edges() -> Result<()> {
    const H: f64 = 1. / (1u64 << 32) as f64;
    const EDGE: f64 = H / 16384.;
    let rise = 4. * H;
    let fall = 20. * H;
    let stop = 36. * H;
    for method in [Method::Gear2, Method::TrBdf2] {
        deterministic(|osdi_workers| {
            let mut b = CircuitBuilder::new();
            let [rail, gate, out] = ["rail", "gate", "out"].map(|name| b.node(name));
            b.voltage(rail, GROUND, Source::Dc(1.));
            b.voltage(
                gate,
                GROUND,
                Source::Pwl(vec![
                    (0., 0.),
                    (rise, 0.),
                    (rise + EDGE, 1.),
                    (fall, 1.),
                    (fall + EDGE, 0.),
                ]),
            );
            b.switch(Switch {
                p: rail,
                n: out,
                control: Some((gate, GROUND)),
                ron: 1e3,
                roff: 9e3,
                threshold: 0.5,
                hysteresis: 0.,
                on: false,
            });
            b.resistor(out, GROUND, 1e3);
            b.capacitor(out, GROUND, 8. * H / 1e3);
            let mut sim = Simulator::new(
                b.build()?,
                Config {
                    method,
                    initial_step: H,
                    max_step: H,
                    osdi_workers,
                    ..Config::default()
                },
                vec![],
                true,
            )?;
            let on = rise + 0.5 * EDGE;
            let off = fall + 0.5 * EDGE;
            // The two voltage dividers have Thevenin resistances of
            // 500 and 900 ohms, giving time constants 4H and 7.2H.
            let charging = |t: f64| 0.5 - 0.4 * (-(t - on) / (4. * H)).exp();
            let exact = |t: f64| {
                if t < on {
                    0.1
                } else if t < off {
                    charging(t)
                } else {
                    0.1 + (charging(off) - 0.1) * (-(t - off) / (7.2 * H)).exp()
                }
            };
            let mut trace = vec![];
            let mut recovery = [0; 2];
            let mut previous_h = 0.;
            while sim.time < stop {
                let s = sim.step(stop)?.0;
                let h = s.end - s.start;
                // The larger restart step is safe only after discarding
                // the incoming slope. Enforce the usual Gear ratio elsewhere.
                if s.method == Method::Gear2 {
                    assert!(h <= 2. * previous_h + f64::EPSILON * s.end);
                }
                previous_h = h;
                for (i, t) in [rise, fall].into_iter().enumerate() {
                    let corner = t + EDGE;
                    assert!(s.end <= corner || s.start >= corner);
                    if s.start == corner && method == Method::Gear2 {
                        assert_eq!(s.method, Method::BackwardEuler);
                    }
                    if s.start >= corner && s.start < corner + H && h < H / 32. {
                        recovery[i] += 1;
                    }
                }
                for u in [s.middle, 1.] {
                    let t = s.time_at(u);
                    let error = (s.node_at(out, u) - exact(t)).abs();
                    assert!(error < 3e-5, "{method:?} at {t:e}: {error:e}");
                }
                trace.push(s.end.to_bits());
                for row in [&s.first[..], &s.stage, &s.last, sim.accepted_qdot()] {
                    trace.extend(row.iter().map(|v| v.to_bits()));
                }
            }
            let budget = if method == Method::Gear2 { 8 } else { 5 };
            assert!(
                recovery.into_iter().all(|steps| steps <= budget),
                "{method:?} {recovery:?}"
            );
            assert_eq!(sim.stats.rejected, 0);
            Ok((sim.trajectory_hash, trace))
        })?;
    }
    Ok(())
}

#[test]
fn square_law_predictor_follows_curvature_and_restarts_at_a_corner() -> Result<()> {
    for method in [Method::Gear2, Method::TrBdf2] {
        check_square_law(method, false)?;
    }
    Ok(())
}

#[test]
fn digital_drive_preserves_gear_seed_and_restart_mesh_on_replay() -> Result<()> {
    check_square_law(Method::Gear2, true)
}

// Inspect the first Newton evaluation, before correction can hide a poor guess.
fn check_square_law(method: Method, driven: bool) -> Result<()> {
    use std::sync::{Arc, Mutex};
    use zams_solve::{api::Coupling, Logic, SsL2e};
    struct Square([Node; 2], Arc<Mutex<Vec<(f64, f64)>>>);
    impl DeviceEval for Square {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            if p.tran && p.enable_lim {
                self.1.lock().unwrap().push((p.time, p.x[1]));
            }
            s.f[1] = p.x[1] - p.x[0] * p.x[0];
            s.jf[2] = -2. * p.x[0];
            s.jf[3] = 1.;
            EvalFlags::default()
        }
    }
    deterministic(|osdi_workers| {
        let mut b = CircuitBuilder::new();
        let nodes = [b.node("in"), b.node("out")];
        let source = if driven {
            let rail = b.node("rail");
            let mut driver = SsL2e::new(rail, nodes[0], GROUND, 1., Coupling::Pin4);
            driver.drive(0., Logic::High, 6, 6);
            b.l2e(driver);
            rail
        } else {
            nodes[0]
        };
        b.voltage(
            source,
            GROUND,
            Source::Pwl(vec![(0., 0.), (4., 0.04), (4.01, 0.)]),
        );
        let log = Arc::new(Mutex::new(Vec::new()));
        b.device(Box::new(Square(nodes, log.clone())));
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                method,
                initial_step: 1.,
                max_step: 1.,
                atol: 1e-4,
                osdi_workers,
                ..Config::default()
            },
            vec![],
            true,
        )?;
        sim.advance(1.)?;
        sim.advance(1.875)?;
        let mark = sim.snapshot()?;
        let run = |sim: &mut Simulator| -> Result<_> {
            log.lock().unwrap().clear();
            let s = sim.step(2.875)?.0;
            assert_eq!(s.end, 2.875);
            let guess = log
                .lock()
                .unwrap()
                .iter()
                .find(|(t, _)| *t == s.end)
                .unwrap()
                .1;
            let square = |t: f64| (0.01 * t).powi(2);
            // Digital replay uses the original secant from the last two
            // accepted states. Even Newton rounding affects the host hash.
            let expected = if driven {
                square(s.start)
                    + (s.end - s.start) * (square(s.start) - square(1.)) / (s.start - 1.)
            } else {
                square(s.end)
            };
            assert!(
                (guess - expected).abs() < 1e-15,
                "{method:?} {guess:e} vs {expected:e}"
            );
            sim.advance(4.)?;
            log.lock().unwrap().clear();
            let edge = sim.step(4.01)?.0;
            let first = log.lock().unwrap()[0].1;
            assert_eq!(first.to_bits(), edge.first[nodes[1].0].to_bits());
            if driven {
                assert_eq!(edge.end, 4.01);
                let restart = sim.step(5.)?.0;
                assert_eq!(restart.method, Method::BackwardEuler);
                assert_eq!(restart.end, edge.end + 2. * (edge.end - edge.start));
            }
            Ok((sim.trajectory_hash, guess.to_bits()))
        };
        let first = run(&mut sim)?;
        sim.restore(&mark)?;
        assert_eq!(first, run(&mut sim)?);
        Ok(first)
    })
}

#[test]
fn linear_device_charge_tracks_builtin_rc_on_source_ramps() -> Result<()> {
    // A device can declare nonlinear charge even for Q = C * V, as
    // happens with a typed ddt contribution. Compare dense print samples.
    let deck = parse_spice_str(
        "driven RC
Vdrive vin 0 PWL(0 0 10n 1 100n 1 110n 0)
R1 vin out 1k
R2 out 0 2k
.tran 2n 200n 0 1n",
        None,
    )?;
    let run = |device| -> Result<_> {
        // Only built-in elements are present.
        let mut b = unsafe { deck.circuit_builder()? };
        let out = b.node("out");
        if device {
            b.nonlinear_capacitor(zams_solve::NonlinearCapacitor::new(out, GROUND, 50e-12, 0.));
        } else {
            b.capacitor(out, GROUND, 50e-12);
        }
        let mut sim = Simulator::new(b.build()?, deck.transient_config()?, vec![], true)?;
        let mut values = [0.; 101];
        let stop = 100. * 2e-9;
        let mut s = sim.step(stop)?.0;
        for (i, v) in values.iter_mut().enumerate() {
            let t = i as f64 * 2e-9;
            while t > s.end {
                s = sim.step(stop)?.0;
            }
            *v = s.node_at(out, (t - s.start) / (s.end - s.start));
        }
        Ok(values)
    };
    for (i, (v, reference)) in run(true)?.into_iter().zip(run(false)?).enumerate() {
        assert!(
            (v - reference).abs() <= 1e-6,
            "sample {i}: {v} vs {reference}"
        );
    }
    Ok(())
}

#[test]
fn switched_capacitor_tracks_repeated_edges() -> Result<()> {
    for (method, max_error, max_steps) in
        [(Method::SpiceTrap, 2e-3, 260), (Method::Gear2, 5e-5, 1150)]
    {
        deterministic(|workers| {
            let mut sim = deck_sim(
                "switched RC
Vdd dd 0 1
Vgate gate 0 pulse(0 1 90p 20p 20p 480p 1n)
S1 dd q gate 0 sm
.model sm sw(ron=1k roff=1meg vt=0.5 vh=0)
R1 q 0 1k
C1 q 0 50f
.options reltol=1e-4 vntol=1e-6
.tran 50p 3n 0 200p",
                workers,
                true,
            )?;
            sim.config.method = method;
            let q = sim.circuit.node("q").unwrap();
            let stop = 3e-9;
            let mut trace = Vec::new();
            let mut exact = 1. / 1001.;
            while sim.time < stop {
                let s = sim.step(stop)?.0;
                // Switch crossings are at 100 ps and 600 ps of each cycle.
                // Between them the divider has Rth = 1 kΩ * (1 - Vtarget).
                let on = ((s.start + s.end) * 0.5 - 100e-12).rem_euclid(1e-9) < 500e-12;
                let target = if on { 0.5 } else { 1. / 1001. };
                let tau = 50e-12 * (1. - target);
                let at = |u: f64| target + (exact - target) * (-u * (s.end - s.start) / tau).exp();
                for u in [s.middle, 1.] {
                    let error = (s.node_at(q, u) - at(u)).abs();
                    assert!(
                        error < max_error,
                        "{method:?} at {}: {error:e}",
                        s.time_at(u)
                    );
                }
                exact = at(1.);
                trace.extend([s.end.to_bits(), s.middle.to_bits()]);
                for row in [
                    &s.first[..],
                    &s.stage,
                    &s.last,
                    sim.accepted_charge(),
                    sim.accepted_qdot(),
                ] {
                    trace.extend(row.iter().map(|v| v.to_bits()));
                }
            }
            let stats = &sim.stats;
            // The six transitions previously cost 36 retries per method.
            eprintln!(
                "{method:?} {workers}T accepted={} rejected={} {}",
                stats.accepted, stats.rejected, stats.rejection_reasons
            );
            assert!(
                stats.rejected <= 24,
                "{method:?} {}",
                stats.rejection_reasons
            );
            assert!(stats.accepted <= max_steps, "{method:?} {}", stats.accepted);
            Ok((
                sim.trajectory_hash,
                (stats.accepted, stats.rejection_reasons, trace),
            ))
        })?;
    }
    Ok(())
}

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

#[test]
fn issue_404_perfect_transformer_driven_through_ten_milliohms() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let drive = AnalyticWaveform::parse("sin", &[0., 1., 10e3], 1e-6, 200e-6)?;
    b.voltage(input, GROUND, Source::Analytic(drive));
    let p = b.node("p");
    b.resistor(input, p, 0.01);
    let l = 1e-3;
    let ip = b.inductor(p, GROUND, l);
    let s = b.node("s");
    let is = b.inductor(s, GROUND, l);
    // Match the K card's multiplication order even for identical windings.
    let k = 1.;
    b.record_sens_mutual("k1", (ip, is), (l, l), k);
    b.device(Box::new(Mutual([ip, is], k * l.sqrt() * l.sqrt())));
    b.resistor(s, GROUND, 0.1);
    let circuit = b.build()?;
    for print_step in ["1u", "500n"] {
        let deck = parse_spice_str(&format!("transformer\n.tran {print_step} 200u"), None)?;
        deterministic(|osdi_workers| {
            let mut sim = Simulator::new(
                circuit.worker_clone()?,
                Config {
                    osdi_workers,
                    ..deck.transient_config()?
                },
                vec![],
                true,
            )?;
            // Sample the unmodified adaptive mesh, without forcing a step at the peak.
            let peak = loop {
                let (step, _) = sim.step(200e-6)?;
                if step.end >= 25e-6 {
                    break step.node_at(s, (25e-6 - step.start) / (step.end - step.start));
                }
            };
            assert!((peak - 0.908959).abs() < 1e-6, "{print_step}: {peak}");
            sim.advance(200e-6)?;
            assert_eq!(sim.time, 200e-6);
            Ok((sim.trajectory_hash, peak.to_bits()))
        })?;
    }
    Ok(())
}

#[test]
fn issue_453_differentiator_crosses_pulse_edge_with_rout_first_or_last() -> Result<()> {
    let stages = "Vin in 0 PULSE(0 0.1 10u 1u 1u 50u 100u)
Ci in a 1n
Ri a m 1k
Rf m out 20k
Cf m out 100p
Gamp 0 pole 0 m 10m
Rdom pole 0 10meg
Cdom pole 0 1n
Gbuf 0 out pole 0 1m";
    let rout = "Rout out 0 1k";
    for (first, last) in [(rout, stages), (stages, rout)] {
        let text = format!("* differentiator\n{first}\n{last}\n.tran 100n 20u 0 1n");
        deterministic(|workers| {
            let mut sim = deck_sim(&text, workers, true)?;
            let out = sim.circuit.node("out").unwrap();
            sim.advance(12e-6)?;
            let v = sim.voltage(out);
            assert!((v + 0.387181).abs() < 1e-6, "first card: {first}, out={v}");
            sim.advance(20e-6)?;
            assert_eq!(sim.time, 20e-6);
            Ok((sim.trajectory_hash, v.to_bits()))
        })?;
    }
    Ok(())
}

fn record_transient_step(sim: &mut Simulator, stop: f64, bits: &mut Vec<u64>) -> Result<()> {
    let step = sim.step(stop)?.0;
    bits.extend([
        step.middle.to_bits(),
        step.end.to_bits(),
        sim.trajectory_hash,
        sim.stats.rejected,
    ]);
    for row in [
        &step.first[..],
        &step.stage,
        &step.last,
        sim.accepted_charge(),
        sim.accepted_qdot(),
    ] {
        bits.extend(row.iter().map(|v| v.to_bits()));
    }
    Ok(())
}

const BYPASS_H: f64 = 1. / 1048576.;

fn quadratic_builder() -> Result<CircuitBuilder> {
    use std::{path::PathBuf, sync::OnceLock};
    static MODEL: OnceLock<PathBuf> = OnceLock::new();
    let path = MODEL.get_or_init(|| crate::mock_mos::compile_mock("quadratic"));
    let mut b = CircuitBuilder::new();
    // SAFETY: the library is built from the in-tree quadratic charge fixture.
    unsafe { b.load_osdi_library(path)? };
    Ok(b)
}

fn bypass_builder(enabled: Option<bool>) -> Result<CircuitBuilder> {
    let mut b = quadratic_builder()?;
    let p = b.node("p");
    b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
    if let Some(enabled) = enabled {
        b.set_osdi_bypass(enabled);
    }
    let h = BYPASS_H;
    let v = 1. / 262144.;
    b.voltage(
        p,
        GROUND,
        Source::Pwl(vec![(0., 0.), (h, v), (2. * h, v), (3. * h, 0.)]),
    );
    Ok(b)
}

#[test]
fn trap_and_gear_entry_chords_skip_refactors_and_restore_the_predictor() -> Result<()> {
    use std::sync::{Arc, Mutex};
    use zams_solve::linear::Backend;

    // A ramp with an exactly predictable root but a different Jacobian
    // on each step after startup. The last step moves the root an extra
    // unit with four times the retained slope, so the chord overshoots.
    const UNIT: f64 = 1. / 1024.;
    const STOP: f64 = 12.;
    struct Ramp([Node; 1], Arc<Mutex<Vec<f64>>>);
    impl DeviceEval for Ramp {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            let (g, target) = if p.time == STOP {
                if p.enable_lim {
                    self.1.lock().unwrap().push(p.x[0] / UNIT);
                }
                // Both methods leave startup with g = 3.
                (4. * 3., STOP + 1.)
            } else {
                (p.time.max(3.), p.time)
            };
            s.f[0] = g * (p.x[0] - target * UNIT);
            s.jf[0] = g;
            EvalFlags::default()
        }
    }

    let mut b = quadratic_builder()?;
    let out = b.node("out");
    let visits = Arc::new(Mutex::new(Vec::new()));
    b.device(Box::new(Ramp([out], visits.clone())));
    let idle = b.node("idle");
    for _ in 0..129 {
        b.add_osdi_instance("quadratic", &[], &[], &[], &[idle, GROUND], 27.)?;
    }
    for _ in 0..512 {
        let leaf = b.private_node();
        b.resistor(idle, leaf, 1024.);
        b.capacitor(leaf, GROUND, 1e-12);
    }
    let circuit = b.build()?;
    for method in [Method::SpiceTrap, Method::Gear2] {
        deterministic(|osdi_workers| {
            let run = |chord_depth| -> Result<_> {
                let config = Config {
                    method,
                    backend: Backend::Sparse,
                    chord_depth,
                    condense: true,
                    osdi_workers,
                    // Keep the final jump inside the LTE budget.
                    atol: 0.01,
                    initial_step: 1.,
                    max_step: 1.,
                    ..Default::default()
                };
                let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
                let mut bits = Vec::new();
                // Fill the charge history before measuring steady steps.
                for _ in 0..3 {
                    record_transient_step(&mut sim, STOP, &mut bits)?;
                }
                let before = sim.circuit.newton_timing();
                let calls = sim.circuit.sparse_calls();
                for i in 4..12 {
                    record_transient_step(&mut sim, STOP, &mut bits)?;
                    assert_eq!(sim.voltage(out), f64::from(i) * UNIT);
                    assert_eq!(sim.accepted_qdot()[idle.0].to_bits(), (-0_f64).to_bits());
                }
                let after = sim.circuit.newton_timing();
                let refactors = sim.circuit.sparse_calls().1 - calls.1;
                assert_eq!(after.condensed_rows, 512);
                assert_eq!(after.condense_fallbacks, 0);
                // One iteration per stage rules out any in-stage chord.
                assert_eq!(after.newton_iters_total() - before.newton_iters_total(), 8);
                let entries = if chord_depth > 1 { 8 } else { 0 };
                assert_eq!(after.chord_solves - before.chord_solves, entries);
                assert_eq!(
                    after.osdi_newton_evals - before.osdi_newton_evals,
                    8 - entries
                );

                visits.lock().unwrap().clear();
                record_transient_step(&mut sim, STOP, &mut bits)?;
                let log = visits.lock().unwrap();
                if chord_depth > 1 {
                    // The proposed move to 16 exceeds the entry radius.
                    // Restamp at the predictor without visiting 16.
                    assert_eq!(*log, [12., 12., 13.]);
                }
                assert_eq!(sim.stats.rejected, 0);
                assert_eq!(sim.voltage(out), 13. * UNIT);
                Ok((sim.trajectory_hash, bits, refactors))
            };
            let (hash, expected, baseline) = run(1)?;
            let (actual, bits, refactors) = run(4)?;
            assert_eq!(actual, hash);
            assert_eq!(bits, expected);
            assert!(baseline == 8 && refactors == 0, "{baseline} -> {refactors}");
            Ok((actual, (bits, baseline, refactors)))
        })?;
    }
    Ok(())
}

#[test]
fn declined_entry_chord_keeps_cross_stage_refactor() -> Result<()> {
    use std::sync::{
        atomic::{AtomicUsize, Ordering},
        Arc,
    };

    struct Limited([Node; 1], Arc<AtomicUsize>);
    impl DeviceEval for Limited {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            let target = if p.time < 4. { 0. } else { 1. / 1024. };
            s.f[0] = p.x[0] - target;
            s.jf[0] = 1.;
            let limited = p.enable_lim && p.time == 4. && p.x[0] == 0.;
            if limited {
                self.1.fetch_add(1, Ordering::Relaxed);
            }
            EvalFlags {
                limited,
                ..Default::default()
            }
        }
    }

    deterministic(|osdi_workers| {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        let visits = Arc::new(AtomicUsize::new(0));
        b.device(Box::new(Limited([out], visits.clone())));
        let config = Config {
            method: Method::Gear2,
            backend: zams_solve::linear::Backend::Sparse,
            chord_depth: 4,
            adaptive: false,
            initial_step: 1.,
            max_step: 1.,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        sim.advance(3.)?;
        let before = sim.circuit.sparse_calls();
        sim.advance(4.)?;
        // Both the declined probe and the fresh stamp saw the same predictor.
        assert_eq!(visits.load(Ordering::Relaxed), 2);
        assert_eq!(sim.voltage(out), 1. / 1024.);
        let after = sim.circuit.sparse_calls();
        assert_eq!(after.0, before.0);
        assert!(after.1 > before.1);
        Ok((sim.trajectory_hash, after))
    })
}

fn bypass_sim(enabled: Option<bool>, tral: Option<zams_solve::TralConfig>) -> Result<Simulator> {
    let config = Config {
        method: Method::BackwardEuler,
        adaptive: false,
        initial_step: BYPASS_H,
        max_step: BYPASS_H,
        tral,
        ..Default::default()
    };
    Simulator::new(bypass_builder(enabled)?.build()?, config, vec![], true)
}

#[test]
fn osdi_bypass_rechecks_weak_node_below_current_tolerance() -> Result<()> {
    let h = 32. * BYPASS_H;
    let g = 2_f64.powi(-26);
    let bias = 2_f64.powi(-24);
    let step = 2_f64.powi(-18);
    // A nonzero charge slope permits bypass. The missed quadratic current
    // is below 1 pA, yet the affine root is several microvolts too high.
    let drive = g * bias + (g + bias / 16.) * step;
    // Solve g*v + (v² - bias²)/32 = drive for the positive root.
    let root = ((16. * g).powi(2) + bias * bias + 32. * drive).sqrt() - 16. * g;
    deterministic(|osdi_workers| {
        let mut b = quadratic_builder()?;
        b.set_newton_tolerances(1e-4, 1e-12, 1e-6)?;
        b.set_osdi_bypass(true);
        let p = b.node("weak");
        b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
        b.current(GROUND, p, Source::Pwl(vec![(0., g * bias), (h, drive)]));
        let clock = b.node("clock");
        b.voltage(clock, GROUND, Source::Pwl(vec![(0., 0.), (h, 1.)]));
        let config = Config {
            method: Method::BackwardEuler,
            backend: zams_solve::linear::Backend::Sparse,
            adaptive: false,
            initial_step: h,
            max_step: h,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        sim.step(2. * h)?;
        let stats = sim.tral_stats();
        let v = sim.voltage(p);
        assert!((v - root).abs() <= 1e-6, "{v:e} vs {root:e}");
        assert!(stats.latent_hits > 0 && stats.defect_wakes > 0);
        assert_eq!(sim.accepted_charge()[p.0], BYPASS_H * v * v);
        Ok((sim.trajectory_hash, v.to_bits()))
    })
}

#[test]
fn osdi_bypass_discards_stateless_tangents_on_lte_retry() -> Result<()> {
    deterministic(|osdi_workers| {
        let mut b = quadratic_builder()?;
        b.set_osdi_bypass(true);
        let idle = b.node("idle");
        b.add_osdi_instance("quadratic", &[], &[], &[], &[idle, GROUND], 27.)?;
        let out = b.node("out");
        b.current(GROUND, out, Source::Pwl(vec![(0., 0.), (1., 1.)]));
        b.resistor(out, GROUND, 1.);
        b.capacitor(out, GROUND, 1.);
        let config = Config {
            method: Method::BackwardEuler,
            backend: zams_solve::linear::Backend::Sparse,
            initial_step: 1.,
            max_step: 1.,
            osdi_workers,
            tral: None,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        let before = sim.tral_stats();
        sim.step(1.)?;
        let after = sim.tral_stats();
        assert!(sim.stats.lte_rejected > 0);
        // The idle instance never moves. Each attempt needs a fresh
        // first Jacobian plus the two standalone LTE samples (midpoint
        // flow and endpoint capacitance). Other stamps can reuse it.
        assert_eq!(
            after.active_evals - before.active_evals,
            3 * (sim.stats.lte_rejected + 1)
        );
        assert!(after.latent_hits > before.latent_hits);
        Ok((sim.trajectory_hash, after))
    })
}

#[test]
fn osdi_bypass_checkpoint_tags_delay_circuits_even_when_tral_is_disabled() -> Result<()> {
    let build = |enabled| {
        let mut b = bypass_builder(Some(enabled))?;
        b.delay_tap(BYPASS_H)?;
        Simulator::new(b.build()?, Config::default(), vec![], true)
    };
    let mut on = build(true)?;
    assert!(on.circuit.osdi_bypass_config().is_none());
    let mut disk = Vec::new();
    on.save_analog(&mut disk)?;
    on.restart_analog(&disk[..])?;
    assert!(build(false)?.restart_analog(&disk[..]).is_err());
    Ok(())
}

#[test]
fn osdi_bypass_checkpoint_policy_is_latched_before_the_first_trial() -> Result<()> {
    let mut sim = bypass_sim(Some(true), None)?;
    let initial = sim.checkpoint(&[])?;
    let mut disk = Vec::new();
    sim.save_analog(&mut disk)?;
    assert!(sim.step(0.).is_err());
    assert_eq!(
        sim.checkpoint(&[])?.static_params_hash(),
        initial.static_params_hash()
    );
    let mut after = Vec::new();
    sim.save_analog(&mut after)?;
    assert_eq!(after, disk);

    // Match every TRAL field so only the enabled bypass tag distinguishes the two.
    let mut off = bypass_sim(Some(false), sim.circuit.osdi_bypass_config())?;
    let base = off.checkpoint(&[])?.static_params_hash();
    let tagged = [2_u64.to_le_bytes(), *b"OSBYPASS", 1_u64.to_le_bytes()];
    assert_eq!(
        initial.static_params_hash(),
        zams_solve::fnv1a(base, &tagged.concat())
    );
    assert!(off.resume(&initial).is_err());
    assert!(off.restart_analog(&disk[..]).is_err());
    Ok(())
}

#[test]
fn osdi_bypass_checkpoint_replays_bit_exactly_in_fresh_simulators() -> Result<()> {
    // Exercise the process setting without changing the environment of sibling tests.
    let enabled = std::env::var_os("ZAMS_OSDI_BYPASS").is_some_and(|v| v == "1");
    let on = (!enabled).then_some(true);
    let mut sim = bypass_sim(on, None)?;
    let hash = sim.checkpoint(&[])?.static_params_hash();
    let stop = 8. * BYPASS_H;
    sim.step(stop)?;
    assert!(sim.circuit.osdi_bypass_config().is_none());
    let cp = sim.checkpoint(&[])?;
    assert_eq!(cp.static_params_hash(), hash);
    let mut disk = Vec::new();
    sim.save_analog(&mut disk)?;

    let mut portable = bypass_sim(on, None)?;
    portable.resume(&cp)?;
    let mut restarted = bypass_sim(on, None)?;
    restarted.restart_analog(&disk[..])?;
    let trace = |sim: &mut Simulator| -> Result<_> {
        let mut bits = vec![sim.time.to_bits(), sim.trajectory_hash];
        for _ in 0..3 {
            record_transient_step(sim, stop, &mut bits)?;
        }
        Ok(bits)
    };
    let expected = trace(&mut sim)?;
    assert_eq!(trace(&mut portable)?, expected);
    assert_eq!(trace(&mut restarted)?, expected);

    let mut off = bypass_sim(enabled.then_some(false), None)?;
    assert!(off
        .resume(&cp)
        .unwrap_err()
        .to_string()
        .contains("static parameter mismatch"));
    assert!(off
        .restart_analog(&disk[..])
        .unwrap_err()
        .to_string()
        .contains("circuit or configuration mismatch"));
    assert_eq!(off.time, 0.);
    Ok(())
}

#[test]
fn limiter_chords_replay_after_tral_wake_and_failed_step() -> Result<()> {
    use zams_solve::{linear::Backend, TralConfig};

    let mut b = CircuitBuilder::new();
    // SAFETY: built from the in-tree OSDI limiter fixture.
    unsafe { b.load_osdi_library(crate::mock_mos::compile_mock("limiter"))? };
    let idle = b.node("idle");
    let pin = b.node("pin");
    // Only the partial last scatter batch moves. The fixture rejects a
    // limited visit at 1024 units unless its previous state was -0.0.
    const TAIL: usize = 20 * 64;
    for _ in 0..TAIL {
        b.add_osdi_instance("limiter", &[], &[], &[], &[idle, GROUND], 27.)?;
    }
    b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
    let unit = 2_f64.powi(-18);
    let h = 2_f64.powi(-38);
    let stop = 8. * h;
    b.current(
        GROUND,
        pin,
        Source::Pwl(vec![(0., 1008. * unit), (stop, 1040. * unit)]),
    );
    let circuit = b.build()?;
    // Depth one is the control for the stage-entry solve count.
    for chord_depth in 1..=4 {
        for certify in [false, true] {
            deterministic(|osdi_workers| {
                let config = Config {
                    backend: Backend::Sparse,
                    method: Method::TrBdf2,
                    tral: Some(TralConfig {
                        rho_v: 10. * unit,
                        certify,
                        ..Default::default()
                    }),
                    chord_depth,
                    step_ladder: true,
                    initial_step: 1.0625 * h,
                    max_step: 2. * h,
                    osdi_workers,
                    ..Default::default()
                };
                let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
                assert_eq!(sim.step(stop)?.0.end.to_bits(), h.to_bits());
                let saved = sim.snapshot()?;
                let trace = |sim: &mut Simulator, fail: bool| -> Result<_> {
                    let mut bits = Vec::new();
                    let before = sim.circuit.newton_timing();
                    record_transient_step(sim, stop, &mut bits)?;
                    assert_eq!(sim.time.to_bits(), (2. * h).to_bits());
                    let after = sim.circuit.newton_timing();
                    // On this linear ramp the predictor already balances.
                    // Only a stage-entry chord needs a correction estimate.
                    assert_eq!(
                        after.chord_solves - before.chord_solves,
                        u64::from(chord_depth > 1)
                    );
                    assert_eq!(sim.accepted_qdot()[idle.0].to_bits(), (-0_f64).to_bits());
                    let state =
                        |sim: &Simulator| sim.accepted_osdi_states(TAIL).unwrap()[0].to_bits();
                    let prior = state(sim);
                    assert_eq!(
                        prior,
                        (if certify { 1016. } else { 1012. } * unit).to_bits()
                    );
                    if fail {
                        // The third endpoint leaves the anchor region and
                        // trips the fixture. A shorter retry stays below it.
                        let err = sim.step(stop).unwrap_err();
                        assert!(err.to_string().contains("OSDI fatal"), "{err}");
                        assert_eq!(sim.time.to_bits(), (2. * h).to_bits());
                        assert_eq!(state(sim), prior);
                    }
                    record_transient_step(sim, 2.5 * h, &mut bits)?;
                    assert_eq!(state(sim), (1018. * unit).to_bits());
                    bits.extend([prior, state(sim)]);
                    Ok(bits)
                };
                let bits = trace(&mut sim, true)?;
                let stats = sim.tral_stats();
                assert!(stats.latent_hits > 0 && stats.wake_events > 0);
                assert_eq!(stats.certify_evals > 0, certify);
                sim.restore(&saved)?;
                assert_eq!(trace(&mut sim, false)?, bits);
                Ok((sim.trajectory_hash, (bits, stats)))
            })?;
        }
    }
    Ok(())
}

#[test]
fn bsim4_limiter_chords_with_step_ladder_are_bit_exact() -> Result<()> {
    use std::fmt::Write;
    use zams_solve::linear::Backend;

    let Some(path) = super::transient_accuracy::bsim4::library() else {
        return Ok(());
    };
    let mut src = String::from(
        "BSIM4 bank with a slowly moving gate
.model dut bsim4_ecl type=1 vth0=0.55 k1=0.53 k2=-0.0186
Rd d 0 1
Id 0 d 0.8
Rg g 0 1
Ig 0 g PWL(0 0.6 100p 0.6001)
",
    );
    for i in 0..513 {
        writeln!(src, "M{i} d g 0 0 dut w=1u l=0.5u").unwrap();
    }
    let mut deck = parse_spice_str(&src, None)?;
    deck.libraries.push(path);
    // SAFETY: the only library is built from the pinned BSIM4 sources.
    let circuit = unsafe { deck.build_circuit()? };
    for chord_depth in 2..=4 {
        for tral in [None, Some(Default::default())] {
            let run = |osdi_workers, condense| -> Result<_> {
                let config = Config {
                    backend: Backend::Sparse,
                    method: Method::TrBdf2,
                    tral,
                    chord_depth,
                    condense,
                    step_ladder: true,
                    initial_step: 1e-12,
                    max_step: 2e-12,
                    osdi_workers,
                    ..Default::default()
                };
                let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
                let mut bits = Vec::new();
                let before = sim.circuit.newton_timing();
                for _ in 0..4 {
                    record_transient_step(&mut sim, 100e-12, &mut bits)?;
                    for i in [0, 63, 64, 512] {
                        let states = sim.accepted_osdi_states(i).unwrap();
                        assert!(!states.is_empty());
                        bits.extend(states.iter().map(|v| v.to_bits()));
                    }
                }
                let after = sim.circuit.newton_timing();
                let iterations = after.newton_iters_total() - before.newton_iters_total();
                let jacobians = after.osdi_newton_evals - before.osdi_newton_evals;
                assert!(
                    iterations > jacobians,
                    "depth {chord_depth}, {tral:?}: {iterations} iterations, {jacobians} Jacobians"
                );
                assert_eq!(sim.tral_stats().latent_hits > 0, tral.is_some());
                Ok((sim.trajectory_hash, bits))
            };
            deterministic(|workers| run(workers, false))?;
            if tral.is_none() {
                // With cross-stage replay, the ladder changes k while the
                // shared device rows still require descriptor-order folding.
                let serial = run(1, true)?;
                for workers in [4, 20] {
                    assert_eq!(serial, run(workers, true)?);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn fast_bsim4_moving_limiters_reuse_cross_stage_tangents_at_zero_ulp() -> Result<()> {
    use std::{env, fmt::Write, process::Command};

    // Run with exact probes even if the host opted into affine replay.
    if env::var("ZAMS_FAST_SOLVE").as_deref() != Ok("1")
        || env::var_os("ZAMS_OSDI_BYPASS").is_some()
        || env::var_os("ZAMS_PROBE_RADIUS").is_some()
    {
        let output = Command::new(env::current_exe().unwrap())
            .args([
                "--exact",
                std::thread::current().name().unwrap(),
                "--nocapture",
            ])
            .env("ZAMS_FAST_SOLVE", "1")
            .env_remove("ZAMS_OSDI_BYPASS")
            .env_remove("ZAMS_PROBE_RADIUS")
            .output()
            .unwrap();
        assert!(output.status.success(), "{output:?}");
        return Ok(());
    }
    let Some(path) = super::transient_accuracy::bsim4::library() else {
        return Ok(());
    };
    const N: u64 = 1280;
    let mut src = String::from(
        "BSIM4 limiter bank with a microvolt gate step
.model dut bsim4_ecl type=1 vth0=0.55 k1=0.53 k2=-0.0186
Vd d 0 0.8
Vg g 0 PWL(0 0.6 100p 0.600005)
",
    );
    for i in 0..N {
        writeln!(src, "M{i} d g 0 0 dut w=1u l=0.5u").unwrap();
    }
    let mut deck = parse_spice_str(&src, None)?;
    deck.libraries.push(path);
    // SAFETY: the only library is built from the pinned BSIM4 sources.
    let circuit = unsafe { deck.build_circuit()? };
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            backend: zams_solve::linear::Backend::Sparse,
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: 20e-12,
            max_step: 20e-12,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        let before = sim.circuit.newton_timing();
        let initial = sim.tral_stats().active_evals;
        let mut bits = Vec::new();
        for _ in 0..5 {
            let old = sim.accepted_osdi_states(0).unwrap().to_vec();
            record_transient_step(&mut sim, 100e-12, &mut bits)?;
            let state = sim.accepted_osdi_states(0).unwrap();
            let change = old
                .iter()
                .zip(state)
                .map(|(a, b)| (a - b).abs())
                .fold(0., f64::max);
            assert!((1e-9..=5e-6).contains(&change), "limiter movement {change}");
            bits.extend(state.iter().map(|v| v.to_bits()));
        }
        let after = sim.circuit.newton_timing();
        let newton = after.osdi_newton_evals - before.osdi_newton_evals;
        let residual = after.osdi_residual_evals - before.osdi_residual_evals;
        let calls = sim.tral_stats().active_evals - initial;
        // With no radius override every microvolt movement requires
        // fresh Newton and endpoint callbacks, even in fast mode.
        assert!(newton >= 5);
        assert_eq!(calls, N * (newton + residual));

        // Allow two steps for the extrapolated predictor to settle.
        // Exact replay should save at least 70% of Newton callbacks
        // over the entire plateau, including those first two steps.
        let before = after;
        let initial = sim.tral_stats().active_evals;
        for _ in 0..8 {
            record_transient_step(&mut sim, 260e-12, &mut bits)?;
            bits.extend(
                sim.accepted_osdi_states(0)
                    .unwrap()
                    .iter()
                    .map(|v| v.to_bits()),
            );
        }
        let after = sim.circuit.newton_timing();
        let newton = after.osdi_newton_evals - before.osdi_newton_evals;
        let residual = after.osdi_residual_evals - before.osdi_residual_evals;
        let calls = sim.tral_stats().active_evals - initial;
        assert!(
            newton >= 8 && calls * 10 <= N * (10 * residual + 3 * newton),
            "{calls} calls, {newton} Newton passes, {residual} residual passes"
        );
        Ok((calls, bits))
    };
    let reference = run(1)?;
    for workers in [4, 20] {
        assert_eq!(run(workers)?, reference);
    }
    Ok(())
}
