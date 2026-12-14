//! Adaptive transient accuracy on biased, oscillating and switched circuits.
use std::f64::consts::TAU;
use zams_solve::{
    parse_spice_str, CircuitBuilder, Config, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Method,
    Node, Quadratic, Result, Simulator, Source, Switch, GROUND,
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
