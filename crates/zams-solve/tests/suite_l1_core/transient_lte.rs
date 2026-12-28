//! Check the adaptive mesh as well as the waveform returned between steps.
use zams_solve::{parse_spice_str, Circuit, DenseStep, Method, Node, Quadratic, Result, Simulator};

fn trajectory(text: &str) -> Result<(Circuit, Vec<DenseStep>)> {
    let (sim, steps) = compare_trajectory(text, 20)?;
    Ok((sim.circuit, steps))
}

fn compare_trajectory(text: &str, workers: usize) -> Result<(Simulator, Vec<DenseStep>)> {
    let deck = parse_spice_str(text, None)?;
    let stop = deck.tran.unwrap().1;
    let start = |workers| {
        let mut config = deck.transient_config()?;
        config.osdi_workers = workers;
        // All fixtures use only built-in devices.
        Simulator::new(unsafe { deck.build_circuit()? }, config, vec![], true)
    };
    let (mut serial, mut parallel) = (start(1)?, start(workers)?);
    let mut steps = Vec::new();
    while serial.time < stop {
        let a = serial.step(stop)?.0;
        let b = parallel.step(stop)?.0;
        assert_eq!(a.end.to_bits(), b.end.to_bits());
        assert_eq!(a.method, b.method);
        assert_eq!(serial.trajectory_hash, parallel.trajectory_hash);
        for (x, y) in [
            (&a.first[..], &b.first[..]),
            (&a.stage[..], &b.stage[..]),
            (&a.last[..], &b.last[..]),
            (serial.accepted_qdot(), parallel.accepted_qdot()),
        ] {
            assert!(
                x.iter().all(|v| v.is_finite()),
                "nonfinite state at {}",
                a.end
            );
            assert!(
                x.iter()
                    .map(|v| v.to_bits())
                    .eq(y.iter().map(|v| v.to_bits())),
                "1T/{workers}T mismatch at {}",
                a.end
            );
        }
        steps.push(a);
    }
    Ok((serial, steps))
}

fn at(steps: &[DenseStep], node: Node, time: f64) -> f64 {
    let s = steps.iter().find(|s| s.end >= time).unwrap();
    s.node_at(node, (time - s.start) / (s.end - s.start))
}

fn peak(s: &DenseStep, node: Node) -> f64 {
    let i = node.0;
    let q = Quadratic::through(s.first[i], s.stage[i], s.last[i], s.middle);
    let u = -q.b / (2. * q.a);
    let high = s.first[i].max(s.last[i]);
    if (0. ..1.).contains(&u) {
        high.max(q.at(u))
    } else {
        high
    }
}

#[test]
fn trap_startup_resolves_floating_capacitor_discharge() -> Result<()> {
    use zams_solve::{CircuitBuilder, Config, GROUND};

    let mut builder = CircuitBuilder::new();
    let [a, b] = ["a", "b"].map(|s| builder.node(s));
    builder.capacitor(a, b, 1e-9);
    for (node, v) in [(a, 0.5), (b, -0.5)] {
        builder.resistor(node, GROUND, 1e3);
        builder.ic(node, v);
    }
    let circuit = builder.build()?;
    let stop = 20e-6;
    // The differential mode sees both resistors in series, tau = 2 us.
    let tau = 2e-6;
    let exact = f64::exp(-stop / tau);
    for (rtol, atol, max_error) in [(1e-4, 1e-8, 5e-6), (1e-8, 1e-12, 2e-8)] {
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::SpiceTrap,
                initial_step: stop,
                max_step: stop,
                rtol,
                atol,
                adaptive: true,
                osdi_workers,
                ..Config::default()
            };
            let mut sim = Simulator::new(circuit.clone(), config, vec![], false)?;
            let first = sim.step(stop)?.0;
            assert_eq!(first.method, Method::BackwardEuler);
            assert!(sim.stats.lte_rejected > 0);
            // The Euler defect is about (h/tau)^2 / 2 of the initial charge.
            assert!(first.end < 2. * rtol.sqrt() * tau);
            sim.advance(stop)?;
            let v = sim.voltage(a) - sim.voltage(b);
            assert!((v - exact).abs() < max_error, "{v} vs {exact}");
            assert!((sim.voltage(a) + sim.voltage(b)).abs() < 1e-14);
            Ok((first.end.to_bits(), v.to_bits(), sim.trajectory_hash))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn gear_resolves_femtofarad_discharge() -> Result<()> {
    let (c, steps) = trajectory(
        "RC discharge
R1 a 0 1meg
C1 a 0 1f
.ic v(a)=0.1
.options method=gear
.tran 1n 20n 0 10n",
    )?;
    let a = c.node("a").unwrap();
    let v = at(&steps, a, 5e-9);
    let exact = 0.1 * (-5_f64).exp();
    assert!((v - exact).abs() < 0.01 * exact, "{v} vs {exact}");
    for s in steps {
        assert!((0. ..=s.first[a.0]).contains(&s.last[a.0]), "{s:?}");
        assert!(peak(&s, a) <= s.first[a.0], "{s:?}");
    }
    Ok(())
}

#[test]
fn gear_parallel_capacitor_history_is_bit_exact() -> Result<()> {
    use zams_solve::{CircuitBuilder, Config, GROUND};

    // Keep the same time constant with 40,960 identical capacitors.
    // Only the per-capacitor stencils control this shared row.
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    let count = 20 * 2048;
    for _ in 0..count {
        b.capacitor(a, GROUND, 1e-15);
    }
    b.resistor(a, GROUND, 1e6 / f64::from(count));
    b.ic(a, 0.1);
    let circuit = b.build()?;
    let run = |workers| -> Result<_> {
        let config = Config {
            method: Method::Gear2,
            osdi_workers: workers,
            ..Config::default()
        };
        let mut sim = Simulator::new(circuit.clone(), config, vec![], false)?;
        sim.advance(5e-9)?;
        let v = sim.voltage(a);
        let exact = 0.1 * (-5_f64).exp();
        assert!((v - exact).abs() < 0.01 * exact, "{v} vs {exact}");
        Ok((sim.trajectory_hash, v.to_bits()))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn gear_identical_parallel_branches_preserve_every_step() -> Result<()> {
    use zams_solve::{CircuitBuilder, Config, GROUND};

    // Binary capacitances make assembly exact in either order. Grouping
    // the branches reduces the LTE work from 4096 stencils to two.
    let run = |grouped: bool, osdi_workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        for i in 0..4096 {
            let kind = if grouped { i / 2048 } else { i % 2 };
            b.capacitor(a, GROUND, 2_f64.powi(-50 + kind));
        }
        b.resistor(a, GROUND, 256.);
        b.ic(a, 0.1);
        let config = Config {
            method: Method::Gear2,
            osdi_workers,
            ..Config::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], false)?;
        let mut trace = Vec::new();
        while sim.time < 5e-9 {
            let (step, _) = sim.step(5e-9)?;
            trace.extend([
                step.end.to_bits(),
                sim.voltage(a).to_bits(),
                sim.accepted_qdot()[a.0].to_bits(),
            ]);
        }
        trace.extend([sim.stats.rejected, sim.trajectory_hash]);
        Ok(trace)
    };
    let reference = run(false, 1)?;
    for workers in [1, 20] {
        assert_eq!(reference, run(true, workers)?);
        assert_eq!(reference, run(false, workers)?);
    }
    Ok(())
}

#[test]
fn backward_euler_trtol_refines_the_mesh_and_reduces_decay_error() -> Result<()> {
    let run = |trtol| -> Result<_> {
        let (c, steps) = trajectory(&format!(
            "RC discharge
R1 a 0 1k
C1 a 0 1p
.ic v(a)=1
.options method=be trtol={trtol}
.tran 1n 1n"
        ))?;
        let v = steps.last().unwrap().last[c.node("a").unwrap().0];
        Ok((steps.len(), (v - (-1_f64).exp()).abs()))
    };
    let (loose, err) = run(1.)?;
    let (tight, refined) = run(0.01)?;
    assert!(
        tight > loose && refined < err / 5.,
        "{loose} {err} -> {tight} {refined}"
    );
    Ok(())
}

#[test]
fn charge_table_knee_restarts_the_current_stencil() -> Result<()> {
    for method in ["gear", "trap"] {
        let (c, steps) = trajectory(&format!(
            "Ramp through a capacitance change
V1 a 0 PWL(0 0 1u 1)
C1 a 0 TABLE (0 0.5 1) (300) (0 5n 5.5n)
.options method={method}
.tran 100n 1u"
        ))?;
        let branch = c.branch("v1").unwrap();
        let knee = steps
            .iter()
            .position(|s| (s.end - 0.5e-6).abs() < 1e-20)
            .unwrap();
        assert_eq!(steps[knee + 1].method, Method::BackwardEuler);
        for (k, s) in steps.iter().enumerate() {
            let expected = if k <= knee { -10e-3 } else { -1e-3 };
            let current = s.last[branch.0];
            assert!(peak(s, branch) <= 0., "{method} {s:?}");
            assert!(
                (current - expected).abs() < 1e-10,
                "{method} at {}: {current}",
                s.end
            );
        }
    }
    Ok(())
}

#[test]
fn trap_photocurrent_integrator_with_grounded_ammeter() -> Result<()> {
    let (c, steps) = trajectory(
        "10 ms integrator
Iphoto 0 a 10p
R1 a 0 100g
C1 a sense 100f
Vsense sense 0 0
.ic v(a)=0
.tran 10m 100m 0 100m",
    )?;
    let a = c.node("a").unwrap();
    let meter = c.branch("vsense").unwrap();
    let v = at(&steps, a, 0.04);
    assert!((v - (1. - (-4_f64).exp())).abs() < 0.005, "{v}");
    for s in steps {
        assert!(peak(&s, a) <= 1. && s.last[meter.0] >= 0., "{s:?}");
        assert!(s.end - s.start < 0.02, "{s:?}");
    }
    Ok(())
}

#[test]
fn trap_diode_clamp_does_not_draw_more_than_the_source() -> Result<()> {
    // The junction has no stored charge. The only source supplies 10 mA,
    // so the asymptotic voltage is 5 V + Vt * ln(1 + 10 mA / Is).
    for (model, step) in [
        ("", "150n"),
        ("", "119n"), // Endpoints settle within VNTOL but a dense peak can remain.
        ("level=3", "15n"),
        ("level=3", "10n"),
    ] {
        let (c, steps) = trajectory(&format!(
            "Diode clamp
I1 0 a 10m
C1 a 0 1n
D1 a ref dm
Vref ref 0 5
.model dm D(is=1e-14 {model})
.ic v(a)=0
.tran {step} 2u 0 1u"
        ))?;
        let a = c.node("a").unwrap();
        let meter = c.branch("vref").unwrap();
        let limit = 5. + (1.380649e-23 * 300.15 / 1.602176634e-19) * 1e12_f64.ln_1p();
        for s in &steps {
            assert!(
                peak(s, meter) <= 0.010001 && peak(s, a) <= limit + 3e-6,
                "{model} {step} {s:?}"
            );
        }
        assert!((steps.last().unwrap().last[a.0] - limit).abs() < 3e-6);
    }
    Ok(())
}

#[test]
fn ic_release_starts_dense_output_at_fixed_charge() -> Result<()> {
    // The clamp sets Va=1 and Vb=3. Releasing it preserves Va-Vb=-2,
    // while floating KCL immediately requires Va+Vb=0.
    let (c, steps) = trajectory(
        "floating IC
Ra a 0 500
Rb b 0 500
C1 a b 1n
.ic v(a)=1 v(b)=3
.options method=trap
.tran 10n 10n",
    )?;
    let a = c.node("a").unwrap();
    let b = c.node("b").unwrap();
    assert!((steps[0].first[a.0] + 1.).abs() < 1e-12);
    assert!((steps[0].first[b.0] - 1.).abs() < 1e-12);
    let v = at(&steps, a, 20e-12);
    assert!((v + (-20e-6_f64).exp()).abs() < 1e-8, "{v}");

    // A fixed mesh also publishes the clamped DC point before the
    // outgoing step uses the right limit and its current history.
    let mut sim = Simulator::new(
        c,
        zams_solve::Config {
            method: Method::Trapezoidal,
            initial_step: 100e-12,
            adaptive: false,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    assert_eq!((sim.voltage(a), sim.voltage(b)), (1., 3.));
    let step = sim.step(100e-12)?.0;
    assert!((step.node_at(a, 0.2) + (-20e-6_f64).exp()).abs() < 1e-12);
    Ok(())
}

#[test]
fn trap_resolves_switch_turn_on_charge() -> Result<()> {
    // During the high-side turn-on of a buck, the input supplies both
    // the inductor and a 627 A pulse charging the switch-node capacitance.
    let (c, steps) = trajectory(
        "switch turn-on
Vin in 0 12.54
Vgate gate 0 PWL(0 0 9n 0 11n 1)
S1 in sw gate 0 power
.model power SW(Ron=0.02 Roff=1e12 Vt=0.5 Vh=0)
C1 sw 0 1n
L1 sw out 10u
C2 out 0 10u
Rload out 0 10
.options method=trap
.tran 100n 20n 0 1n",
    )?;
    let i = c.branch("vin").unwrap().0;
    let sw = c.node("sw").unwrap().0;
    let load = c.branch("l1").unwrap().0;
    let edge = steps
        .windows(2)
        .find(|pair| pair[1].first[i] < -600.)
        .expect("turn-on current at the outgoing step boundary");
    assert_eq!(edge[0].end, edge[1].start);
    assert!(edge[0].last[i].abs() < 1e-9);
    assert!((edge[1].first[i] + 627.).abs() < 1e-6);
    assert!((edge[1].first[sw] - edge[0].last[sw]).abs() < 1e-12);
    let integrate = |branch: usize| {
        steps
            .iter()
            .map(|s| 0.5 * (s.first[branch] + s.last[branch]) * (s.end - s.start))
            .sum::<f64>()
    };
    let charge = -integrate(i) - integrate(load);
    let stored = 1e-9 * (steps.last().unwrap().last[sw] - steps[0].first[sw]);
    assert!((stored - 12.54e-9).abs() < 1e-12, "{stored:e}");
    assert!(
        (charge - stored).abs() < 1e-3 * stored,
        "{charge:e} vs {stored:e}"
    );
    Ok(())
}

#[test]
fn switching_buck_conserves_output_charge() -> Result<()> {
    for method in ["trap", "gear"] {
        let text = format!(
            "Asynchronous buck at 50% duty
Vin in 0 5
Vg g 0 pulse(0 1 0 10n 10n 490n 1u)
S1 in sw g 0 sm
.model sm sw(vt=0.5 ron=10m roff=1meg)
D1 0 sw dm
.model dm d(is=1p rs=20m cjo=20p)
L1 sw out 10u
C1 out 0 1u
RL out 0 2
.options method={method}
.tran 10n 24u"
        );
        let (sim, steps) = compare_trajectory(&text, 4)?;
        let sw = sim.circuit.node("sw").unwrap().0;
        let out = sim.circuit.node("out").unwrap().0;
        let winding = sim.circuit.branch("l1").unwrap().0;
        let v0 = steps[0].first[out];
        let current = |x: &[f64]| x[winding] - x[out] / 2.;
        let mut charge = 0.;
        let (mut on, mut freewheel) = (false, false);
        for s in &steps {
            // Integrate iL - iLoad independently and check C ΔV at every step.
            charge += (s.end - s.start) * (current(&s.first) + current(&s.last)) / 2.;
            let v = s.last[out];
            let stored = 1e-6 * (v - v0);
            // Allow 0.1 nC on a roughly 2.1 µC swing for quadrature and restarts.
            assert!(
                (charge - stored).abs() < 1e-10,
                "{method} t={} delivered={charge:e} stored={stored:e}",
                s.end
            );
            if s.end > 20e-6 {
                // Volt-second balance gives (5 V - ~0.74 V diode drop) / 2.
                assert!((2.05..2.2).contains(&v), "{method} t={} v={v}", s.end);
                assert!((0.95..1.2).contains(&s.last[winding]), "{method} {s:?}");
                on |= s.last[sw] > 4.9;
                freewheel |= s.last[sw] < -0.6;
            }
        }
        assert!(on && freewheel, "{method} on={on} freewheel={freewheel}");
    }
    Ok(())
}

#[test]
fn switching_diode_with_zero_cjo_has_no_ringing() -> Result<()> {
    // Trap adapts to the supply current. Without stored charge, Gear needs
    // an explicit step bound to resolve the 2.16 ns exponential on each ramp.
    for (method, max_step) in [("trap", "20n"), ("gear", "50p")] {
        let text = format!(
            "Memoryless diode driven through both polarities
.temp 27
V1 in 0 pulse(-0.5 0.7 100n 100n 100n 300n 1u)
D1 in 0 dm
.model dm d(is=1e-14 cjo=0 tt=0)
.options method={method}
.tran 20n 800n 0 {max_step}"
        );
        let (sim, steps) = compare_trajectory(&text, 4)?;
        let input = sim.circuit.node("in").unwrap().0;
        let source = sim.circuit.branch("v1").unwrap();
        let vt = 300.15 * (1.380649e-23 / 1.602176634e-19);
        let diode = |v: f64| 1e-14 * (v / vt).exp_m1();
        let mut ramp_charge = 0.;
        for s in &steps {
            let v = s.last[input];
            let i = -s.last[source.0];
            // With no storage the accepted trace must follow the static law.
            assert!(
                (i - diode(v)).abs() < 1e-11,
                "{method} t={} v={v} i={i:e}",
                s.end
            );
            if s.first[input] == v {
                assert!((s.stage[source.0] + i).abs() < 1e-11, "{method} {s:?}");
            } else {
                ramp_charge += (s.end - s.start) * (i - s.first[source.0]) / 2.;
            }
        }
        assert_eq!(sim.stats.rejection_reasons.newton, 0);
        assert_eq!(sim.stats.rejection_reasons.ringing, 0);
        assert!((at(&steps, source, 300e-9) + diode(0.7)).abs() < 1e-11);
        assert!(at(&steps, source, 700e-9).abs() < 1e-11);
        // Both 100 ns ramps sweep 1.2 V uniformly.
        let mean = vt / 1.2 * (diode(0.7) - diode(-0.5)) - 1e-14;
        let error = (ramp_charge / (200e-9 * mean) - 1.).abs();
        assert!(
            error < sim.config.rtol,
            "{method} relative charge error {error:e}"
        );
    }
    Ok(())
}

#[test]
fn backward_euler_idle_ddt_does_not_mask_femtofarad_stage() -> Result<()> {
    use zams_solve::{CircuitBuilder, Config, NonlinearCapacitor, GROUND};

    let run = |idle, rtol, osdi_workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.capacitor(out, GROUND, 1e-15);
        b.vccs(out, GROUND, out, GROUND, 1e-6);
        b.ic(out, 1e-4);
        if idle {
            let x = b.node("idle");
            b.resistor(x, GROUND, 1e3);
            // The same device Q and dQ/dV as I(x) <+ 1p*ddt(V(x)).
            b.nonlinear_capacitor(NonlinearCapacitor::new(x, GROUND, 1e-12, 0.));
        }
        let config = Config {
            method: Method::BackwardEuler,
            rtol,
            atol: 1e-12,
            initial_step: 1e-11,
            max_step: 1e-9,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], false)?;
        sim.advance(1e-9)?;
        Ok((sim.stats.accepted, sim.voltage(out), sim.trajectory_hash))
    };
    for rtol in [1e-4, 1e-6] {
        let plain = run(false, rtol, 1)?;
        let idle = run(true, rtol, 1)?;
        assert_eq!(plain, run(false, rtol, 20)?);
        assert_eq!(idle, run(true, rtol, 20)?);
        assert_eq!(plain.0, idle.0);
        assert!((idle.1 - plain.1).abs() < 1e-14);
        assert!((idle.1 / (1e-4 * (-1_f64).exp()) - 1.).abs() < rtol.sqrt());
    }
    Ok(())
}

#[test]
fn laplace_nd_resonance_is_independent_of_gain_placement() -> Result<()> {
    use std::f64::consts::TAU;
    use zams_solve::{AnalyticWaveform, CircuitBuilder, Config, Source, GROUND};

    let period = 1e-6;
    let stop = 80. * period;
    let run = |gain: f64, osdi_workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        let out = b.node("out");
        let wave = AnalyticWaveform::parse("sin", &[0., 1e-3, 1. / period], 1e-9, stop)?;
        b.voltage(input, GROUND, Source::Analytic(wave));
        // Companion equations stamped for laplace_nd(V(in)/gain, {gain},
        // {1, tau/50, tau*tau}). The output allowance is 1 pV.
        let tau = period / TAU;
        let states = [b.aux_unknown(), b.aux_unknown(), b.aux_unknown()];
        for pair in states.windows(2) {
            b.capacitor(pair[0], GROUND, tau);
            b.charge_atol(pair[0], 1e-12 * tau / gain);
            b.vccs(pair[0], GROUND, pair[1], GROUND, -1.);
        }
        for (x, k) in states.into_iter().zip([1., 1. / 50., 1.]) {
            b.vccs(states[2], GROUND, x, GROUND, k);
        }
        b.vccs(states[2], GROUND, input, GROUND, -1. / gain);
        b.vcvs(out, GROUND, states[0], GROUND, gain);
        let config = Config {
            method: Method::SpiceTrap,
            rtol: 1e-6,
            atol: 1e-6,
            initial_step: period * 1e-4,
            max_step: period / 8.,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        sim.advance(stop)?;
        Ok((sim.stats.accepted, sim.voltage(out), sim.trajectory_hash))
    };
    let reference = run(1., 1)?;
    let scaled = run(1e9, 1)?;
    assert_eq!(reference, run(1., 20)?);
    assert_eq!(scaled, run(1e9, 20)?);
    assert!(
        (reference.1 - scaled.1).abs() < 1e-8,
        "{reference:?} vs {scaled:?}"
    );
    // At an integer number of drive cycles the resonant particular solution
    // is -Q times the input amplitude. Add the decaying zero-IC transient.
    let phase = TAU * stop / period;
    let damping = 0.01_f64;
    let beta = (1. - damping * damping).sqrt();
    let transient =
        (-damping * phase).exp() * ((beta * phase).cos() + damping / beta * (beta * phase).sin());
    let exact = -0.05 * (1. - transient);
    assert!(
        (reference.1 - exact).abs() < 1e-4,
        "{reference:?} vs {exact}"
    );
    Ok(())
}
