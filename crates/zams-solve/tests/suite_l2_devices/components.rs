use zams_solve::{
    api::*,
    linear::{self, Backend, Matrix},
    *,
};

fn driver(slot: usize) -> AmsDriverHandle {
    AmsDriverHandle {
        net: AmsSignalId(slot),
        ordinal: 1,
    }
}
fn fixed(h: f64) -> Config {
    Config {
        adaptive: false,
        initial_step: h,
        max_step: h,
        ..Config::default()
    }
}
fn near(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} differs from {b} by {}", a - b)
}
#[test]
fn netlist_dc_pivoting_controlled_sources_diode_and_ic() {
    let c=parse_netlist("* DC operating point\nV1 in 0 DC 5\nR1 in p 1k\nD1 p 0 junction\n.model junction D(Is=1f N=1)\nG1 0 load p 0 2m\nR2 load 0 1k\nE1 amp 0 load 0 3\nI1 0 bias DC 1m\nR3 bias 0 2k\n.end").unwrap();
    let x = c.dc(0., &Backend::Sparse).unwrap();
    let v = |n| voltage(&x, c.node(n).unwrap());
    let p = v("p");
    near((p / 0.02585).exp_m1() * 1e-15, (5. - p) / 1e3, 1e-12);
    near(v("load"), 2. * p, 1e-12);
    near(v("amp"), 6. * p, 1e-12);
    near(v("bias"), 2., 1e-12);
    let c = parse_netlist("L1 tank 0 1n IC=2m\nC1 tank 0 1p\n.ic V(tank)=0.4 I(L1)=3m").unwrap();
    assert_eq!(c.initial(), vec![0.4, 0.003]);
    // Equal PWL times form a step. DC starts at the first knot, and
    // the 1 ohm load sees the second current immediately afterward.
    let c = parse_netlist("I1 x 0 PWL(0 1 0 2)\nR1 x 0 1").unwrap();
    assert_eq!(c.dc(0., &Backend::Sparse).unwrap(), [-1.]);
    assert_eq!(c.dc(1e-9, &Backend::Sparse).unwrap(), [-2.]);
    for invalid in [
        "I1 x 0 PWL(1n 1 0 2)",
        "R1 x 0 NaN",
        "R1 x 0 inf",
        "D1 a 0 unknown",
        "S1 a b c 0 foo",
        ".ic I(foo)=1",
    ] {
        assert!(parse_netlist(invalid).is_err(), "{invalid}")
    }
}

#[test]
fn differentiated_voltage_constraints_and_floating_capacitor_jump() {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let k = b.voltage(p, GROUND, Source::Pwl(vec![(0., 1.), (1e-9, 2.)]));
    b.capacitor(p, GROUND, 3e-12);
    b.resistor(p, GROUND, 1000.);
    b.ic(p, 1.);
    let c = b.build().unwrap();
    let x = c
        .solve_consistent_ic_at_jump(0., &c.initial(), &Backend::Auto)
        .unwrap();
    near(x[k.0], -0.004, 1e-14);
    assert!(c
        .solve_consistent_ic_at_jump(0., &[0., 0.], &Backend::Auto)
        .is_err());
    let c = parse_netlist("C1 a b 2p\nR1 a 0 1k\nR2 b 0 1k\n.ic V(a)=1").unwrap();
    let x = c
        .solve_consistent_ic_at_jump(0., &c.initial(), &Backend::Sparse)
        .unwrap();
    near(x[0], 0.5, 1e-15);
    near(x[1], -0.5, 1e-15)
}

#[test]
fn pwl_switch_and_transition_breakpoints() {
    let c=parse_netlist("V1 ctrl 0 PWL(0 0 1n 1 2n 0)\nI1 0 p PWL(0 1m 700p 1m 2n 1m)\nR1 p 0 1k\nS1 p 0 ctrl 0 toggle\n.model toggle SW(Ron=1 Roff=1meg Vt=0.5 Vh=0.1)").unwrap();
    let p = c.node("p").unwrap();
    let mut s = Simulator::new(c, fixed(3e-9), vec![], false).unwrap();
    let mut stops = vec![];
    while s.time < 2e-9 {
        let (dense, _) = s.step(2e-9).unwrap();
        stops.push(dense.end);
        if (dense.end - 0.6e-9).abs() < 1e-18 {
            near(s.voltage(p), 1e-3 / 1.001, 1e-12)
        }
    }
    assert!(stops.contains(&0.7e-9) && stops.contains(&1e-9) && stops.contains(&2e-9));
    assert!(
        stops.iter().any(|t| (t - 0.6e-9).abs() < 1e-20)
            && stops.iter().any(|t| (t - 1.6e-9).abs() < 1e-20)
    );
    let mut b = CircuitBuilder::new();
    let dd = b.node("dd");
    let pad = b.node("pad");
    b.capacitor(pad, GROUND, 1e-12);
    b.voltage(dd, GROUND, Source::Dc(1.));
    let mut d = SsL2e::new(dd, pad, GROUND, 50., Coupling::Pin4);
    d.transition = 1e-9;
    d.drive(2e-9, Logic::High, 6, 3);
    let start = d.breakpoints()[0];
    let end = d.breakpoints()[1];
    b.l2e(d);
    let mut s = Simulator::new(b.build().unwrap(), fixed(5e-9), vec![], false).unwrap();
    assert_eq!(s.step(5e-9).unwrap().0.end, start);
    assert_eq!(s.step(5e-9).unwrap().0.end, end);
    near(s.circuit.driver(0).conductances(end)[0], 0.01, 1e-16);
}

#[test]
fn schur_general_blocks_large_border_sparse_fallback() {
    // One 39-node sparse local block, a separate 3-node block and a 34-node
    // interface. Nonsymmetric off-diagonals exercise both B and C.
    let n = 76;
    let mut m = Matrix::new(n);
    for i in 0..n {
        m.add(i, i, 4.);
        if i != 0 && i != 39 && i != 42 {
            m.add(i, i - 1, -1.);
            m.add(i - 1, i, 0.5)
        }
        if i < 42 {
            let j = 42 + i % 34;
            m.add(i, j, -0.25);
            m.add(j, i, 0.75)
        }
    }
    let expected: Vec<_> = (0..n).map(|i| (0.1 * i as f64).sin()).collect();
    let b = m.product(&expected);
    let (single, _) = linear::solve(&m, &b, &Backend::Sparse).unwrap();
    let mut last = None;
    for num_workers in [1, 2] {
        let (x, metrics) = linear::solve(
            &m,
            &b,
            &Backend::Schur {
                border: (42..n).collect(),
                num_workers,
            },
        )
        .unwrap();
        assert_eq!(metrics.gamma_dim, 34);
        assert!(metrics.factor_nnz >= m.nnz());
        assert!(m.backward_error(&x, &b) < 1e-15);
        for (a, b) in x.iter().zip(&single) {
            near(*a, *b, 1e-14)
        }
        if let Some(prev) = last {
            assert_eq!(x, prev)
        }
        last = Some(x);
    }
    let mut pivot = Matrix::new(2);
    pivot.add(0, 1, 1.);
    pivot.add(1, 0, 1.);
    for method in [Backend::Auto, Backend::Sparse] {
        assert_eq!(
            linear::solve(&pivot, &[1., 2.], &method).unwrap().0,
            [2., 1.]
        )
    }
}

#[test]
fn pin_currents_bidir_exclusion_and_lumped_port_quadrature() {
    let mut b = CircuitBuilder::new();
    let dd = b.node("dd");
    let p = b.node("p");
    b.capacitor(dd, GROUND, 5e-12);
    b.ic(dd, 1.);
    b.capacitor(p, GROUND, 1e-12);
    let mut d = SsL2e::new(dd, p, GROUND, 50., Coupling::Lumped);
    d.rz = 1e10;
    assert_eq!(d.conductances(0.), [0., 1e-10]);
    assert_eq!(d.currents(0., &[1., 0.]), [0., 0., 0.]);
    d.drive(0., Logic::High, 6, 6);
    let receiver = cross(
        p,
        Threshold::Absolute {
            low: 0.3,
            high: 0.7,
        },
        2,
        3,
        driver(3),
    );
    let ie = SsBidir {
        output: d,
        receiver,
        self_driver: driver(3),
    };
    assert_eq!(ie.external(&[(driver(3), Logic::High, 6, 6)]).0, Logic::Z);
    assert_eq!(
        ie.external(&[
            (driver(3), Logic::High, 6, 6),
            (driver(4), Logic::Low, 4, 4)
        ]),
        (Logic::Low, 4, 0)
    );
    let (id, g) = ie.wire(&mut b).unwrap();
    let mut s = Simulator::new(b.build().unwrap(), fixed(2e-12), vec![g], false).unwrap();
    s.advance(200e-12).unwrap();
    let before = s.reports[&(0, 0)].charge;
    let (step, _) = s.step(202e-12).unwrap();
    let r = s.reports[&(0, 0)];
    let mid = step.time_at(0.4);
    let q = r.charge_between(step.start, mid).unwrap() + r.charge_between(mid, step.end).unwrap();
    near(q, r.charge - before, 1e-27);
    near(r.charge, 5e-12 * (1. - s.voltage(dd)), 1e-25);
    assert!(r.reference_updates >= 2);
    assert_eq!(s.stats.last_linear.gamma_dim, 1);
    let [a, o, b] = s.circuit.driver(id).currents(s.time, &s.x);
    near(a + o + b, 0., 1e-17);
    let mut monitor = Conservation::default();
    monitor.observe(0., 1., |t| [(2. * t, t), (2. * t, -t)]);
    assert_eq!(
        (monitor.r_v, monitor.r_i, monitor.r_q, monitor.r_e),
        (0., 0., 0., 0.)
    );
    monitor.observe(0.25, 0.75, |t| [(t, t), (0., 0.)]);
    near(monitor.r_q, 0.25, 1e-14);
    near(monitor.r_e, (0.75f64.powi(3) - 0.25f64.powi(3)) / 3., 1e-14)
}

#[test]
fn ratio_droop_nonlinear_brent_dwell_and_invasive_landing() {
    let c = parse_netlist("Vdd dd 0 PWL(0 1 1n 0.5)\nVpad p 0 0.45").unwrap();
    let p = c.node("p").unwrap();
    let dd = c.node("dd").unwrap();
    let mut g = cross(
        p,
        Threshold::Ratio {
            vdd: dd,
            vss: GROUND,
            low: 0.48,
            high: 0.5,
        },
        2,
        0,
        driver(0),
    );
    g.tx = 30e-12;
    let mut s = Simulator::new(c, fixed(1e-9), vec![g], false).unwrap();
    let e = s.advance(1e-9).unwrap();
    assert_eq!(e.len(), 1);
    assert_eq!(e[0].value, Logic::High);
    near(e[0].time, 230e-12, 1e-22);
    assert_eq!(s.stats.accepted, 1);
    let c = parse_netlist("V1 p 0 PWL(0 0 1n 1)").unwrap();
    let g = cross(
        Node(0),
        Threshold::Nonlinear {
            measure: |v| v(Node(0)).exp(),
            low: 1.5,
            high: 1.5,
            brackets: 4,
        },
        0,
        1,
        driver(1),
    );
    for invasive in [false, true] {
        let mut g = g.clone();
        g.invasive = invasive;
        g.epsilon_g = 1e-4;
        g.epsilon_arm = 0.02;
        let mut s = Simulator::new(c.clone(), fixed(1e-9), vec![g], false).unwrap();
        let (step, e) = s.step(1e-9).unwrap();
        let t = 1.5001f64.ln() * 1e-9;
        near(e[0].time, t, 1e-20);
        if invasive {
            near(step.end, t, 1e-20)
        } else {
            assert_eq!(step.end, 1e-9)
        }
    }
    let mut g = cross(
        Node(0),
        Threshold::Absolute {
            low: 0.3,
            high: 0.7,
        },
        0,
        0,
        driver(0),
    );
    g.tx = 0.25e-9;
    g.policy = GuardPolicy::X;
    let c = parse_netlist("V1 p 0 PWL(0 0 1n 0.5 2n 0.5 2.1n 1 2.2n 0.5 3n 0.5)").unwrap();
    let mut s = Simulator::new(c, fixed(4e-9), vec![g], false).unwrap();
    let e = s.advance(3e-9).unwrap();
    assert_eq!(e.len(), 1);
    assert_eq!(e[0].value, Logic::X);
    near(e[0].time, 0.85e-9, 1e-20);
}

#[test]
fn general_schur_transient_and_singular_local_branches() {
    let mut c = CircuitBuilder::new();
    let a = c.node("a");
    let b = c.node("b");
    let x = c.node("x");
    let y = c.node("y");
    c.capacitor(a, GROUND, 0.2);
    c.capacitor(b, GROUND, 0.3);
    c.resistor(a, x, 2.);
    c.resistor(b, y, 3.);
    c.resistor(y, GROUND, 1.);
    c.vccs(x, GROUND, b, GROUND, 0.21);
    c.vccs(y, GROUND, x, GROUND, 0.13);
    c.voltage(x, y, Source::Pwl(vec![(0., 0.), (1., 1.)]));
    c.current(GROUND, a, Source::Dc(0.2));
    let circuit = c.build().unwrap();
    let make = |backend| {
        Simulator::new(
            circuit.clone(),
            Config {
                backend,
                ..fixed(0.037)
            },
            vec![],
            false,
        )
        .unwrap()
    };
    let mut direct = make(Backend::Sparse);
    let mut blocks = make(Backend::Schur {
        border: vec![a.0, b.0],
        num_workers: 4,
    });
    for _ in 0..27 {
        direct.step(1.).unwrap();
        blocks.step(1.).unwrap();
        for (&v, &r) in blocks.x.iter().zip(direct.x.iter()) {
            near(v, r, 1e-12);
        }
        assert_eq!(blocks.stats.last_linear.gamma_dim, 2);
        assert!(!blocks.stats.last_linear.sparse_fallback);
    }
    let mut c = CircuitBuilder::new();
    let a = c.node("a");
    let b = c.node("b");
    c.voltage(a, b, Source::Dc(1.));
    c.resistor(a, GROUND, 1.);
    c.resistor(b, GROUND, 2.);
    let circuit = c.build().unwrap();
    let plan = Backend::Schur {
        border: vec![a.0, b.0],
        num_workers: 4,
    };
    let x = circuit.dc(0., &plan).unwrap();
    near(x[a.0] - x[b.0], 1., 1e-15);
    let mut swap = Matrix::new(2);
    swap.add(0, 1, 1.);
    swap.add(1, 0, 1.);
    let rhs = [1., 2.];
    let (x, m) = linear::solve(
        &swap,
        &rhs,
        &Backend::Schur {
            border: vec![1],
            num_workers: 4,
        },
    )
    .unwrap();
    assert!(m.sparse_fallback);
    assert_eq!(swap.backward_error(&x, &rhs), 0.);
}

#[test]
fn positive_quadratic_current_has_positive_partial_charge() {
    let mut c = CircuitBuilder::new();
    let dd = c.node("dd");
    c.voltage(dd, GROUND, Source::Pwl(vec![(0., 0.), (1., 1.)]));
    let mut d = SsL2e::new(dd, GROUND, GROUND, 1., Coupling::Lumped);
    d.transition = 1.;
    d.drive(0., Logic::High, 6, 6);
    c.l2e(d);
    let mut s = Simulator::new(c.build().unwrap(), fixed(1.), vec![], false).unwrap();
    s.step(1.).unwrap();
    let r = s.reports[&(0, 0)];
    let charge = r.charge_between(0., 0.1).unwrap();
    println!("passive ramp Q(0.1)={charge:.12} h/R");
    near(charge, 0.001 / 3., 1e-6);
    for k in 0..100 {
        assert!(
            r.charge_between(k as f64 / 100., (k + 1) as f64 / 100.)
                .unwrap()
                > 0.
        );
    }
    near(r.charge_between(0., 1.).unwrap(), r.charge, 1e-15);
    assert_eq!(s.conservation_stats.intervals, 2);
    assert!(s.conservation_stats.r_i < 1e-14);

    let mut c = CircuitBuilder::new();
    let dd = c.node("dd");
    c.voltage(dd, GROUND, Source::Pwl(vec![(0., 1.), (1., 0.)]));
    let mut d = SsL2e::new(dd, GROUND, GROUND, 1., Coupling::Lumped);
    d.drive(0., Logic::High, 6, 6);
    c.l2e(d);
    let cfg = Config {
        method: Method::BackwardEuler,
        ..fixed(1.)
    };
    let mut s = Simulator::new(c.build().unwrap(), cfg, vec![], false).unwrap();
    s.step(1.).unwrap();
    assert_eq!(s.reports[&(0, 0)].charge_between(0., 0.1).unwrap(), 0.);
}

#[test]
fn algebraic_diode_lte_and_interior_two_roots() {
    let mut c = CircuitBuilder::new();
    let p = c.node("p");
    let vt = 0.02585;
    let isat = 1e-15;
    c.diode(p, GROUND, isat, vt);
    c.current(GROUND, p, Source::Pwl(vec![(0., 0.), (1., 99. * isat)]));
    let trip = vt * 10f64.ln();
    let g = cross(
        p,
        Threshold::Absolute {
            low: trip,
            high: trip,
        },
        0,
        0,
        driver(0),
    );
    let cfg = Config {
        initial_step: 1.,
        max_step: 1.,
        rtol: 1e-4,
        atol: 1e-8,
        ..Config::default()
    };
    let mut sim = Simulator::new(c.build().unwrap(), cfg, vec![g], false).unwrap();
    let events = sim.advance(1.).unwrap();
    assert_eq!(events.len(), 1);
    println!(
        "diode crossing error={:.9e} h",
        (events[0].time - 9. / 99.).abs()
    );
    near(events[0].time, 9. / 99., 1e-6);
    assert!(sim.stats.rejected > 0);
    let g = cross(
        p,
        Threshold::Nonlinear {
            measure: |v| (v(Node(0)) - 0.2) * (v(Node(0)) - 0.3),
            low: 0.,
            high: 0.,
            brackets: 1,
        },
        0,
        0,
        driver(0),
    );
    let c = parse_netlist("V1 p 0 PWL(0 0 1 1)").unwrap();
    let mut sim = Simulator::new(c, fixed(1.), vec![g], false).unwrap();
    let e = sim.advance(1.).unwrap();
    assert_eq!(e.len(), 2);
    near(e[0].time, 0.2, 1e-14);
    near(e[1].time, 0.3, 1e-14);
    assert_eq!([e[0].value, e[1].value], [Logic::Low, Logic::High]);
}

#[test]
fn floating_charge_rejection_and_reverse_bias_limiting() {
    let c = parse_netlist("C1 a b 2p\nR1 a 0 1k\nR2 b 0 1k").unwrap();
    assert!(c
        .jump_with_charge(0., &c.initial(), &[1e-12, 0.], &Backend::Auto)
        .is_err());
    assert_eq!(pnjlim(-0.1, -1., 0.025, -2.), -0.1);
}

#[test]
fn fresh_tr_bdf2_factors_after_a_ramp_and_after_a_jump() {
    let mut b = CircuitBuilder::new();
    let dd = b.node("dd");
    let pad = b.node("pad");
    b.voltage(dd, GROUND, Source::Dc(1.));
    b.capacitor(pad, GROUND, 1.);
    let mut d = SsL2e::new(dd, pad, GROUND, 1., Coupling::Pin4);
    d.transition = 0.25;
    d.drive(0., Logic::High, 6, 6);
    let id = b.l2e(d);
    let mut s = Simulator::new(b.build().unwrap(), fixed(0.125), vec![], false).unwrap();
    s.step(1.).unwrap();
    assert!(!s.stats.last_linear.reused_factor);
    s.advance(0.25).unwrap();
    s.step(1.).unwrap();
    assert!(s.stats.last_linear.reused_factor);
    s.circuit.driver_mut(id).drive(s.time, Logic::Low, 6, 6);
    s.jump().unwrap();
    s.step(1.).unwrap();
    assert!(!s.stats.last_linear.reused_factor);
}

#[test]
fn pin4_asymmetric_divider_replays_mid_ramp_bit_exactly() -> Result<()> {
    fn run(workers: usize) -> Result<Vec<u64>> {
        let mut b = CircuitBuilder::new();
        let dd = b.node("dd");
        let ss = b.node("ss");
        let pad = b.node("pad");
        b.voltage(dd, GROUND, Source::Dc(1.25));
        b.voltage(ss, GROUND, Source::Dc(0.25));
        b.resistor(pad, ss, 25.);
        let mut d = SsL2e::new(dd, pad, ss, 50., Coupling::Pin4);
        d.trise = Some(4.);
        d.tfall = Some(2.);
        d.drive(-2., Logic::Low, 6, 6);
        let id = b.l2e(d);
        let config = Config {
            osdi_workers: workers,
            ..fixed(8.)
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        sim.circuit.driver_mut(id).drive(0., Logic::High, 6, 6);
        assert_eq!(sim.circuit.next_break(0.), Some(4.));

        // gp = fraction / 50, gn = (1 - fraction) / 50. The external
        // 25-ohm pull-down gives Vpad = Vss + (Vdd - Vss) * fraction / 3.
        let sample = |s: &mut Simulator, t, fraction| -> Result<u64> {
            s.advance(t)?;
            near(s.voltage(pad), 0.25 + fraction / 3., 1e-8);
            Ok(s.voltage(pad).to_bits())
        };
        let mut trace = vec![sample(&mut sim, 1., 0.25)?, sample(&mut sim, 2., 0.5)?];
        let snapshot = sim.snapshot()?;
        let cp = sim.checkpoint(&[])?;
        let finish = |s: &mut Simulator| -> Result<Vec<u64>> {
            let top = sample(s, 4., 1.)?;
            s.circuit.driver_mut(id).drive(4., Logic::Low, 6, 6);
            assert_eq!(s.circuit.next_break(4.), Some(6.));
            Ok(vec![
                top,
                sample(s, 4.5, 0.75)?,
                sample(s, 5., 0.5)?,
                sample(s, 6., 0.)?,
                s.trajectory_hash,
            ])
        };
        let reference = finish(&mut sim)?;
        sim.restore(&snapshot)?;
        // Reverse before the rising ramp finishes. Both legs start from
        // their instantaneous half-strength conductances.
        sim.circuit.driver_mut(id).drive(2., Logic::Low, 6, 6);
        trace.push(sample(&mut sim, 3., 0.25)?);
        sim.resume(&cp)?;
        assert_eq!(finish(&mut sim)?, reference);
        trace.extend(reference);
        Ok(trace)
    }
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn mid_band_x_dwell_preserves_clean_edges_and_pending_deadline() -> Result<()> {
    fn run(workers: usize) -> Result<Vec<(u64, Logic)>> {
        let c = parse_netlist("Vpad p 0 PWL(0 0 1 1 2 0 3 0.5 5 0.5 6 1)")?;
        let mut guard = cross(
            c.node("p").unwrap(),
            Threshold::Absolute {
                low: 0.25,
                high: 0.75,
            },
            0,
            0,
            driver(0),
        );
        guard.policy = GuardPolicy::X;
        guard.tx_x = 0.625;
        let mut s = Simulator::new(
            c,
            Config {
                osdi_workers: workers,
                ..fixed(4.)
            },
            vec![guard],
            true,
        )?;
        let record = |events: Vec<Crossing>| {
            events
                .into_iter()
                .map(|e| (e.time.to_bits(), e.value))
                .collect::<Vec<_>>()
        };
        let mut trace = record(s.advance(3.)?);
        assert_eq!(trace.len(), 2);
        assert_eq!(s.guards[0].state(), Logic::Low);
        let mark = s.snapshot()?;
        let cp = s.checkpoint(&[])?;
        let tail = record(s.advance(6.)?);
        s.restore(&mark)?;
        assert_eq!(record(s.advance(6.)?), tail);
        let mut worker = s.worker_clone(&cp)?;
        assert_eq!(record(worker.advance(6.)?), tail);
        trace.extend(tail);
        let expected = [
            (0.75, Logic::High),
            (1.75, Logic::Low),
            (3.125, Logic::X),
            (5.5, Logic::High),
        ];
        assert_eq!(trace.len(), expected.len());
        for (&(bits, value), (time, level)) in trace.iter().zip(expected) {
            near(f64::from_bits(bits), time, 1e-14);
            assert_eq!(value, level);
        }
        Ok(trace)
    }
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn switch_leaving_initial_threshold_lands_at_zero() {
    let c=parse_netlist("V1 ctrl 0 PWL(0 0 1 1)\nI1 0 p 1\nR1 p 0 1\nS1 p 0 ctrl 0 toggle\n.model toggle SW(Ron=1 Roff=1meg Vt=0 Vh=0)").unwrap();
    let p = c.node("p").unwrap();
    let mut s = Simulator::new(c, fixed(0.25), vec![], false).unwrap();
    assert!(s.voltage(p) > 0.99);
    let (step, _) = s.step(1.).unwrap();
    near(step.node_at(p, 0.), 0.5, 1e-15);
}

#[test]
fn conservation_records_worst_subinterval_without_signed_cancellation() {
    let mut stats = Conservation::default();
    for offset in [0., 1.] {
        let sign = 1. - 2. * offset;
        stats.observe(offset, offset + 1., |_| [(2., sign), (1., 0.)]);
    }
    assert_eq!(stats.intervals, 2);
    near(stats.r_q, 1., 1e-15);
    near(stats.r_e, 2., 1e-15);
}

#[test]
fn forward_diode_continuation_is_tangent_at_the_clamp() {
    let mut b = CircuitBuilder::new();
    let n = b.node("n");
    let vt = 0.025_f64;
    let isat = 1e-34;
    let v = 81. * vt;
    let current = isat * (v / vt).exp_m1();
    b.diode(n, GROUND, isat, vt);
    b.current(GROUND, n, Source::Dc(current));
    b.ic(n, 80. * vt);
    near(
        b.build().unwrap().dc(0., &Backend::Auto).unwrap()[n.0],
        v,
        1e-13,
    );
}

#[test]
fn schur_fill_exceeding_sparse_budget_uses_single_lu() {
    // Eliminating the hub first creates a dense ten-node interface. Single
    // sparse LU eliminates the degree-two leaves first and has linear fill.
    let n = 11;
    let mut a = Matrix::new(n);
    a.add(0, 0, 20.);
    for j in 1..n {
        a.add(0, j, 1.);
        a.add(j, 0, -0.5);
        a.add(j, j, 2.);
    }
    let rhs = a.product(&vec![1.; n]);
    let (_, single) = linear::solve(&a, &rhs, &Backend::Sparse).unwrap();
    let (x, m) = linear::solve(
        &a,
        &rhs,
        &Backend::Schur {
            border: (1..n).collect(),
            num_workers: 4,
        },
    )
    .unwrap();
    assert!(m.sparse_fallback);
    assert_eq!(m.factor_nnz, single.factor_nnz);
    assert!(a.backward_error(&x, &rhs) < 1e-14);
}

#[test]
fn connected_components_cut_only_unobserved_fixed_rails() {
    let mut b = CircuitBuilder::new();
    let rail = b.node("vdd");
    let supply = b
        .named_voltage("v1", GROUND, rail, Source::Dc(-1.2), Complex64::default())
        .unwrap();
    let a = b.node("a");
    let b_out = b.node("b");
    for output in [a, b_out] {
        b.resistor(rail, output, 1e3);
        b.resistor(output, GROUND, 2e3);
    }
    let c = b.build().unwrap();
    let before = c.dc(0., &Backend::Sparse).unwrap();
    let split = CircuitComponents {
        components: vec![vec![a], vec![b_out]],
        dc_boundaries: vec![DcBoundary {
            rail,
            branch: supply,
            voltage: 1.2,
        }],
    };
    assert_eq!(c.connected_components(&[GROUND, a, a]).unwrap(), split);
    for probe in [rail, c.branch("V1").unwrap()] {
        let groups = c.connected_components(&[probe]).unwrap();
        assert!(groups.dc_boundaries.is_empty());
        assert_eq!(groups.components, [vec![rail, supply, a, b_out]]);
    }
    assert!(c.connected_components(&[Node(before.len())]).is_err());
    assert_eq!(c.connected_components(&[]).unwrap(), split);
    assert_eq!(c.dc(0., &Backend::Sparse).unwrap(), before);
}

fn assert_one_component(c: Circuit) {
    let groups = c.connected_components(&[]).unwrap();
    assert!(groups.dc_boundaries.is_empty());
    assert_eq!(
        groups.components,
        [(0..c.initial().len()).map(Node).collect::<Vec<_>>()]
    );
}

#[test]
fn connected_components_retain_drives_that_do_not_fix_a_dc_rail() {
    for card in [
        "V1 rail return DC 1",
        "V1 rail 0 PWL(0 1 1n 1)",
        "V1 rail 0 DC 1 AC 1",
        "I1 rail 0 DC 1",
        "E1 rail 0 load 0 2",
        "L1 rail 0 1n",
        "V1 rail 0 DC 1\nV2 0 rail DC 2",
    ] {
        assert_one_component(parse_netlist(&format!("{card}\nC1 rail load 1p")).unwrap());
    }
    let mut b = CircuitBuilder::new();
    let rail = b.node("rail");
    let load = b.node("load");
    b.capacitor(rail, load, 1e-12);
    b.transition_voltage(rail, GROUND, 1., 0., 1e-9, 1e-9)
        .unwrap();
    b.dependent_voltage("behavior", load, GROUND).unwrap();
    assert_one_component(b.build().unwrap());
}

#[test]
fn connected_components_keep_current_controls_and_modified_kvl_rows() {
    let mut b = CircuitBuilder::new();
    for kind in [
        "control",
        "extra rhs",
        "stored charge",
        "controlled voltage",
    ] {
        let rail = b.node(kind);
        let branch = b.voltage(rail, GROUND, Source::Dc(0.));
        let load = b.node("shared load");
        b.resistor(load, rail, 1e3);
        match kind {
            "control" => b.vccs(load, GROUND, branch, GROUND, 1.),
            "extra rhs" => b.current(branch, GROUND, Source::Pwl(vec![(0., 1.)])),
            "stored charge" => b.capacitor(branch, GROUND, 1e-12),
            "controlled voltage" => b.add_voltage_control(branch, load, GROUND, 1.).unwrap(),
            _ => unreachable!(),
        }
    }
    assert_one_component(b.build().unwrap());
}

#[test]
fn connected_components_include_control_and_history_across_grounded_ports() {
    let mut b = CircuitBuilder::new();
    let isolated = b.private_node();
    let near = b.node("near");
    let far = b.node("far");
    let currents = b
        .tline(Tline {
            p1: GROUND,
            n1: near,
            p2: far,
            n2: GROUND,
            z0: 50.,
            td: 1e-9,
        })
        .unwrap();
    let tap = b.delay_tap(1e-9).unwrap();
    b.vccs(tap.a, GROUND, far, GROUND, 1.);
    let pad = b.node("pad");
    let (_, branch) = b.branch_switch(Switch {
        p: pad,
        n: GROUND,
        control: Some((tap.y, GROUND)),
        ron: 1.,
        roff: 1e9,
        threshold: 0.5,
        hysteresis: 0.,
        on: false,
    });
    let c = b.build().unwrap();
    assert_eq!(
        c.connected_components(&[]).unwrap().components,
        [
            vec![isolated],
            vec![
                near,
                far,
                currents[0],
                currents[1],
                tap.a,
                tap.y,
                pad,
                branch
            ],
        ]
    );
}

#[test]
fn connected_components_allow_empty_and_supply_only_circuits() {
    let mut b = CircuitBuilder::new();
    assert!(CircuitBuilder::new()
        .build()
        .unwrap()
        .connected_components(&[])
        .unwrap()
        .components
        .is_empty());
    let rail = b.node("fixed");
    let branch = b.voltage(rail, GROUND, Source::Dc(0.));
    let groups = b.build().unwrap().connected_components(&[]).unwrap();
    assert!(groups.components.is_empty());
    assert_eq!(
        groups.dc_boundaries,
        [DcBoundary {
            rail,
            branch,
            voltage: 0.
        }]
    );
}

#[test]
fn lumped_port_currents_stay_with_the_rails_when_the_pad_is_cut() {
    for fixed_pad in [false, true] {
        for return_side in [false, true] {
            let mut b = CircuitBuilder::new();
            let rail = b.node("rail");
            b.resistor(rail, GROUND, 2.);
            let pad = if fixed_pad {
                let pad = b.node("pad");
                b.voltage(pad, GROUND, Source::Dc(1.));
                pad
            } else {
                GROUND
            };
            let (dd, ss) = if return_side {
                (GROUND, rail)
            } else {
                (rail, GROUND)
            };
            b.l2e(SsL2e::new(dd, pad, ss, 50., Coupling::Lumped));
            let c = b.build().unwrap();
            let groups = c.connected_components(&[]).unwrap();
            assert_eq!(groups.dc_boundaries.len(), usize::from(fixed_pad));
            assert_eq!(groups.components, [vec![rail, Node(c.initial().len() - 1)]]);
        }
    }
}

#[test]
fn island_report_explains_each_voltage_law_in_original_coordinates() -> Result<()> {
    use BoundaryVetoReason::*;
    let mut b = CircuitBuilder::new();
    let fixed = b.node("fixed");
    let supply = b.voltage(GROUND, fixed, Source::Dc(-1.25));
    let a = b.node("a");
    let load = b.node("load");
    b.resistor(fixed, load, 1.);
    let observed = b.voltage(a, GROUND, Source::Dc(0.));
    b.vccs(load, GROUND, observed, GROUND, 2.);
    let floating = b.voltage(load, a, Source::Dc(0.));
    let duplicate = b.node("duplicate");
    let first = b.voltage(duplicate, GROUND, Source::Dc(0.));
    let second = b.voltage(GROUND, duplicate, Source::Dc(1.));
    let ac = b.node("ac");
    let ac_branch = b.named_voltage("vac", ac, GROUND, Source::Dc(1.), Complex64::new(0., 1.))?;
    let t = b.node("t");
    let timed = b.voltage(t, GROUND, Source::Pwl(vec![(0., 1.), (1., 0.)]));
    let tr = b.node("tr");
    b.transition_voltage(tr, GROUND, 1., 0., 1., 1.)?;
    let dep = b.node("dep");
    let behavioral = b.dependent_voltage("law", dep, GROUND)?;
    let ctrl = b.node("ctrl");
    let vcvs = b.vcvs(ctrl, GROUND, load, GROUND, 1.);
    let l = b.node("l");
    let inductor = b.inductor(l, GROUND, 1.);
    let invalid_rail = b.voltage(inductor, GROUND, Source::Dc(1.));
    let c = b.build()?;

    let probes = [observed, a, a, GROUND];
    let report = c.island_report(&probes)?;
    assert_eq!(report.topology, c.connected_components(&probes)?);
    assert_eq!(
        report.topology.dc_boundaries,
        [DcBoundary {
            rail: fixed,
            branch: supply,
            voltage: 1.25
        }]
    );
    assert!(report.vetoes.windows(2).all(|w| w[0].branch < w[1].branch));
    let by_branch = |row| report.vetoes.iter().find(|v| v.branch == row).unwrap();
    assert_eq!(
        by_branch(observed),
        &BoundaryVeto {
            branch: observed,
            positive: a,
            negative: GROUND,
            reasons: vec![Probed(a), Probed(observed), BranchUsedByOtherElement],
        }
    );
    assert_eq!(by_branch(floating).reasons, [NotGroundReferenced]);
    for row in [first, second] {
        assert_eq!(by_branch(row).reasons, [CompetingVoltageLaws]);
    }
    for (row, reason) in [
        (ac_branch, AcExcitation),
        (timed, TimeDependentSource),
        (behavioral, NotIndependentVoltageSource),
        (vcvs, ControlledVoltageLaw),
    ] {
        assert_eq!(by_branch(row).reasons, [reason]);
    }
    assert_eq!(
        report
            .vetoes
            .iter()
            .find(|v| v.positive == tr)
            .unwrap()
            .reasons,
        [TimeDependentSource]
    );
    assert!(by_branch(inductor)
        .reasons
        .contains(&NotIndependentVoltageSource));
    assert!(by_branch(invalid_rail).reasons.contains(&CurrentRowAsRail));
    assert_eq!(c.island_report(&[a, observed])?, report);
    assert!(c.island_report(&[Node(c.initial().len())]).is_err());
    Ok(())
}

#[test]
fn island_report_keeps_explicit_ic_and_closed_contact_and_preserves_solution() -> Result<()> {
    use BoundaryVetoReason::*;
    let deck = parse_spice_str(
        "contact fixture\nV1 rail 0 1\nR1 rail out 10\nR2 out 0 20\n.ic V(rail)=1\n.end",
        None,
    )?;
    // The fixture contains only built-in elements.
    let mut c = unsafe { deck.build_circuit()? };
    let rail = c.node("rail").unwrap();
    let out = c.node("out").unwrap();
    let x = c.dc(0., &Backend::Sparse)?;
    let mut control = c.clone();
    let before = c.island_report(&[])?;
    assert_eq!(before.vetoes[0].reasons, [InitialCondition(rail)]);
    let closed = c.close_contact_at_jump(0., rail, out, &x, &Backend::Sparse)?;
    let after = c.island_report(&[])?;
    assert_eq!(
        after.vetoes[0].reasons,
        [InitialCondition(rail), ClosedContact(rail)]
    );
    assert_eq!(after.topology, before.topology);
    assert_eq!(
        control.close_contact_at_jump(0., rail, out, &x, &Backend::Sparse)?,
        closed
    );
    assert_eq!(
        c.dc(0., &Backend::Sparse)?,
        control.dc(0., &Backend::Sparse)?
    );
    Ok(())
}
