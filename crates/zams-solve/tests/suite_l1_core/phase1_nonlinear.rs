use zams_solve::{api::*, linear::Backend, *};

fn sample(d: &dyn DeviceEval, x: &[f64]) -> LocalStamp {
    let mut out = LocalStamp::default();
    d.evaluate(
        &EvalPoint {
            x,
            time: 0.,
            init_lim: false,
            enable_lim: false,
            tran: true,
        },
        &mut out,
    );
    out
}
fn finite_difference(d: &dyn DeviceEval, x: &[f64], max: &mut [f64; 2]) {
    let stamp = sample(d, x);
    assert!(stamp.q.iter().sum::<f64>().abs() <= 1e-15);
    assert_eq!(stamp.f.iter().sum::<f64>(), 0.);
    let current_scale = stamp.f.iter().map(|v| v.abs()).sum::<f64>();
    let charge_scale = stamp.q.iter().map(|v| v.abs()).sum::<f64>();
    for j in 0..x.len() {
        let h = 1e-6;
        let mut v = x.to_vec();
        v[j] += h;
        let hi = sample(d, &v);
        v[j] = x[j] - h;
        let lo = sample(d, &v);
        // Hard cutoff and the saturation boundary are C1. Cancel the
        // first-order centered-difference error at a jump in curvature.
        v[j] = x[j] + 0.5 * h;
        let half_hi = sample(d, &v);
        v[j] = x[j] - 0.5 * h;
        let half_lo = sample(d, &v);
        let mut sum = 0.;
        for i in 0..x.len() {
            let k = i * x.len() + j;
            sum += stamp.jq[k];
            for (idx, wide, narrow, analytic, floor, scale) in [
                (
                    0,
                    hi.f[i] - lo.f[i],
                    half_hi.f[i] - half_lo.f[i],
                    stamp.jf[k],
                    1e-9_f64,
                    current_scale,
                ),
                (
                    1,
                    hi.q[i] - lo.q[i],
                    half_hi.q[i] - half_lo.q[i],
                    stamp.jq[k],
                    1e-15,
                    charge_scale,
                ),
            ] {
                let fd = (2. * narrow - 0.5 * wide) / h;
                let error = (fd - analytic).abs();
                max[idx] = max[idx].max(error);
                // A forward-biased junction may be many orders of magnitude
                // larger than the channel current being differentiated.
                let roundoff = 8. * f64::EPSILON * scale / h;
                assert!(
                    error <= 1e-6
                        && error <= roundoff + 1e-6 * floor.max(fd.abs()).max(analytic.abs()),
                    "x={x:?} ({i},{j}) fd {fd:e} analytic {analytic:e}"
                );
            }
        }
        assert!(sum.abs() <= 1e-12);
    }
}
#[test]
fn analytical_terminal_jacobians() {
    let mut mos_max = [0.; 2];
    for (kind, sign) in [(MosType::Nmos, 1.), (MosType::Pmos, -1.)] {
        let m = Mos1::new(kind, Node(0), Node(1), Node(2), Node(3));
        for vd in [-1., -0.05, 0., 0.05, 0.45, 1.] {
            for vg in [-0.2, 0.45, 0.65, 1.2] {
                finite_difference(&m, &[sign * vd, sign * vg, 0., -0.1 * sign], &mut mos_max);
            }
        }
    }
    let mut diode_max = [0.; 2];
    let d = NonlinearDiode::new(Node(0), Node(1), 1e-18, 0.026);
    for v in [-1., 0., 0.4, 0.65, 0.9, 1.05, 1.1] {
        finite_difference(&d, &[v, 0.], &mut diode_max);
    }
    println!(
        "FD maximum absolute errors MOS Jf={:e} Jq={:e}, diode Jf={:e} Jq={:e}",
        mos_max[0], mos_max[1], diode_max[0], diode_max[1]
    );
}
#[test]
fn ideal_contact_conserves_nonlinear_supernode_charge() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    let n = b.node("n");
    b.nonlinear_capacitor(NonlinearCapacitor::new(a, GROUND, 2e-12, 1e-12));
    b.capacitor(n, GROUND, 1e-12);
    b.ic(a, 1.);
    let mut c = b.build()?;
    let x = c.close_contact_at_jump(0., a, n, &c.initial(), &Backend::Auto)?;
    let exact = 2. * (1.5_f64.asinh() / 3.).sinh();
    let dv = (x[a.0] - exact).abs();
    let dq = (c.charges(&x).unwrap()[a.0] - 3e-12).abs();
    println!(
        "nonlinear contact root={:.17} voltage error={dv:e} charge error={dq:e}",
        x[a.0]
    );
    assert!(dv <= 1e-12 && dq <= 1e-24);
    assert_eq!(x[a.0], x[n.0]);
    Ok(())
}
#[test]
fn floating_cutset_preserves_pre_edit_charge_and_rebuilds_flow() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    let n = b.node("n");
    b.ic(a, 1.);
    b.nonlinear_capacitor(NonlinearCapacitor::new(a, n, 2e-12, 1e-12));
    b.resistor(n, GROUND, 1.);
    let switch = b.switch(Switch {
        p: a,
        n: GROUND,
        control: None,
        ron: 1.,
        roff: 1e12,
        threshold: 0.,
        hysteresis: 0.,
        on: false,
    });
    let mut sim = Simulator::new(b.build()?, Config::default(), vec![], false)?;
    let seed = sim.jump_seed().unwrap();
    sim.circuit.switch_mut(switch).on = true;
    sim.jump_from(&seed)?;
    assert!((sim.voltage(a) - 0.5).abs() < 1e-12 && (sim.voltage(n) + 0.5).abs() < 1e-12);
    assert!((seed.q_minus[a.0] - 3e-12).abs() < 1e-24);
    for (q, old) in sim.accepted_charge().iter().zip(seed.q_minus.iter()) {
        assert!((q - old).abs() < 1e-24);
    }
    assert!((sim.accepted_qdot()[a.0] + 0.5).abs() < 1e-12);
    Ok(())
}
fn fixed(h: f64) -> Config {
    Config {
        initial_step: h,
        max_step: h,
        adaptive: false,
        ..Config::default()
    }
}
#[test]
fn manufactured_nonlinear_charge_step_halving() -> Result<()> {
    let exact: f64 = 0.8;
    let mut errors = Vec::new();
    for n in [8, 16, 32] {
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        b.nonlinear_capacitor(NonlinearCapacitor::new(a, GROUND, 2e-12, 1e-12));
        // Integral from zero to one is Q(0.8).
        b.smooth_current(GROUND, a, move |t| {
            let k = (2. * exact + exact.powi(3)) * 3e-12;
            (k * t * t, 2. * k * t)
        });
        let mut sim = Simulator::new(b.build()?, fixed(1. / n as f64), vec![], false)?;
        sim.advance(1.)?;
        errors.push((sim.voltage(a) - exact).abs());
    }
    let ratios = [errors[0] / errors[1], errors[1] / errors[2]];
    println!("nonlinear endpoint errors {errors:?}, ratios {ratios:?}");
    assert!(ratios.iter().all(|r| (3.7..4.3).contains(r)));
    Ok(())
}

fn inverter(b: &mut CircuitBuilder, dd: Node, input: Node, output: Node) {
    b.mos1(Mos1::new(MosType::Nmos, output, input, GROUND, GROUND));
    b.mos1(Mos1::new(MosType::Pmos, output, input, dd, dd));
}
#[test]
fn mos_only_inverter_dc_and_transient() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let dd = b.node("dd");
    let input = b.node("in");
    let out = b.node("out");
    b.voltage(dd, GROUND, Source::Dc(1.2));
    b.voltage(
        input,
        GROUND,
        Source::Pwl(vec![(0., 0.), (0.1e-9, 0.), (0.6e-9, 1.2)]),
    );
    inverter(&mut b, dd, input, out);
    let c = b.build()?;
    let mut sim = Simulator::new(c, fixed(0.025e-9), vec![], true)?;
    assert!(sim.circuit.dc_stats().iterations >= 2 && sim.voltage(out) > 1.19);
    println!(
        "inverter direct DC iterations={}",
        sim.circuit.dc_stats().iterations
    );
    sim.advance(1e-9)?;
    assert!(sim.voltage(out) < 0.01, "{}", sim.voltage(out));
    for kind in [MosType::Nmos, MosType::Pmos] {
        let source = if kind == MosType::Pmos { 1.2 } else { 0. };
        let stamp = sample(
            &Mos1::new(kind, out, input, dd, dd),
            &[sim.voltage(out), sim.voltage(input), source, source],
        );
        assert_eq!(stamp.q.iter().sum::<f64>(), 0.);
    }
    Ok(())
}

#[test]
fn stationary_mos_or_smooth_source_cannot_prove_infinite_quiescence() -> Result<()> {
    for mos in [false, true] {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.resistor(p, GROUND, 1e3);
        if mos {
            inverter(&mut b, GROUND, GROUND, p);
        } else {
            b.smooth_current(GROUND, p, |t| (t * t, 2. * t));
        }
        let sim = Simulator::new(b.build()?, fixed(1e-9), vec![], true)?;
        assert_eq!(sim.accepted_qdot()[p.0], 0.);
        let mut bridge = AnalogSolverBridge::new(sim, 1e-9, 8)?;
        bridge.set_speculation_depth(1);
        bridge.add_producer(1);
        assert_eq!(bridge.negotiate(None, 0)?, Certification::Pending);
    }
    Ok(())
}
#[test]
fn high_gain_dc_continuation_and_clean_polish() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let dd = b.node("dd");
    let input = b.node("in");
    let out = b.node("out");
    b.voltage(dd, GROUND, Source::Dc(1.2));
    b.voltage(input, GROUND, Source::Dc(0.6));
    inverter(&mut b, dd, input, out);
    let c = b.build()?;
    let mut guess = c.initial();
    guess[out.0] = 200.;
    let x = c.dc_op(0., &guess, &Backend::Auto)?;
    let stats = c.dc_stats();
    let residual = c
        .dc_residual(0., &x)
        .unwrap()
        .into_iter()
        .map(f64::abs)
        .fold(0., f64::max);
    println!(
        "bad-guess inverter stage={} iterations={} residual={residual:e}",
        stats.stage, stats.iterations
    );
    assert!(stats.stage > 0 && residual <= 1e-11 && (x[out.0] - 0.6).abs() < 1e-9);
    Ok(())
}

fn chain_rollback(depth: usize, sparse_lu_mode: SparseLuMode) -> Result<((u64, u64), u64)> {
    use benchmarks::VpiSolverAdapter;
    let mut b = CircuitBuilder::new();
    let dd = b.node("dd");
    let input = b.node("in");
    b.resistor(dd, GROUND, 1.);
    b.current(GROUND, dd, Source::Dc(1.2));
    b.ic(dd, 1.2);
    let mut drive = SsL2e::new(dd, input, GROUND, 50., Coupling::Pin4);
    drive.drive(0., Logic::Low, 6, 6);
    b.l2e(drive);
    let mut gate = input;
    let mut outputs = vec![];
    for i in 0..33 {
        let out = b.node(&format!("out{i}"));
        inverter(&mut b, dd, gate, out);
        b.ic(out, if i % 2 == 0 { 1.2 } else { 0. });
        outputs.push(out);
        gate = out;
    }
    let guard = cross(
        outputs[0],
        Threshold::Absolute {
            low: 0.4,
            high: 0.8,
        },
        1,
        1,
        AmsDriverHandle {
            net: AmsSignalId(0),
            ordinal: 0,
        },
    );
    let c = b.build()?;
    let config = Config {
        sparse_lu_mode,
        ..fixed(5e-12)
    };
    let sim = Simulator::new(c.clone(), config, vec![guard], true)?;
    let mut bridge = AnalogSolverBridge::new(sim, 1e-12, 256)?;
    bridge.bind_input(0, 0)?;
    bridge.set_speculation_depth(depth);
    let mut adapter = VpiSolverAdapter::new(bridge, [1]);
    let change = |value| BoundaryChange {
        slot: 0,
        value,
        strength: vec![(6, 6)],
        forced_bits: vec![],
    };
    adapter.put_digital(PhysTime(0), &[change(AmsValue::scalar_1())])?;
    // Allow the first stage to cross low under the full MOS gate load.
    let middle = PhysTime::at(SvTick(320));
    adapter.step_to(middle)?;
    adapter.seal_at(SvTick(320), middle)?;
    // Advance the shared workspace on the rising-input trajectory before
    // rewinding to the interior checkpoint and reversing the input.
    let end = PhysTime::at(SvTick(1000));
    adapter.bridge_mut().certify(middle, end, 0, &[99])?;
    assert!(adapter.bridge().simulator().time > 320e-12);
    adapter.bridge_mut().invalidate(1, &[0])?;
    adapter.put_digital(middle, &[change(AmsValue::scalar_0())])?;
    adapter.step_to(end)?;
    adapter.seal_at(SvTick(1000), end)?;
    let b = adapter.bridge();
    // Fresh runs own their factorization history, including rollback work.
    assert_eq!(c.sparse_calls(), (0, 0));
    let (factor, refactor) = b.simulator().circuit.sparse_calls();
    let (trajectory, events) = (b.committed_trajectory_hash(), b.event_hash());
    println!("nonlinear rollback {sparse_lu_mode:?} depth={depth} factor_calls={factor} refactor_calls={refactor} trajectory={trajectory:016x} events={events:016x}");
    assert!(
        refactor > 0 && factor > 0 && b.metrics().rollback_count > 0 && b.metrics().a2d_events >= 2
    );
    Ok(((trajectory, events), factor))
}
#[test]
fn sparse_nonlinear_rollback_is_bit_exact() -> Result<()> {
    let (expected, full_calls) = chain_rollback(1, SparseLuMode::FullFactorPerStage)?;
    for depth in [1, 8, 64] {
        let (replay, calls) = chain_rollback(depth, SparseLuMode::CrossStageRefactor)?;
        assert_eq!(replay, expected);
        if depth == 1 {
            assert!(calls < full_calls);
        }
    }
    Ok(())
}

/// An odd, monotone resistor whose small-signal conductance vanishes at the origin.
struct CubicResistor([Node; 2]);
impl DeviceEval for CubicResistor {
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
        s.clear(2);
        let v = p.x[0] - p.x[1];
        let i = 1e-3 * v.powi(3);
        let g = 3e-3 * v * v;
        s.f.copy_from_slice(&[i, -i]);
        s.jf.copy_from_slice(&[g, -g, -g, g]);
        EvalFlags::default()
    }
}
#[test]
fn gmin_and_pseudo_time_recover_singular_dc_start() -> Result<()> {
    for expected_stage in [1, 3] {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.device(Box::new(CubicResistor([p, GROUND])));
        b.current(GROUND, p, Source::Dc(1e-3));
        if expected_stage == 3 {
            // Cancels the initial Gmin shunt. Zero-source Newton also starts
            // with the zero tangent of the cubic, forcing pseudo-time stepping.
            let n = b.node("n");
            b.vccs(n, GROUND, n, GROUND, -1e-3);
        }
        let c = b.build()?;
        let x = c.dc(0., &Backend::Auto)?;
        assert_eq!(c.dc_stats().stage, expected_stage);
        assert!((x[p.0] - 1.).abs() < 1e-12);
        assert!(c
            .dc_residual(0., &x)
            .unwrap()
            .iter()
            .all(|v| v.abs() < 1e-11));
    }
    Ok(())
}

#[test]
fn dc_sweep_continues_from_homotopy_root() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.device(Box::new(CubicResistor([p, GROUND])));
    b.named_current("ibias", GROUND, p, Source::Dc(0.), Complex64::default())?;
    let c = b.build()?;
    let mut sweep = DcSweep {
        source: "IBIAS".into(),
        start: 1e-3,
        stop: 1e-3,
        step: 1e-3,
    };
    let first = c.dc_sweep(&sweep, &Backend::Sparse)?;
    assert_eq!(c.dc_stats().stage, 1);
    assert!((first[0].x[p.0] - 1.).abs() < 1e-12);
    sweep.stop = 8e-3;
    let points = c.dc_sweep(&sweep, &Backend::Sparse)?;
    assert_eq!(points.len(), 8);
    assert_eq!(c.dc_stats().stage, 0);
    for point in points {
        assert!((point.x[p.0] - (point.value * 1e3).cbrt()).abs() < 1e-11);
    }
    Ok(())
}

#[test]
fn nested_dc_row_start_recovers_the_previous_rows_negative_root() -> Result<()> {
    // At zero current v^3-v=0 has roots at -1, 0, and +1. At 6 mA
    // only the positive root remains, so the row's last point is a bad seed.
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.ic(p, -1.);
    b.device(Box::new(CubicResistor([p, GROUND])));
    b.vccs(p, GROUND, p, GROUND, -1e-3);
    for name in ["inner", "outer"] {
        b.named_current(name, GROUND, p, Source::Dc(0.), Complex64::default())?;
    }
    let axis = |name: &str, step| DcSweep {
        source: name.into(),
        start: 0.,
        stop: step,
        step,
    };
    let points =
        b.build()?
            .dc_sweep_nested(&axis("inner", 6e-3), &axis("outer", 1e-6), &Backend::Sparse)?;
    assert_eq!(points.len(), 4);
    for (j, point) in points.iter().enumerate() {
        let v = point.x[p.0];
        assert!((1e-3 * (v.powi(3) - v) - point.inner - point.outer).abs() < 1e-11);
        assert!(
            if j % 2 == 0 { v < -0.99 } else { v > 1.99 },
            "row-major point {j}: {v}"
        );
    }
    Ok(())
}

#[test]
fn pre_edit_storage_survives_l2e_and_device_parameter_change() -> Result<()> {
    let circuit = |c0| {
        let mut b = CircuitBuilder::new();
        let dd = b.node("dd");
        let pad = b.node("pad");
        b.voltage(dd, GROUND, Source::Dc(1.));
        b.nonlinear_capacitor(NonlinearCapacitor::new(pad, GROUND, c0, 1e-12));
        b.ic(pad, 1.);
        let mut d = SsL2e::new(dd, pad, GROUND, 100., Coupling::Pin4);
        d.drive(0., Logic::Low, 6, 6);
        b.l2e(d);
        b.build()
    };
    let mut sim = Simulator::new(circuit(2e-12)?, Config::default(), vec![], false)?;
    let seed = sim.jump_seed().unwrap();
    sim.circuit = circuit(3e-12)?;
    sim.circuit.driver_mut(0).drive(0., Logic::High, 6, 6);
    let pad = sim.circuit.node("pad").unwrap();
    assert!((sim.circuit.charges(&seed.x_minus).unwrap()[pad.0] - 4e-12).abs() < 1e-24);
    sim.jump_from(&seed)?;
    assert!((sim.accepted_charge()[pad.0] - 3e-12).abs() < 1e-24);
    assert!((sim.voltage(pad) - 2. * (1.5_f64.asinh() / 3.).sinh()).abs() < 1e-12);
    Ok(())
}

#[test]
fn singular_voltage_source_projection_recovers_nonlinear_displacement_current() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let k = b.voltage(p, GROUND, Source::Pwl(vec![(0., 1.), (1e-9, 2.)]));
    b.nonlinear_capacitor(NonlinearCapacitor::new(p, GROUND, 2e-12, 1e-12));
    b.ic(p, 1.);
    let c = b.build()?;
    let seed = c.initial();
    let q = c.charges(&seed).unwrap();
    for guess in [seed, vec![0.; 2]] {
        let x = c.jump_with_charge(0., &guess, &q, &Backend::Auto)?;
        assert!((x[k.0] + 5e-3).abs() < 1e-14);
        assert_eq!(x[p.0], 1.);
    }
    assert!(c
        .jump_with_charge(0., &[1., 0.], &[0., 0.], &Backend::Auto)
        .is_err());
    Ok(())
}

#[test]
fn flat_charge_tangent_retains_differential_row_on_switch_closure() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let dd = b.node("dd");
    b.voltage(dd, GROUND, Source::Dc(1.));
    b.nonlinear_capacitor(NonlinearCapacitor::new(p, GROUND, 0., 1e-12));
    let sw = b.switch(Switch {
        p,
        n: dd,
        control: None,
        ron: 10.,
        roff: 1e12,
        threshold: 0.,
        hysteresis: 0.,
        on: false,
    });
    let mut sim = Simulator::new(b.build()?, Config::default(), vec![], false)?;
    let seed = sim.jump_seed().unwrap();
    sim.circuit.switch_mut(sw).on = true;
    sim.jump_from(&seed)?;
    assert_eq!(sim.voltage(p), 0.);
    assert!((sim.accepted_qdot()[p.0] - 0.1).abs() < 1e-14);
    Ok(())
}

#[test]
fn adaptive_nonlinear_charge_defect_controls_the_mesh() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.nonlinear_capacitor(NonlinearCapacitor::new(p, GROUND, 1e-9, 1e-9));
    b.smooth_current(GROUND, p, |t| (6e-9 * t * t, 12e-9 * t));
    b.charge_atol(p, 1e-19);
    let c = b.build()?;
    let mut previous = (0, f64::INFINITY);
    for rtol in [1e-3, 1e-5] {
        let cfg = Config {
            adaptive: true,
            rtol,
            ..fixed(1.)
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], false)?;
        sim.advance(1.)?;
        let error = (sim.voltage(p) - 1.).abs();
        assert!(sim.stats.rejected > 0 && sim.stats.accepted > previous.0 && error < previous.1);
        assert!((sim.accepted_qdot()[p.0] - 6e-9).abs() < 1e-22);
        previous = (sim.stats.accepted, error);
    }
    Ok(())
}

/// A grounded one-port with i = -kt and q = Cv + I0 t.
struct TimePort {
    node: [Node; 1],
    k: f64,
    cap: f64,
    i0: f64,
    bound: Option<f64>,
}
impl DeviceEval for TimePort {
    fn nodes(&self) -> &[Node] {
        &self.node
    }
    fn has_nonlinear_charge(&self) -> bool {
        self.cap != 0.
    }
    fn has_nonlinear_resist(&self) -> bool {
        false
    }
    fn charge_conserving_terminals(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        s.f[0] = -self.k * p.time;
        s.q[0] = self.cap * p.x[0] + self.i0 * p.time;
        s.jq[0] = self.cap;
        s.dq_dt.push(self.i0);
        EvalFlags {
            bound_step: if p.time > 0. { self.bound } else { None },
            ..Default::default()
        }
    }
}
#[test]
fn custom_ramp_current_has_a_finite_crossing() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.resistor(p, GROUND, 1.);
    b.device(Box::new(TimePort {
        node: [p],
        k: 2.,
        cap: 0.,
        i0: 0.,
        bound: None,
    }));
    let guard = cross(
        p,
        Threshold::Absolute { low: 0.5, high: 1. },
        1,
        0,
        AmsDriverHandle {
            net: AmsSignalId(0),
            ordinal: 0,
        },
    );
    let mut bridge = AnalogSolverBridge::new(
        Simulator::new(b.build()?, fixed(0.125), vec![guard], true)?,
        1.,
        32,
    )?;
    let Certification::Earliest(events) = bridge.negotiate(None, 0)? else {
        panic!("missed ramp crossing");
    };
    let t = events[0].at.diff_sec(PhysTime(0), 1.);
    assert!((t - 0.5).abs() < 1e-14);
    println!("custom i(t)=2t, 1 ohm, 1 V crossing at {t:.16} s");
    Ok(())
}
#[test]
fn explicit_charge_time_derivative_drives_jump_branch_current() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let branch = b.voltage(p, GROUND, Source::Dc(0.));
    b.device(Box::new(TimePort {
        node: [p],
        k: 0.,
        cap: 1e-9,
        i0: 2e-3,
        bound: None,
    }));
    let mut sim = Simulator::new(b.build()?, fixed(1e-12), vec![], true)?;
    sim.jump()?;
    assert!((sim.x[branch.0] + 2e-3).abs() < 1e-15);
    println!("dq_dt=2 mA, jump branch current {:.16e} A", sim.x[branch.0]);
    Ok(())
}
#[test]
fn endpoint_bound_step_caps_every_accepted_interval() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.resistor(p, GROUND, 1.);
    b.device(Box::new(TimePort {
        node: [p],
        k: 0.,
        cap: 0.,
        i0: 0.,
        bound: Some(1e-12),
    }));
    let mut s = Simulator::new(b.build()?, fixed(10e-12), vec![], true)?;
    let mut max_h = 0f64;
    while s.time < 10e-12 {
        let (step, _) = s.step(10e-12)?;
        max_h = max_h.max(step.end - step.start);
    }
    assert!(s.stats.rejected > 0 && max_h <= 1e-12);
    println!(
        "bound_step=1 ps maximum {max_h:e} s, {} accepted, {} rejected",
        s.stats.accepted, s.stats.rejected
    );
    Ok(())
}
#[test]
fn nonfinite_device_sample_is_an_error() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.resistor(p, GROUND, 1.);
    b.device(Box::new(TimePort {
        node: [p],
        k: f64::MAX,
        cap: 0.,
        i0: 0.,
        bound: None,
    }));
    let mut s = Simulator::new(b.build()?, fixed(4.), vec![], true)?;
    assert!(s.circuit.flow(4., &s.x).is_err());
    assert!(s.step(4.).is_err());
    assert_eq!(s.time, 0.);
    assert!(s.accepted_qdot().iter().all(|v| v.is_finite()));
    Ok(())
}

fn future_load_bridge(corner: bool) -> Result<(AnalogSolverBridge, Node)> {
    struct FutureLoad([Node; 1]);
    impl DeviceEval for FutureLoad {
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
            if p.time >= 8. && p.x[0] < 0.5 {
                s.f[0] = f64::NAN;
            }
            EvalFlags::default()
        }
    }
    let mut b = CircuitBuilder::new();
    let [dd, pad] = ["vdd", "pad"].map(|name| b.node(name));
    b.voltage(dd, GROUND, Source::Dc(1.));
    let mut driver = SsL2e::new(dd, pad, GROUND, 1., Coupling::Pin4);
    driver.drive(0., Logic::Low, 6, 6);
    b.l2e(driver);
    if corner {
        b.current(GROUND, dd, Source::Pwl(vec![(0., 0.), (7., 0.), (8., 1.)]));
    }
    b.device(Box::new(FutureLoad([pad])));
    let mut config = fixed(1.);
    config.min_step = 0.125;
    let sim = Simulator::new(b.build()?, config, vec![], true)?;
    let mut bridge = AnalogSolverBridge::new(sim, 1., 8)?;
    bridge.bind_input(0, 0)?;
    bridge.add_producer(1);
    Ok((bridge, pad))
}

#[test]
fn failed_lookahead_exposes_only_the_successful_prefix() -> Result<()> {
    let (mut b, _) = future_load_bridge(false)?;
    b.enable_dense_stream(0)?;
    let cap = SvTick(12);
    let Err(AmsError::LookaheadFailed { before, .. }) = b.negotiate(Some(cap), 0) else {
        panic!("expected failure on the step from 7 to 8");
    };
    assert_eq!(before, PhysTime::at(SvTick(7)));
    assert_eq!(b.pinned_time(), PhysTime(0));
    assert!(matches!(
        b.certify(PhysTime(0), before, 0, &[1])?,
        Certification::Clear(_)
    ));
    let prefix = PhysTime(before.0 - 1);
    let mut cursor = PhysTime(0);
    b.seal_with_dense(prefix, 0, |s| {
        assert_eq!(s.start, cursor);
        assert!(s.end < before);
        cursor = s.end;
    })?;
    assert_eq!(cursor, prefix);
    assert!(matches!(
        b.seal_with_dense(PhysTime::at(cap), 0, |_| unreachable!()),
        Err(AmsError::ProtocolViolation(_))
    ));
    assert_eq!(b.pinned_time(), prefix);
    assert_eq!((b.mesh_evictions(), b.metrics().replayed_steps), (0, 0));
    Ok(())
}

#[test]
fn failed_lookahead_yields_before_an_earlier_digital_drive() -> Result<()> {
    let (mut bridge, pad) = future_load_bridge(false)?;
    let cap = SvTick(12);
    let early = SvTick(2);
    let Err(AmsError::LookaheadFailed { before, .. }) = bridge.negotiate(Some(cap), 0) else {
        panic!("expected a recoverable failure at the future load");
    };
    assert!(before > PhysTime::at(early) && before <= PhysTime::at(SvTick(8)));
    assert_eq!(bridge.pinned_time(), PhysTime(0));
    // Committed requests still report the actual device failure.
    assert!(matches!(
        bridge.certify(PhysTime(0), PhysTime::at(cap), 0, &[1]),
        Err(AmsError::ProtocolViolation(_))
    ));
    bridge.open(early)?;
    let high = BoundaryChange {
        slot: 0,
        value: AmsValue::scalar_1(),
        strength: vec![(6, 6)],
        forced_bits: vec![],
    };
    bridge.settle(PhysTime::at(early), 1, &[high])?;
    bridge.seal(early, PhysTime::at(early))?;
    assert!(matches!(
        bridge.negotiate(Some(cap), 1)?,
        Certification::Clear(_)
    ));
    bridge.open(cap)?;
    assert!(bridge.simulator().voltage(pad) > 0.9);
    Ok(())
}

#[test]
fn failed_outgoing_step_accepts_a_drive_at_the_exact_source_corner() -> Result<()> {
    let (mut b, pad) = future_load_bridge(true)?;
    let corner = SvTick(7);
    let at = PhysTime::at(corner);
    let cap = SvTick(12);
    assert!(matches!(b.negotiate(Some(cap), 0),
        Err(AmsError::LookaheadFailed { before, .. }) if before == at));
    b.open(corner)?;
    assert_eq!(b.simulator().time, 7.);
    b.settle(
        at,
        1,
        &[BoundaryChange {
            slot: 0,
            value: AmsValue::scalar_1(),
            strength: vec![(6, 6)],
            forced_bits: vec![],
        }],
    )?;
    b.seal(corner, at)?;
    assert!(matches!(
        b.negotiate(Some(cap), 1)?,
        Certification::Clear(_)
    ));
    b.open(cap)?;
    assert!(b.simulator().voltage(pad) > 0.9);
    Ok(())
}

#[test]
fn capacitor_current_spectrum_is_independent_of_plateau_knots() -> Result<()> {
    let run = |wave: &str, osdi_workers, method| -> Result<_> {
        let c = parse_netlist(&format!("V1 p 0 {wave}\nC1 p 0 1n"))?;
        let branch = c.branch("v1").unwrap();
        let period = 1e-3;
        let cfg = Config {
            method,
            osdi_workers,
            initial_step: 1e-8,
            max_step: period / (9. * 256.),
            ..Default::default()
        };
        let mut sim = Simulator::new(c, cfg, vec![], true)?;
        let mut bins = [Complex64::default(); 3];
        while sim.time < period {
            let s = sim.step(period)?.0;
            // Simpson integration of the dense output over the Fourier window.
            for (k, z) in bins.iter_mut().enumerate() {
                for (u, weight) in [(0., 1.), (0.5, 4.), (1., 1.)] {
                    let phase = -std::f64::consts::TAU * k as f64 * s.time_at(u) / period;
                    *z += Complex64::new(phase.cos(), phase.sin())
                        * (s.node_at(branch, u) * weight * (s.end - s.start) / (6. * period));
                }
            }
        }
        let spectrum = [bins[0].re, 2. * bins[1].abs(), 2. * bins[2].abs()];
        for (actual, expected) in spectrum.into_iter().zip([0., 4e-6, 0.]) {
            assert!(
                (actual - expected).abs() < 1e-12,
                "{method:?} {wave}: {spectrum:?}"
            );
        }
        Ok((sim.trajectory_hash, spectrum.map(f64::to_bits)))
    };
    for method in [Method::SpiceTrap, Method::Gear2] {
        for wave in [
            "PWL(0 0 100u 0 100.01u 1 100.011u 1 600u 1 600.01u 0 1m 0)",
            "PWL(0 0 100u 0 100.01u 1 300u 1 600u 1 600.01u 0 1m 0)",
            "PULSE(0 1 100u 10n 10n 499.99u 1m)",
        ] {
            assert_eq!(run(wave, 1, method)?, run(wave, 20, method)?);
        }
    }
    Ok(())
}

#[test]
fn switch_event_preserves_behavioral_voltage_ramp_current() -> Result<()> {
    struct Ramp([Node; 2]);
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
            s.f[0] = 0.5 * p.time / 1e-6;
            s.f[1] = -s.f[0];
            EvalFlags::default()
        }
    }
    let run = |osdi_workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let branch = b.dependent_voltage("b1", p, GROUND)?;
        b.device(Box::new(Ramp([GROUND, branch])));
        // The capacitor sees 1 V/us minus the behavioral 0.5 V/us.
        // Omitting the latter from the jump solve doubles the sensed current.
        let top = b.node("top");
        b.voltage(top, GROUND, Source::Pwl(vec![(0., 0.), (1e-6, 1.)]));
        b.capacitor(top, p, 1e-9);
        let ctrl = b.node("ctrl");
        b.voltage(ctrl, GROUND, Source::Pwl(vec![(0., 0.), (1e-6, 1.)]));
        for (name, control, threshold, hysteresis) in [
            ("other", (ctrl, GROUND), 0.5, 0.),
            ("latch", (branch, GROUND), 0.55e-3, 0.2e-3),
        ] {
            let out = b.node(name);
            b.current(GROUND, out, Source::Dc(1e-6));
            b.switch(Switch {
                p: out,
                n: GROUND,
                control: Some(control),
                ron: 10.,
                roff: 1e6,
                threshold,
                hysteresis,
                on: false,
            });
        }
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                method: Method::SpiceTrap,
                osdi_workers,
                initial_step: 1e-8,
                max_step: 1e-8,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let mut peak = 0.0_f64;
        while sim.time < 1e-6 {
            let step = sim.step(1e-6)?.0;
            peak = peak.max(sim.voltage(branch)).max(step.last[branch.0]);
            assert!(
                (sim.voltage(branch) - 0.5e-3).abs() < 1e-12,
                "{} {:?}",
                sim.time,
                sim.x
            );
        }
        assert!((peak - 0.5e-3).abs() < 1e-12);
        assert!(sim.voltage(sim.circuit.node("other").unwrap()) < 1e-4);
        assert!(sim.voltage(sim.circuit.node("latch").unwrap()) > 0.9);
        Ok(sim.trajectory_hash)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}
