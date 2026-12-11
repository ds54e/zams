use zams_solve::{api::*, *};

const TICK: f64 = 1e-12;
const G: f64 = 1e-3;
const C: f64 = 10e-12;
const SLOT: u32 = 3;

fn change(g: f64, j: f64) -> BoundaryChange {
    BoundaryChange {
        slot: SLOT,
        value: AmsValue::norton(g, j),
        strength: vec![],
        forced_bits: vec![],
    }
}
fn driver() -> AmsDriverHandle {
    AmsDriverHandle {
        net: AmsSignalId(3),
        ordinal: 1,
    }
}
fn rc(step: f64, delta: f64, method: Method) -> Result<(Simulator, Node, NortonPortId)> {
    let mut b = CircuitBuilder::new();
    let n = b.node("pad");
    b.resistor(n, GROUND, 1. / G);
    b.capacitor(n, GROUND, C);
    let id = b.norton_port(n, DEFAULT_NORTON_G_PUB, delta, 0.)?;
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            initial_step: step,
            max_step: step,
            adaptive: false,
            method,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    sim.current_probes.push(CurrentProbe::new(n, GROUND, G));
    Ok((sim, n, id))
}
fn bridge(h: f64, delta: f64, depth: usize) -> Result<(AnalogSolverBridge, Node, NortonPortId)> {
    let (sim, n, id) = rc(h, delta, Method::TrBdf2)?;
    let mut b = AnalogSolverBridge::new(sim, TICK, 5)?;
    b.bind_norton_port(0, SLOT, id, driver())?;
    b.set_speculation_depth(depth);
    Ok((b, n, id))
}
/// Resolve in a fixed order, using only the external driver's contribution as feedback to MS.
fn resolve(event: &AmsBoundaryEvent, external: (f64, f64)) -> f64 {
    let AmsValue::Norton { g, j } = event.drive.value else {
        panic!("expected Norton drive")
    };
    assert_eq!(g, DEFAULT_NORTON_G_PUB);
    (external.1 + j) / (external.0 + g)
}
fn exact(t: f64) -> f64 {
    -0.5 * (-t / 5e-9).exp_m1()
}

struct Run {
    events: Vec<(f64, f64)>,
    max_error: f64,
    q: f64,
}
fn exchange(h: f64, delta: f64) -> Result<Run> {
    let (mut b, n, id) = bridge(h, delta, 64)?;
    let initial = b.open(SvTick(0))?;
    assert_eq!(initial.len(), 1);
    assert_eq!(resolve(&initial[0], (0., 0.)), 0.);
    let ext = (G, G);
    let response = b.settle(PhysTime(0), 1, &[change(ext.0, ext.1)])?;
    let mut held = resolve(&response[0], ext);
    assert_eq!(held, 0.);
    let stop = PhysTime::at(SvTick(30_000));
    let mut events = vec![];
    let mut phi = PhysTime(0);
    let mut max_error = 0_f64;
    loop {
        match b.certify(phi, stop, 1, &[0])? {
            Certification::Pending => continue,
            Certification::Clear(_) => break,
            Certification::Earliest(batch) => {
                for e in batch {
                    assert!(e.at > phi);
                    phi = e.at;
                    let t = phi.diff_sec(PhysTime(0), TICK);
                    max_error = max_error.max((held - exact(t)).abs());
                    held = resolve(&e, ext);
                    assert!((held - exact(t)).abs() < 1e-6, "t={t:e}, v={held}");
                    events.push((t, held));
                }
            }
        }
    }
    b.seal(SvTick(30_000), stop)?;
    let t = stop.diff_sec(PhysTime(0), TICK);
    max_error = max_error.max((held - exact(t)).abs());
    assert!(max_error <= delta + 1e-6, "{max_error:e}");
    let q = b.norton_port_charge(0, id)?;
    let resistor_charge = G * (0.5 * t - 5e-9 * exact(t));
    assert!((q + C * b.voltage_at(stop, n)? + resistor_charge).abs() < 3e-18);
    let sim = b.simulator();
    assert!(
        (sim.norton_port_charge(id) + C * sim.voltage(n) + sim.current_probes[0].charge).abs()
            < 1e-22
    );
    Ok(Run {
        events,
        max_error,
        q,
    })
}
#[test]
fn rc_divider_dense_exchange_is_mesh_independent_and_first_order_in_deadband() -> Result<()> {
    let full = exchange(20e-12, 0.015)?;
    let half = exchange(10e-12, 0.015)?;
    assert_eq!(full.events.len(), half.events.len());
    for ((ta, va), (tb, vb)) in full.events.iter().zip(&half.events) {
        assert!((ta - tb).abs() < 3e-14 && (va - vb).abs() < 1e-12);
    }
    assert!((full.q - half.q).abs() < 3e-18);
    let tighter = exchange(20e-12, 0.0075)?;
    assert!((full.max_error / tighter.max_error - 2.).abs() < 1e-3);
    Ok(())
}
#[test]
fn ledger_uses_each_accepted_methods_quadrature() -> Result<()> {
    for method in [
        Method::BackwardEuler,
        Method::Trapezoidal,
        Method::SpiceTrap,
        Method::TrBdf2,
    ] {
        let (mut sim, n, id) = rc(0.6e-9, 0.01, method)?;
        sim.set_norton_drive(id, G, G)?;
        sim.advance(3.03e-9)?;
        let v = sim.voltage(n);
        let q = sim.norton_port_charge(id);
        assert!(
            (C * v + q + sim.current_probes[0].charge).abs() < 1e-24,
            "{method:?}"
        );
        sim.set_norton_drive(id, G, -G)?;
        assert!((sim.voltage(n) - v).abs() <= f64::EPSILON * v.abs());
        assert_eq!(sim.norton_port_charge(id), q);
    }
    Ok(())
}
#[test]
fn invalid_drives_are_atomic_and_loop_cap_counts_settles_per_time() -> Result<()> {
    let (mut b, _, _) = bridge(TICK, 0.1, 8)?;
    let mut initial = b.open(SvTick(0))?;
    let hash = event_log_hash(&initial);
    initial[0].drive.value = AmsValue::Norton { g: G, j: -0. };
    assert_eq!(event_log_hash(&initial), hash);
    for (g, j) in [
        (-1., 0.),
        (f64::NAN, 0.),
        (f64::INFINITY, 0.),
        (0., f64::NEG_INFINITY),
        (0., f64::NAN),
    ] {
        assert!(b.settle(PhysTime(0), 1, &[change(g, j)]).is_err());
        assert_eq!(b.event_hash(), hash);
    }
    for round in 0..8 {
        let j = G * (round + 1) as f64;
        let response = b.settle(PhysTime(0), 1, &[change(G, j)])?;
        assert_eq!(response.len(), 1);
        assert_eq!(resolve(&response[0], (G, j)), 0.);
    }
    b.seal(SvTick(0), PhysTime(0))?;
    b.invalidate(2, &[SLOT])?;
    assert_eq!(
        b.settle(PhysTime(0), 2, &[change(G, G)]).unwrap_err(),
        AmsError::ProtocolViolation(
            "RNM-LOOP: Norton boundary exceeded 8 zero-delay iterations".into()
        )
    );
    assert_eq!(
        b.settle(PhysTime::at(SvTick(1)), 2, &[change(G, G)])?.len(),
        1
    );
    Ok(())
}
#[test]
fn speculation_replays_norton_edits_and_sealed_observations_bit_exactly() -> Result<()> {
    fn run(depth: usize) -> Result<(u64, u64, u64, u64)> {
        let (mut b, n, id) = bridge(100e-12, 0.009, depth)?;
        b.open(SvTick(0))?;
        b.settle(PhysTime(0), 1, &[change(G, G)])?;
        let mut phi = PhysTime(0);
        for (k, generation, j) in [(1507, 2, 0.), (4229, 3, G), (6901, 4, 0.)] {
            let limit = PhysTime::at(SvTick(k));
            loop {
                // Allow speculative negotiation to pass the next external breakpoint.
                let _ = b.negotiate(Some(SvTick(k + 3000)), generation - 1)?;
                match b.certify(phi, limit, generation - 1, &[0])? {
                    Certification::Pending => (),
                    Certification::Earliest(e) => phi = e[0].at,
                    Certification::Clear(_) => break,
                }
            }
            b.open(SvTick(k))?;
            b.invalidate(generation, &[SLOT])?;
            b.settle(limit, generation, &[change(G, j)])?;
            b.seal(SvTick(k), limit)?;
            phi = limit;
        }
        assert!(b.metrics().rollback_count > 0);
        Ok((
            b.event_hash(),
            b.committed_trajectory_hash(),
            b.voltage_at(phi, n)?.to_bits(),
            b.norton_port_charge(0, id)?.to_bits(),
        ))
    }
    let reference = run(1)?;
    assert_eq!(run(8)?, reference);
    assert_eq!(run(64)?, reference);
    Ok(())
}
#[test]
fn unbounded_search_checks_norton_deadband() -> Result<()> {
    let (mut b, _, _) = bridge(1e-9, 0.02, 8)?;
    b.open(SvTick(0))?;
    assert!(matches!(b.negotiate(None, 0)?, Certification::Clear(_)));
    b.settle(PhysTime(0), 1, &[change(G, G)])?;
    assert!(matches!(b.negotiate(None, 1)?, Certification::Earliest(_)));
    Ok(())
}

#[test]
fn nonlinear_cutset_jump_preserves_voltage_difference_and_terminal_charge() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    let n = b.node("n");
    b.ic(a, 1.);
    b.nonlinear_capacitor(NonlinearCapacitor::new(a, n, 2e-12, 1e-12));
    b.resistor(n, GROUND, 1.);
    let id = b.norton_port(a, 2.5, 0.01, 0.1)?;
    let sim = Simulator::new(b.build()?, Config::default(), vec![], false)?;
    let old = sim.accepted_charge().to_vec();
    let mut bridge = AnalogSolverBridge::new(sim, TICK, 8)?;
    bridge.bind_norton_port(0, SLOT, id, driver())?;
    let initial = bridge.open(SvTick(0))?;
    assert_eq!(initial[0].drive.value, AmsValue::norton(2.5, 2.5));
    let batch = bridge.settle(PhysTime(0), 1, &[change(1., 0.)])?;
    let sim = bridge.simulator();
    assert!((sim.voltage(a) - 0.5).abs() < 1e-12 && (sim.voltage(n) + 0.5).abs() < 1e-12);
    let AmsValue::Norton { g, j } = batch[0].drive.value else {
        panic!()
    };
    assert_eq!(g, 2.5);
    assert!((j / (g + 1.) - sim.voltage(a)).abs() < 1e-15);
    assert!(sim
        .accepted_charge()
        .iter()
        .zip(old)
        .all(|(v, old)| (v - old).abs() < 1e-24));
    assert!((sim.accepted_qdot()[a.0] + 0.5).abs() < 1e-12);
    assert_eq!(sim.norton_port_charge(id), 0.);
    Ok(())
}

#[test]
fn dense_relative_guard_finds_outward_and_return_crossings_in_one_step() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("v");
    b.resistor(n, GROUND, 1.);
    b.smooth_current(GROUND, n, |t| (1. + 4. * t * (1. - t), 4. - 8. * t));
    let id = b.norton_port(n, None, 0., 0.25)?;
    let sim = Simulator::new(
        b.build()?,
        Config {
            initial_step: 1.,
            max_step: 1.,
            adaptive: false,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let mut bridge = AnalogSolverBridge::new(sim, 1., 8)?;
    bridge.bind_norton_port(0, SLOT, id, driver())?;
    let initial = bridge.open(SvTick(0))?;
    assert_eq!(resolve(&initial[0], (0., 0.)), 1.);
    let mut phi = PhysTime(0);
    let mut values = vec![];
    while let Certification::Earliest(batch) =
        bridge.certify(phi, PhysTime::at(SvTick(1)), 0, &[0])?
    {
        for e in batch {
            assert!(e.at > phi);
            phi = e.at;
            let t = phi.diff_sec(PhysTime(0), 1.);
            let v = resolve(&e, (0., 0.));
            assert!((v - (1. + 4. * t * (1. - t))).abs() < 1e-14);
            values.push(v);
        }
    }
    let expected = [1.25, 1.5625, 1.953125, 1.46484375, 1.0986328125];
    assert_eq!(values.len(), expected.len());
    assert!(values
        .into_iter()
        .zip(expected)
        .all(|(v, w)| (v - w).abs() < 1e-14));
    assert_eq!(bridge.simulator().stats.accepted, 1);
    Ok(())
}

#[test]
fn builder_rejects_invalid_boundary_nodes_conductance_and_tolerances() {
    let mut b = CircuitBuilder::new();
    let n = b.node("v");
    for (node, g, abs, rel) in [
        (GROUND, G, 1., 1.),
        (Node(84), G, 0., 0.),
        (n, 0., 0., 0.),
        (n, f64::NAN, 0., 0.),
        (n, f64::INFINITY, 0., 0.),
        (n, G, -0.01, 0.),
        (n, G, 0., -1.),
        (n, G, f64::NAN, 0.),
        (n, G, 0., f64::INFINITY),
    ] {
        assert!(b.norton_port(node, g, abs, rel).is_err());
    }
}

#[test]
fn zero_deadband_is_rejected_at_registration() {
    let mut b = CircuitBuilder::new();
    let n = b.node("v");
    let error = b.norton_port(n, None, 0., 0.).unwrap_err();
    assert!(error.to_string().contains("deadband"));
}
