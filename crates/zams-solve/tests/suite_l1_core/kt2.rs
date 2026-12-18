#[path = "../reference/mod.rs"]
mod reference;
use std::time::Instant;
use zams_solve::{api::*, linear::Backend, *};

fn handle(i: usize) -> AmsDriverHandle {
    AmsDriverHandle {
        net: AmsSignalId(i),
        ordinal: 0,
    }
}
fn fixed(h: f64) -> Config {
    Config {
        initial_step: h,
        max_step: h,
        adaptive: false,
        ..Default::default()
    }
}
fn rail(n: usize, mode: Coupling, backend: Backend, h: f64) -> (Simulator, Node) {
    rail_cap(n, mode, backend, h, 4e-9 * n as f64 / 256.)
}
fn rail_cap(n: usize, mode: Coupling, backend: Backend, h: f64, cr: f64) -> (Simulator, Node) {
    let mut b = CircuitBuilder::new();
    let r = b.node("rail");
    b.ic(r, 1.);
    b.capacitor(r, GROUND, cr);
    for i in 0..n {
        let p = b.node(&format!("p{i}"));
        b.capacitor(p, GROUND, 1e-12);
        let mut d = SsL2e::new(r, p, GROUND, 50., mode);
        d.partition = (i / 64) as u32;
        d.drive(0., Logic::High, 6, 6);
        b.l2e(d);
    }
    let g = SsE2l::new(
        r,
        Threshold::Absolute {
            low: 0.95,
            high: 0.95,
        },
        0,
        0,
        handle(0),
    );
    let cfg = Config {
        backend,
        ..fixed(h)
    };
    (
        Simulator::new(b.build().unwrap(), cfg, vec![g], false).unwrap(),
        r,
    )
}
struct Score {
    v: f64,
    t: f64,
    q: f64,
    e: f64,
    interrupts: usize,
}
impl Score {
    fn pass(&self) -> bool {
        self.v <= 1e-4 && self.t <= 0.5 && self.q <= 1e-3 && self.e <= 1e-3 && self.interrupts == 1
    }
}
fn rail_run(n: usize, mode: Coupling, backend: Backend, h: f64) -> (Score, u64, u64) {
    rail_score(n, mode, backend, h, 4e-9 * n as f64 / 256.)
}
fn rail_score(n: usize, mode: Coupling, backend: Backend, h: f64, cr: f64) -> (Score, u64, u64) {
    let clock = Instant::now();
    let (s, r) = rail_cap(n, mode, backend.clone(), h, cr);
    let mut sim = s;
    let mut events = sim.advance(160e-12).unwrap();
    // After the threshold measurement, allow the LTE controller to relax into DC.
    sim.config.max_step = 50e-12;
    sim.config.adaptive = true;
    sim.config.rtol = 2e-5;
    events.extend(sim.advance(1e-9).unwrap());

    let cp = n as f64 * 1e-12;
    let vf = cr / (cr + cp);
    let tau = 50e-12 * vf;
    let crossing = -tau * ((0.95 - vf) / (1. - vf)).ln();
    let vref = vf + (1. - vf) * (-1e-9 / tau).exp();
    let qref = cp * vf * (1. - (-1e-9 / tau).exp());
    let eref = 0.5 * cp * vf * (1. - (-2e-9 / tau).exp());
    let q: f64 = sim.reports.values().map(|p| p.charge).sum();
    let energy: f64 = sim.reports.values().map(|p| p.dissipation).sum();
    let e_time = events.first().map_or(f64::INFINITY, |e| e.time * 1e12);
    let score = Score {
        v: (sim.voltage(r) - vref).abs(),
        t: (e_time - crossing * 1e12).abs(),
        q: (q / qref - 1.).abs(),
        e: (energy / eref - 1.).abs(),
        interrupts: events.len(),
    };
    let mut event_hash = FNV_OFFSET;
    for (i, e) in events.iter().enumerate() {
        assert_eq!(e.value, Logic::Low);
        event_hash = hash_event(
            event_hash,
            &AmsBoundaryEvent {
                at: PhysTime::from_sec(e.time, 1e-9).unwrap(),
                part: e.part,
                slot: e.slot,
                driver: e.driver,
                seq: i as u64 + 1,
                generation: 0,
                drive: AmsDrive {
                    value: e.value.value(),
                    s0: 6,
                    s1: 6,
                },
            },
        )
    }
    let m = sim.stats.last_linear;
    println!("rail N={n} {mode:?} {backend:?} h={:.1}ps V={:.12} Verr={:.9e}V cross={e_time:.9}ps terr={:.9e}ps Q={:.9}pC Qrel={:.9e} E={:.9}pJ Erel={:.9e} interrupts={} gamma={} rail_row_nnz={} nnz={} factors={} assembly={:?} rail_solve={:?} wait={:?} wall={:?} steps={} trajectory={:016x} events={event_hash:016x}",h*1e12,sim.voltage(r),score.v,score.t,q*1e12,score.q,energy*1e12,score.e,score.interrupts,m.gamma_dim,m.rail_row_nnz,m.structural_nnz,m.factor_nnz,m.assembly,m.rail_solve,m.worker_wait,clock.elapsed(),sim.stats.accepted,sim.trajectory_hash);
    if mode == Coupling::Sense {
        assert!(!score.pass());
        assert_eq!(sim.voltage(r), 1.);
        assert_eq!(score.interrupts, 0);
        assert!(q > 0.)
    } else {
        assert!(score.pass());
        if matches!(backend, Backend::Schur { .. }) {
            assert_eq!(m.gamma_dim, 1);
            if mode == Coupling::Pin4 {
                assert_eq!(m.structural_nnz, 3 * n + 1);
                assert_eq!(m.rail_row_nnz, n + 1);
            } else {
                assert_eq!(m.rail_row_nnz, 1 + n.div_ceil(64));
                assert!(m.rail_row_nnz < n);
                assert!(!m.sparse_fallback);
                assert!(score.v <= 1e-11);
                if h == 2e-12 {
                    assert!(
                        sim.stats.accepted <= 140,
                        "derived currents throttled the mesh"
                    );
                }
            }
            let c = sim.conservation_stats;
            println!("conservation N={n} {mode:?} {c:?}");
            assert!(c.intervals >= 2 * sim.stats.accepted);
            assert!(
                c.r_v < 1e-12 && c.r_i < 1e-12 && c.r_q < 1e-23 && c.r_e < 1e-23,
                "{c:?}"
            );
        }
    }
    (score, sim.trajectory_hash, event_hash)
}
fn schur(workers: usize) -> Backend {
    Backend::Schur {
        border: vec![0],
        num_workers: workers,
    }
}
#[test]
fn kt2_1_isolated_rail() {
    for n in [256, 4096] {
        for mode in [Coupling::Pin4, Coupling::Lumped] {
            let (_, h, e) = rail_run(n, mode, schur(1), 2e-12);
            for workers in [2, 4] {
                let (_, hw, ew) = rail_run(n, mode, schur(workers), 2e-12);
                assert_eq!((h, e), (hw, ew));
            }
        }
    }
    for mode in [Coupling::Pin4, Coupling::Lumped] {
        let (_, h, e) = rail_score(4096, mode, schur(1), 1e-12, 4e-9);
        for workers in [2, 4] {
            let (_, hw, ew) = rail_score(4096, mode, schur(workers), 1e-12, 4e-9);
            assert_eq!((hw, ew), (h, e));
        }
    }
    rail_run(256, Coupling::Sense, schur(1), 2e-12);
    rail_run(256, Coupling::Pin4, Backend::Sparse, 2e-12);
    let mut previous = f64::INFINITY;
    for h in [4e-12, 2e-12, 1e-12] {
        let (s, _, _) = rail_run(256, Coupling::Pin4, schur(1), h);
        assert!(previous / s.t >= 3.5, "error ratio {}", previous / s.t);
        previous = s.t
    }
}

#[test]
fn kt2_2_rc_crossing() {
    let c = parse_netlist("V1 in 0 1\nR1 in out 1k\nC1 out 0 1p\n.ic v(out)=0").unwrap();
    let p = c.node("out").unwrap();
    let g = SsE2l::new(
        p,
        Threshold::Absolute {
            low: 0.5,
            high: 0.5,
        },
        0,
        0,
        handle(0),
    );
    let mut s = Simulator::new(
        c,
        Config {
            initial_step: 7.3e-12,
            max_step: 13e-12,
            rtol: 1e-7,
            atol: 1e-9,
            adaptive: true,
            ..Config::default()
        },
        vec![g],
        false,
    )
    .unwrap();
    let e = s.advance(1e-9).unwrap();
    assert_eq!(e.len(), 1);
    let rel = (e[0].time / (1e-9 * 2f64.ln()) - 1.).abs();
    println!(
        "RC crossing={:.12}ps rel={rel:.9e} steps={} min={:.9}ps",
        e[0].time * 1e12,
        s.stats.accepted,
        s.stats.min_accepted * 1e12
    );
    assert!(rel < 1e-5);
    assert!(s.stats.min_accepted > 1e-14 && s.stats.accepted < 2000);
}

#[test]
fn kt2_3_jump() {
    let mut circuit =
        parse_netlist("C1 a 0 3p\nC2 b 0 2p\nR1 b middle 200\nR2 middle 0 100\n.ic v(a)=1")
            .unwrap();
    let (a, b, m) = (
        circuit.node("a").unwrap(),
        circuit.node("b").unwrap(),
        circuit.node("middle").unwrap(),
    );
    let old = circuit.initial();
    let q = circuit.charges(&old).unwrap().iter().sum::<f64>();
    let x = circuit
        .close_contact_at_jump(0., a, b, &old, &Backend::Auto)
        .unwrap();
    let residual = circuit.charges(&x).unwrap().iter().sum::<f64>() - q;
    println!(
        "jump Vshared={:.15} Vdivider={:.15} deltaQ={residual:.9e}C",
        x[a.0], x[m.0]
    );
    assert_eq!(x[a.0], x[b.0]);
    assert!((x[a.0] - 0.6).abs() < 1e-15 && (x[m.0] - 0.2).abs() < 1e-15 && residual.abs() < 1e-26);
    // Finite Ron carries no impulse: each capacitor keeps its individual charge.
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    let z = b.node("z");
    b.capacitor(a, GROUND, 3e-12);
    b.capacitor(z, GROUND, 2e-12);
    let k = b.switch(Switch {
        p: a,
        n: z,
        control: None,
        ron: 1.,
        roff: 1e12,
        threshold: 0.,
        hysteresis: 0.,
        on: false,
    });
    let mut c = b.build().unwrap();
    c.switch_mut(k).on = true;
    assert_eq!(
        c.solve_consistent_ic_at_jump(0., &[1., 0.], &Backend::Auto)
            .unwrap(),
        vec![1., 0.]
    );
}
#[test]
fn kt2_4_lc_ringing() {
    let mut b = CircuitBuilder::new();
    let p = b.node("tank");
    b.capacitor(p, GROUND, 1e-9);
    let l = b.inductor(p, GROUND, 1e-9);
    b.ic(p, 1.);
    let c = b.build().unwrap();
    let mut amplitude = vec![];
    for method in [Method::Trapezoidal, Method::BackwardEuler] {
        let mut s = Simulator::new(
            c.clone(),
            Config {
                method,
                ..fixed(0.05e-9)
            },
            vec![],
            false,
        )
        .unwrap();
        s.advance(20. * std::f64::consts::TAU * 1e-9).unwrap();
        let a = s.voltage(p).hypot(s.voltage(l));
        amplitude.push(a);
        println!(
            "LC {method:?} amplitude={a:.15} damping_steps={}",
            s.stats.damping_steps
        );
        assert_eq!(s.stats.damping_steps, 0)
    }
    assert!((amplitude[0] - 1.).abs() < 1e-10 && amplitude[1] < 0.06);
    let mut b = CircuitBuilder::new();
    let n = b.node("n");
    b.ic(n, 1.);
    b.capacitor(n, GROUND, 1e-12);
    let i = b.switch(Switch {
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
        b.build().unwrap(),
        Config {
            method: Method::Trapezoidal,
            ..fixed(1e-9)
        },
        vec![],
        false,
    )
    .unwrap();
    s.circuit.switch_mut(i).on = true;
    s.jump().unwrap();
    s.advance(12e-9).unwrap();
    println!(
        "stiff switched RC residual={:.12e}V damping_steps={}",
        s.voltage(n),
        s.stats.damping_steps
    );
    assert!(s.stats.damping_steps >= 3 && s.voltage(n).abs() < 1e-6)
}

fn bit(slot: u32, high: bool) -> BoundaryChange {
    BoundaryChange {
        slot,
        value: if high {
            AmsValue::scalar_1()
        } else {
            AmsValue::scalar_0()
        },
        strength: vec![(6, 6)],
        forced_bits: vec![],
    }
}
fn rollback_run(workers: usize, speculate: bool) -> (u64, u64, f64) {
    let (mut s, _) = rail(32, Coupling::Pin4, schur(workers), 2e-12);
    let mut pad = cross(
        Node(1),
        Threshold::Absolute {
            low: 0.60,
            high: 0.80,
        },
        0,
        2,
        handle(2),
    );
    pad.initialize(&s.x);
    s.guards.push(pad);
    let mut b = AnalogSolverBridge::new(s, 1e-10, 1024).unwrap();
    for i in 0..32 {
        b.bind_input(1, i).unwrap()
    }
    let zero = PhysTime(0);
    let upper = PhysTime::slot_upper_bound(SvTick(0)).unwrap();
    assert!(b.open(SvTick(0)).unwrap().is_empty());
    b.settle(zero, 0, &[]).unwrap();
    assert!(
        matches!(b.certify(zero,upper,0,&[0,9]).unwrap(),Certification::Clear(p) if p.len()==2 && p.iter().all(|p|p.through==upper&&p.published_seq==0))
    );
    b.seal(SvTick(0), zero).unwrap();
    let d = Some(SvTick(3));
    let preview = match b.negotiate(d, 0).unwrap() {
        Certification::Earliest(e) => e,
        _ => panic!("UVLO not scheduled"),
    };
    assert_eq!(preview.len(), 1);
    assert_eq!(preview[0].seq, 1);
    let opened = b.open(SvTick(1)).unwrap();
    assert_eq!(opened[0], preview[0]);
    assert_eq!((opened.len(), opened[1].seq), (2, 2));
    let phi = PhysTime::at(SvTick(1));
    assert!(b.settle(phi, 0, &[]).unwrap().is_empty());
    let upper = PhysTime::slot_upper_bound(SvTick(1)).unwrap();
    if speculate {
        assert!(
            matches!(b.certify(phi,upper,0,&[0,9]).unwrap(),Certification::Clear(p) if p[0].published_seq==2)
        );
        assert!(b.simulator().time > 1e-10);
        b.invalidate(1, &[1]).unwrap();
        assert!((1e-10..1.03e-10).contains(&b.simulator().time));
    }
    assert!(b.settle(phi, 1, &[bit(1, false)]).unwrap().is_empty());
    let falling = match b.certify(phi, upper, 1, &[0, 9]).unwrap() {
        Certification::Earliest(e) => e,
        _ => panic!("expected pad discharge"),
    };
    assert_eq!(falling.len(), 1);
    assert_eq!(
        (falling[0].slot, falling[0].generation, falling[0].seq),
        (2, 1, 1)
    );
    let mut phi = falling[0].at;
    assert!(b.settle(phi, 1, &[]).unwrap().is_empty());
    // Invalidate a second time, now at a dense-output root inside a DAE step.
    if speculate {
        assert!(
            matches!(b.certify(phi,upper,1,&[0,9]).unwrap(),Certification::Clear(p) if p[0].published_seq==1)
        );
        b.invalidate(2, &[1]).unwrap();
    }
    assert!(b.settle(phi, 2, &[bit(1, true)]).unwrap().is_empty());
    loop {
        match b.certify(phi, upper, 2, &[0, 9]).unwrap() {
            Certification::Earliest(e) => {
                phi = e[0].at;
                assert_eq!(e[0].generation, 2);
                assert!(b.settle(phi, 2, &[]).unwrap().is_empty())
            }
            Certification::Clear(p) => {
                assert_eq!(p[1].published_seq, 0);
                break;
            }
            _ => unreachable!(),
        }
    }
    b.seal(SvTick(1), phi).unwrap();
    assert_eq!(b.pinned_time(), phi);
    (
        b.committed_trajectory_hash(),
        b.event_hash(),
        b.voltage_at(phi, Node(0)).unwrap(),
    )
}
#[test]
fn kt2_5_rollback_protocol() {
    let reference = rollback_run(1, false);
    for workers in [1, 2] {
        for spec in [false, true] {
            let r = rollback_run(workers, spec);
            println!("rollback workers={workers} speculative={spec} trajectory={:016x} events={:016x} rail={:.12}",r.0,r.1,r.2);
            assert_eq!(reference, r)
        }
    }
    let (s, _) = rail(2, Coupling::Pin4, schur(1), 2e-12);
    let mut b = AnalogSolverBridge::new(s, 1e-9, 3).unwrap();
    b.open(SvTick(0)).unwrap();
    assert!(matches!(
        b.certify(PhysTime(0), PhysTime::at(SvTick(1)), 0, &[0])
            .unwrap(),
        Certification::Earliest(_)
    ));
    assert!(b.history_len() <= 3);
    assert_eq!(b.pinned_time(), PhysTime(0));
    b.invalidate(1, &[1]).unwrap();
}

#[test]
fn kt2_6_sar_ldo() {
    const UNIT: f64 = 2e-15;
    const C_LDO: f64 = 100e-12;
    const R_LDO: f64 = 10.;
    const TICK: f64 = 20e-9;

    let mut max_q = 0f64;
    let mut max_droop = 0f64;
    let mut max_dac = 0f64;
    let mut max_transient = 0f64;
    for input in [0.50, 128.01, 511.90, 512.10, 1023.50] {
        let vin = input / 1024.;
        let mut b = CircuitBuilder::new();
        let ideal = b.node("source");
        let rail = b.node("ldo");
        let feed = b.node("feed");
        b.resistor(rail, feed, 1.);
        let top = b.node("comparator");
        b.voltage(ideal, GROUND, Source::Dc(1.));
        b.resistor(ideal, rail, R_LDO);
        b.capacitor(rail, GROUND, C_LDO);
        b.ic(rail, 1.);
        b.capacitor(top, GROUND, UNIT);
        let mut ids = vec![];
        for j in 0..10 {
            let bottom = b.node(&format!("bottom{j}"));
            b.capacitor(top, bottom, UNIT * f64::from(1 << j));
            let gate = b.node(&format!("select{j}"));
            b.resistor(gate, GROUND, 1e5);
            let mut driver = SsL2e::new(ideal, gate, GROUND, 50., Coupling::Pin4);
            driver.drive(0., Logic::Low, 6, 6);
            ids.push(b.l2e(driver));
            for (term, control, threshold) in
                [(feed, (gate, GROUND), 0.5), (GROUND, (GROUND, gate), -0.5)]
            {
                b.switch(Switch {
                    p: bottom,
                    n: term,
                    control: Some(control),
                    ron: 50.,
                    roff: 1e14,
                    threshold,
                    hysteresis: 0.,
                    on: false,
                });
            }
        }
        let g = SsE2l::new(
            top,
            Threshold::Absolute {
                low: vin,
                high: vin,
            },
            7,
            10,
            handle(10),
        );
        let cfg = Config {
            initial_step: 2e-12,
            max_step: 0.8e-9,
            rtol: 2e-5,
            atol: 2e-8,
            ..Config::default()
        };
        let mut sim = Simulator::new(b.build().unwrap(), cfg, vec![g], false).unwrap();
        sim.current_probes
            .push(CurrentProbe::new(ideal, rail, 1. / R_LDO));
        sim.current_probes.push(CurrentProbe::new(rail, feed, 1.));
        let mut bridge = AnalogSolverBridge::new(sim, TICK, 4096).unwrap();
        for (slot, &id) in ids.iter().enumerate() {
            bridge.bind_input(slot as u32, id).unwrap()
        }
        let mut code = 0;
        let mut driven = 0;
        let mut high = false;
        let mut generation = 0;
        let mut exact = [0.; 11];
        exact[10] = 1.;
        let observe = |events: Vec<AmsBoundaryEvent>, high: &mut bool| {
            for e in events {
                assert_eq!(e.part, 7);
                *high = e.drive.value == AmsValue::scalar_1()
            }
        };
        for round in 0..=10 {
            let k = SvTick(round);
            let mut phi = PhysTime::at(k);
            let upper = PhysTime::slot_upper_bound(k).unwrap();
            observe(bridge.open(k).unwrap(), &mut high);
            let trial = if round < 10 {
                code | (1 << (9 - round))
            } else {
                code
            };
            let changes: Vec<_> = (0..10)
                .filter(|&j| (driven ^ trial) & (1 << j) != 0)
                .map(|j| bit(j, trial & (1 << j) != 0))
                .collect();
            if !changes.is_empty() {
                generation += 1
            }
            observe(bridge.settle(phi, generation, &changes).unwrap(), &mut high);
            driven = trial;
            let probe = PhysTime(phi.0 + PhysTime::from_sec(25e-12, TICK).unwrap().0);
            loop {
                match bridge.certify(phi, probe, generation, &[7]).unwrap() {
                    Certification::Clear(_) => break,
                    Certification::Earliest(e) => {
                        phi = e[0].at;
                        observe(e, &mut high);
                        observe(bridge.settle(phi, generation, &[]).unwrap(), &mut high)
                    }
                    _ => unreachable!(),
                }
            }
            let probe_ref = reference::advance(exact, trial, 25e-12, UNIT, C_LDO, R_LDO);
            max_transient = max_transient.max(
                (bridge.voltage_at(probe, top).unwrap() * 1024. - reference::dac_lsb(&probe_ref))
                    .abs(),
            );
            max_transient = max_transient
                .max((bridge.voltage_at(probe, rail).unwrap() - probe_ref[10]).abs() * 1024.);

            loop {
                match bridge.certify(phi, upper, generation, &[7]).unwrap() {
                    Certification::Clear(p) => {
                        assert_eq!(p[0].through, upper);
                        break;
                    }
                    Certification::Earliest(e) => {
                        phi = e[0].at;
                        observe(e, &mut high);
                        observe(bridge.settle(phi, generation, &[]).unwrap(), &mut high)
                    }
                    _ => unreachable!(),
                }
            }
            let sim = bridge.simulator();
            let decision_ref = reference::advance(exact, trial, TICK / 2., UNIT, C_LDO, R_LDO);
            exact = reference::advance(decision_ref, trial, TICK / 2., UNIT, C_LDO, R_LDO);
            let dac = bridge.voltage_at(upper, top).unwrap();
            max_transient =
                max_transient.max((dac * 1024. - reference::dac_lsb(&decision_ref)).abs());
            max_dac = max_dac.max((dac * 1024. - reference::dac_lsb(&decision_ref)).abs());
            let meter = &sim.current_probes[0];
            let qload = sim.current_probes[1].charge;
            max_droop = max_droop.max(1. - meter.min_n);
            max_q = max_q.max((C_LDO * (sim.voltage(rail) - 1.) + qload - meter.charge).abs());
            assert_eq!(high, reference::dac_lsb(&decision_ref) >= input);
            if round < 10 && !high {
                code = trial
            }
            bridge.seal(k, phi).unwrap();
        }
        assert!((1. - bridge.simulator().current_probes[0].min_n) * 1e3 > 4.);
        println!("SAR input={input:.2} LSB code={code}");
        assert_eq!(code, input.floor() as i32);
    }
    println!("SAR max_DAC={max_dac:.9e} LSB max_transient_reference={max_transient:.9e} LSB peak_droop={:.9}mV max_charge_residual={max_q:.9e}C",max_droop*1e3);
    assert!(max_transient < 0.25 && max_dac < 0.25 && max_q < 1e-20 && max_droop * 1e3 > 4.)
}
