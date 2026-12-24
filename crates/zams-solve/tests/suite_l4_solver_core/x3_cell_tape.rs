use zams_solve::{
    adjoint::{CellError, CellTape, Event, ParamSpec},
    *,
};

#[path = "../support/osdi_dir.rs"]
mod osdi_dir;

fn fixed(method: Method, h: f64) -> Config {
    Config {
        method,
        adaptive: false,
        initial_step: h,
        max_step: h,
        ..Default::default()
    }
}

fn switch(p: Node, n: Node, control: Option<(Node, Node)>, threshold: f64) -> Switch {
    Switch {
        p,
        n,
        control,
        threshold,
        hysteresis: 0.,
        ron: 500.,
        roff: 2e4,
        on: false,
    }
}

fn floating(method: Method, ic: f64, native: Option<f64>) -> (Simulator, usize, Node) {
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    let btm = b.node("b");
    b.ic(a, ic);
    b.capacitor(a, btm, 1e-12);
    b.resistor(a, GROUND, 1e4);
    if let Some(r) = native {
        b.current(GROUND, btm, Source::Dc(8e-5));
        unsafe {
            b.load_osdi_library(osdi_dir::osdi_dir().join("osdi/resistor.osdi"))
                .unwrap();
        }
        b.add_osdi_instance("va_res", &[], &[], &[("r".into(), r)], &[btm, GROUND], 27.)
            .unwrap();
    } else {
        b.resistor(btm, GROUND, 3000.);
    }
    b.current(GROUND, a, Source::Dc(1e-4));
    let sw = b.switch(switch(btm, GROUND, None, 0.));
    (
        Simulator::new(
            b.build().unwrap(),
            fixed(method, 50e-12),
            vec![],
            native.is_some(),
        )
        .unwrap(),
        sw,
        btm,
    )
}

fn clock_times() -> Vec<f64> {
    (1..=11).map(|i| i as f64 * 250e-12).collect()
}

fn forward(mut s: Simulator, clocks: &[f64], sw: usize, node: Node) -> (Vec<f64>, f64) {
    let start = s.x.to_vec();
    for (tick, &t) in clocks.iter().enumerate() {
        s.advance(t).unwrap();
        let seed = s.jump_seed().unwrap();
        s.circuit.switch_mut(sw).on = tick % 2 == 0;
        s.jump_from(&seed).unwrap();
    }
    (start, s.voltage(node))
}

#[test]
fn floating_capacitor_eleven_clock_projections_match_fd() {
    let clocks = clock_times();
    for method in [
        Method::BackwardEuler,
        Method::SpiceTrap,
        Method::Gear2,
        Method::Trapezoidal,
        Method::TrBdf2,
    ] {
        let (mut sim, sw, node) = floating(method, 0.25, None);
        let tape = CellTape::record(&mut sim, *clocks.last().unwrap(), &clocks, |i, _| {
            vec![(sw, i % 2 == 0)]
        })
        .unwrap();
        assert_eq!(tape.path().events.len(), 11);
        let mut obj = vec![0.; sim.x.len()];
        obj[node.0] = 1.;
        let grad = tape.backward(&obj, tape.path()).unwrap();
        let run = |ic| {
            let (s, i, n) = floating(method, ic, None);
            forward(s, &clocks, i, n)
        };
        let (xp, yp) = run(0.25 + 1e-5);
        let (xm, ym) = run(0.25 - 1e-5);
        let adj: f64 = grad
            .iter()
            .zip(xp.iter().zip(xm))
            .map(|(a, (p, m))| a * (p - m) / 2e-5)
            .sum();
        let fd = (yp - ym) / 2e-5;
        println!(
            "{method:?} eleven-clock initial-state FD {fd:e}, relative error {:e}",
            (adj / fd - 1.).abs()
        );
        assert!(fd.abs() > 1e-4 && (adj / fd - 1.).abs() <= 1e-3);
    }
}

#[test]
#[ignore = "requires the archived OpenVAF resistor"]
fn clock_parameter_gradient_includes_dc_and_summed_kcl() {
    let clocks = clock_times();
    let run = |r| {
        let (s, i, n) = floating(Method::TrBdf2, 0., Some(r));
        forward(s, &clocks, i, n).1
    };
    let (mut sim, sw, node) = floating(Method::TrBdf2, 0., Some(3000.));
    let tape = CellTape::record(&mut sim, *clocks.last().unwrap(), &clocks, |i, _| {
        vec![(sw, i % 2 == 0)]
    })
    .unwrap();
    let mut obj = vec![0.; sim.x.len()];
    obj[node.0] = 1.;
    let adj = tape
        .param_gradient(
            &obj,
            &[ParamSpec {
                instance: 0,
                name: "r".into(),
                step: 0.01,
            }],
            1,
            tape.path(),
        )
        .unwrap()[0];
    let fd = (run(3000.1) - run(2999.9)) / 0.2;
    println!(
        "resistance adjoint {adj:e}, FD {fd:e}, relative error {:e}",
        (adj / fd - 1.).abs()
    );
    assert!(fd.abs() > 1e-10 && (adj / fd - 1.).abs() <= 1e-3);
}

fn guarded(ic: f64, method: Method, atol: f64) -> (Simulator, Node, Node) {
    let mut b = CircuitBuilder::new();
    let gate = b.node("gate");
    let out = b.node("out");
    b.ic(gate, ic);
    b.capacitor(gate, GROUND, 1e-12);
    b.current(GROUND, gate, Source::Dc(1e-4));
    b.capacitor(out, GROUND, 1e-12);
    b.current(GROUND, out, Source::Dc(1e-4));
    b.switch(switch(out, GROUND, Some((gate, GROUND)), 0.153));
    let cfg = Config {
        atol,
        ..fixed(method, 100e-12)
    };
    (
        Simulator::new(b.build().unwrap(), cfg, vec![], false).unwrap(),
        gate,
        out,
    )
}

#[test]
fn moving_guard_bordered_solve_matches_perturbed_landing() {
    let stop = 2.487e-9;
    for method in [Method::BackwardEuler, Method::Gear2, Method::TrBdf2] {
        let (mut sim, gate, out) = guarded(0.021, method, 1e-9);
        let tape = CellTape::record(&mut sim, stop, &[], |_, _| vec![]).unwrap();
        assert!(matches!(
            tape.path().events.as_slice(),
            [Event::Guard {
                level: Logic::High,
                ..
            }]
        ));
        let mut obj = vec![0.; sim.x.len()];
        obj[out.0] = 1.;
        let grad = tape.backward(&obj, tape.path()).unwrap();
        let run = |ic| {
            let (mut sim, _, out) = guarded(ic, method, 1e-9);
            sim.advance(stop).unwrap();
            sim.voltage(out)
        };
        let fd = (run(0.02101) - run(0.02099)) / 2e-5;
        println!(
            "{method:?} moving guard adjoint {:e}, FD {fd:e}",
            grad[gate.0]
        );
        assert!(fd.abs() > 0.01 && (grad[gate.0] / fd - 1.).abs() < 1e-3);
    }
}

#[test]
fn failed_paths_and_grazing_never_return_a_gradient() {
    let (mut sim, _, _) = guarded(0.021, Method::BackwardEuler, 1e-2);
    let tape = CellTape::record(&mut sim, 2.487e-9, &[], |_, _| vec![]).unwrap();
    let mut absent = tape.path().clone();
    absent.events.clear();
    assert_eq!(
        tape.backward(&vec![0.; sim.x.len()], &absent),
        Err(CellError::PathChanged(0))
    );
    assert_eq!(
        tape.backward(&vec![0.; sim.x.len()], tape.path()),
        Err(CellError::Grazing(0))
    );
}

#[test]
fn decision_word_is_compared_on_replay() {
    let run = |ic| {
        let (mut sim, sw, node) = floating(Method::BackwardEuler, ic, None);
        CellTape::record(&mut sim, 1e-9, &[1e-10], |_, s| {
            vec![(sw, s.voltage(node) > 0.)]
        })
        .unwrap()
    };
    let nominal = run(0.25);
    for i in 0..100 {
        let shift = f64::from(i) * 1e-4;
        assert_eq!(run(0.26 + shift).check_path(nominal.path()), Ok(()));
        assert_eq!(
            run(2. + shift).check_path(nominal.path()),
            Err(CellError::PathChanged(0))
        );
    }
}

#[test]
fn guard_time_moves_transition_breakpoints_and_ramp() {
    let build = |ic| {
        let mut b = CircuitBuilder::new();
        let gate = b.node("gate");
        let ramp = b.node("ramp");
        let out = b.node("out");
        b.ic(gate, ic);
        b.capacitor(gate, GROUND, 1e-12);
        b.current(GROUND, gate, Source::Dc(1e-4));
        b.capacitor(out, GROUND, 1e-12);
        b.resistor(ramp, out, 1000.);
        let id = b
            .transition_voltage(ramp, GROUND, 0., 0.13e-9, 0.41e-9, 0.41e-9)
            .unwrap();
        let driver = api::AmsDriverHandle {
            net: api::AmsSignalId(0),
            ordinal: 0,
        };
        let mut g = cross(
            gate,
            Threshold::Absolute {
                low: 0.153,
                high: 0.153,
            },
            0,
            0,
            driver,
        )
        .vams_event(vams::EventKind::Rising, 0.)
        .unwrap();
        g.drive_transition(id, 1.).unwrap();
        (
            Simulator::new(
                b.build().unwrap(),
                fixed(Method::BackwardEuler, 1e-10),
                vec![g],
                false,
            )
            .unwrap(),
            gate,
            out,
        )
    };
    for stop in [1.763e-9, 2.37e-9] {
        let (mut s, gate, out) = build(0.021);
        let t = CellTape::record(&mut s, stop, &[], |_, _| vec![]).unwrap();
        assert!(matches!(
            t.path().events.as_slice(),
            [Event::Guard {
                level: Logic::High,
                ..
            }]
        ));
        let mut obj = vec![0.; s.x.len()];
        obj[out.0] = 1.;
        let adj = t.backward(&obj, t.path()).unwrap()[gate.0];
        let run = |ic| {
            let (mut s, _, out) = build(ic);
            s.advance(stop).unwrap();
            s.voltage(out)
        };
        let fd = (run(0.02101) - run(0.02099)) / 2e-5;
        println!("guard-driven ramp adjoint {adj:e}, FD {fd:e}");
        assert!(fd.abs() > 1e-3 && (adj / fd - 1.).abs() <= 1e-3);
    }
}

#[cfg(target_os = "linux")]
#[test]
#[ignore = "long-mesh Linux VmHWM gate, run in release mode"]
fn ten_bit_switched_capacitor_memory_gate() {
    let mut b = CircuitBuilder::new();
    let top = b.node("dac");
    let vref = b.node("ref");
    let sample = b.node("hold");
    b.voltage(vref, GROUND, Source::Dc(1.));
    b.capacitor(sample, GROUND, 1e-12);
    b.resistor(sample, GROUND, 1e12);
    b.ic(sample, 0.63);
    b.resistor(top, GROUND, 1e12);
    b.capacitor(top, GROUND, 1e-15);
    let mut drives = vec![];
    for bit in (0..10).rev() {
        let plate = b.node(&format!("plate{bit}"));
        b.capacitor(top, plate, 1e-15 * f64::from(1 << bit));
        let mut sw = switch(plate, vref, None, 0.);
        sw.ron = 50.;
        sw.roff = 1e10;
        let high = b.switch(sw.clone());
        sw.n = GROUND;
        sw.on = true;
        let low = b.switch(sw);
        drives.push((high, low));
    }
    let h = 2f64.powi(-40);
    let period = 2048. * h;
    let clocks: Vec<_> = (1..=10).map(|i| f64::from(i) * period).collect();
    let mut sim =
        Simulator::new(b.build().unwrap(), fixed(Method::TrBdf2, h), vec![], false).unwrap();
    let t = CellTape::record(&mut sim, 11. * period, &clocks, |i, s| {
        let mut action = vec![];
        if i > 0 {
            let (high, low) = drives[i - 1];
            let keep = s.voltage(sample) > s.voltage(top);
            action.extend([(high, keep), (low, !keep)]);
        }
        let (high, low) = drives[i];
        action.extend([(high, true), (low, false)]);
        action
    })
    .unwrap();
    assert_eq!(t.path().events.len(), 10);
    assert_eq!(sim.stats.accepted, 11 * 2048);
    let mut obj = vec![0.; sim.x.len()];
    obj[sample.0] = 1.;
    obj[top.0] = -1.;
    let grad = t.backward(&obj, t.path()).unwrap();
    assert!(grad[sample.0] > 0.99 && grad[top.0].abs() > 0.1);
    let status = std::fs::read_to_string("/proc/self/status").unwrap();
    let kib: usize = status
        .lines()
        .find_map(|l| l.strip_prefix("VmHWM:"))
        .unwrap()
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap();
    println!(
        "ten-bit SAR, {} TR-BDF2 stages, VmHWM {kib} KiB",
        2 * sim.stats.accepted
    );
    assert!(kib <= 1024 * 1024);
}

#[test]
fn simultaneous_controlled_switches_have_no_ordered_derivative() {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1000.);
    // Equal ramp trajectories on independent controls are distinct surfaces.
    // Two contacts wired to one gate now share one landing derivative.
    for name in ["gate_a", "gate_b"] {
        let gate = b.node(name);
        b.capacitor(gate, GROUND, 1e-12);
        b.current(GROUND, gate, Source::Dc(1e-4));
        b.switch(switch(out, GROUND, Some((gate, GROUND)), 0.153));
    }
    let mut sim = Simulator::new(
        b.build().unwrap(),
        fixed(Method::BackwardEuler, 1e-10),
        vec![],
        false,
    )
    .unwrap();
    assert!(matches!(
        CellTape::record(&mut sim, 2.1e-9, &[], |_, _| vec![]),
        Err(CellError::PathChanged(_))
    ));
}

#[test]
fn tangential_guard_without_a_publication_is_grazing() {
    let mut b = CircuitBuilder::new();
    let gate = b.node("gate");
    let out = b.node("out");
    // x(t) = 2t - t^2 touches 1 V at the midpoint of the accepted step.
    b.capacitor(gate, GROUND, 1.);
    b.smooth_current(GROUND, gate, |t| (2. - 2. * t, -2.));
    b.resistor(out, GROUND, 1.);
    b.switch(switch(out, GROUND, Some((gate, GROUND)), 1.));
    let mut sim = Simulator::new(
        b.build().unwrap(),
        fixed(Method::Trapezoidal, 2.),
        vec![],
        false,
    )
    .unwrap();
    assert!(matches!(
        CellTape::record(&mut sim, 2., &[], |_, _| vec![]),
        Err(CellError::Grazing(0))
    ));
}

#[test]
#[ignore = "requires the archived PSP103 OSDI library"]
fn psp103_clock_threshold_sensitivity() {
    let build = |delvto| {
        let mut b = CircuitBuilder::new();
        unsafe {
            b.load_osdi_library(osdi_dir::osdi_dir().join("osdi/psp103.osdi"))
                .unwrap();
        }
        let d = b.node("d");
        let g = b.node("g");
        b.current(GROUND, d, Source::Dc(0.5e-3));
        b.resistor(d, GROUND, 2000.);
        b.current(GROUND, g, Source::Dc(0.7e-3));
        b.resistor(g, GROUND, 1000.);
        b.add_osdi_instance(
            "PSP103VA",
            &[],
            &[],
            &[
                ("w".into(), 1e-6),
                ("l".into(), 0.13e-6),
                ("delvto".into(), delvto),
            ],
            &[d, g, GROUND, GROUND],
            27.,
        )
        .unwrap();
        b.capacitor(d, GROUND, 1e-12);
        let sw = b.switch(switch(d, GROUND, None, 0.));
        (
            Simulator::new(
                b.build().unwrap(),
                fixed(Method::BackwardEuler, 50e-12),
                vec![],
                true,
            )
            .unwrap(),
            sw,
            d,
        )
    };
    let clocks = clock_times();
    let (mut sim, sw, node) = build(0.);
    let tape = CellTape::record(&mut sim, *clocks.last().unwrap(), &clocks, |i, _| {
        vec![(sw, i % 2 == 0)]
    })
    .unwrap();
    let mut obj = vec![0.; sim.x.len()];
    obj[node.0] = 1.;
    let grad = tape
        .param_gradient(
            &obj,
            &[ParamSpec {
                instance: 0,
                name: "delvto".into(),
                step: 1e-6,
            }],
            1,
            tape.path(),
        )
        .unwrap()[0];
    let run = |p| {
        let (s, sw, n) = build(p);
        forward(s, &clocks, sw, n).1
    };
    let fd = (run(1e-5) - run(-1e-5)) / 2e-5;
    println!(
        "PSP103 DELVTO adjoint {grad:e}, FD {fd:e}, relative error {:e}",
        (grad / fd - 1.).abs()
    );
    assert!(fd.abs() > 1e-3 && (grad / fd - 1.).abs() <= 1e-3);
}
