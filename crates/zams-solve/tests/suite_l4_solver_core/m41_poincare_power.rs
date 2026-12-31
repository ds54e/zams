use std::time::Instant;
use zams_solve::{adjoint::*, floquet::*, *};

const T: f64 = 1e-5;
fn config(n: usize) -> Config {
    Config {
        method: Method::TrBdf2,
        initial_step: T / n as f64,
        max_step: T / n as f64,
        adaptive: false,
        osdi_workers: 1,
        atol: 1e-11,
        rtol: 1e-8,
        ..Default::default()
    }
}
fn shot() -> Shooting {
    Shooting {
        period: T,
        max_newton: 12,
        atol: 1e-9,
        rtol: 1e-8,
    }
}
fn contacts(
    b: &mut CircuitBuilder,
    ports: [(Node, Node); 2],
    control: (Node, Node),
    level: f64,
    h: f64,
) {
    for (i, (p, n)) in ports.into_iter().enumerate() {
        b.switch(Switch {
            p,
            n,
            control: Some(if i == 0 {
                control
            } else {
                (control.1, control.0)
            }),
            ron: 0.02,
            roff: 1e6,
            threshold: if i == 0 { level } else { -level },
            hysteresis: h,
            on: i == 1,
        });
    }
}
fn pwm(kind: &str) -> Simulator {
    let mut b = CircuitBuilder::new();
    let (vin, gate, sw, out) = (b.node("vin"), b.node("gate"), b.node("sw"), b.node("out"));
    b.voltage(vin, GROUND, Source::Dc(10.));
    b.voltage(
        gate,
        GROUND,
        Source::Pulse(PulseWaveform {
            lo: 0.,
            hi: 1.,
            delay: 0.1 * T,
            rise: 0.02 * T,
            fall: 0.02 * T,
            width: 0.38 * T,
            period: T,
        }),
    );
    let (ports, l) = match kind {
        "buck" => ([(vin, sw), (sw, GROUND)], (sw, out)),
        "boost" => ([(sw, GROUND), (sw, out)], (vin, sw)),
        "inverting" => ([(vin, sw), (sw, out)], (sw, GROUND)),
        _ => unreachable!(),
    };
    contacts(&mut b, ports, (gate, GROUND), 0.5, 0.);
    b.inductor(l.0, l.1, 100e-6);
    b.capacitor(out, GROUND, 47e-6);
    b.resistor(out, GROUND, 8.);
    Simulator::new(b.build().unwrap(), config(64), vec![], true).unwrap()
}

fn error_ratio(x: &[f64], reference: &[f64]) -> f64 {
    x.iter()
        .zip(reference)
        .map(|(a, b)| (a - b).abs() / (1e-7 + 1e-6 * b.abs()))
        .fold(0., f64::max)
}
fn median(mut t: [f64; 5]) -> f64 {
    t.sort_by(f64::total_cmp);
    t[2]
}
#[test]
fn poincare_kill_benchmark() {
    let mut killed = false;
    for kind in ["buck", "boost", "inverting"] {
        let warm = WarmStart {
            period: T,
            max_periods: 6000,
            atol: 1e-9,
            rtol: 1e-8,
        };
        let mut reference = pwm(kind);
        PeriodicOrbit::settle(
            &mut reference,
            WarmStart {
                atol: 1e-11,
                rtol: 1e-10,
                ..warm
            },
        )
        .unwrap_or_else(|e| panic!("{e:?} at time {} {:?}", reference.time, reference.x));
        let mut ms = [[0.; 5]; 3];
        for i in 0..5 {
            let now = Instant::now();
            let shot = PeriodicOrbit::shoot_events(&pwm(kind), shot(), None).unwrap();
            ms[0][i] = now.elapsed().as_secs_f64() * 1000.;
            let a = error_ratio(shot.coarse.samples().last().unwrap().1, &reference.x);
            let now = Instant::now();
            let mut s = pwm(kind);
            let settled = PeriodicOrbit::settle(&mut s, warm).unwrap();
            ms[1][i] = now.elapsed().as_secs_f64() * 1000.;
            let b = error_ratio(&s.x, &reference.x);
            let now = Instant::now();
            let mut s = pwm(kind);
            let mut cycles = 0;
            while error_ratio(&s.x, &reference.x) > 1. {
                cycles += 1;
                assert!(cycles <= warm.max_periods);
                s.advance(cycles as f64 * T).unwrap();
            }
            ms[2][i] = now.elapsed().as_secs_f64() * 1000.;
            eprintln!(
                "{kind} {i} periods={}+{}/{}/{cycles} newton={} top={:?} errors={a:e},{b:e},{:e}",
                shot.coarse.periods,
                shot.refined.periods,
                settled.periods,
                shot.newton_iterations,
                shot.multipliers[0],
                error_ratio(&s.x, &reference.x)
            );
            assert!(a <= 1. && b <= 1.);
        }
        let [shoot, settle, tran] = ms.map(median);
        let speedup = settle.min(tran) / shoot;
        eprintln!("{kind} ms={ms:?} speedup={speedup}");
        killed |= speedup < 5.;
    }
    assert!(!killed, "kill --poincare: below 5x");
}

fn hysteretic(neutral: bool) -> Simulator {
    let mut b = CircuitBuilder::new();
    let (vin, sw, out) = (b.node("vin"), b.node("sw"), b.node("out"));
    b.voltage(vin, GROUND, Source::Dc(10.));
    b.voltage(out, GROUND, Source::Dc(6.));
    let il = b.inductor(sw, out, 48e-6);
    b.ic(il, 1.);
    if neutral {
        let x = b.node("stored");
        b.capacitor(x, GROUND, 1e-6);
    }
    contacts(&mut b, [(vin, sw), (sw, GROUND)], (GROUND, il), -1., 0.25);
    Simulator::new(b.build().unwrap(), config(64), vec![], false).unwrap()
}
fn cycle(sim: &mut Simulator, auto: bool) -> CellTape {
    if auto {
        CellTape::record_to_section(sim, sim.time + 4. * T, GuardId::Switch(0), Logic::High)
    } else {
        CellTape::record(sim, sim.time + T, &[], |_, _| vec![])
    }
    .unwrap()
}

#[test]
fn event_map_matches_fd_and_tran() {
    for auto in [false, true] {
        let mut s = if auto { hysteretic(false) } else { pwm("buck") };
        let solution = PeriodicOrbit::shoot_events(
            &s,
            shot(),
            auto.then_some((GuardId::Switch(0), Logic::High)),
        )
        .unwrap();
        if auto {
            cycle(&mut s, true);
        } else {
            s.advance(T).unwrap();
        }
        let mark = s.snapshot().unwrap();
        let start = s.time;
        let tape = cycle(&mut s, auto);
        assert_eq!(tape.path().events.len(), 4);
        let map = tape.monodromy(Boundary::Periodic).unwrap();
        for j in 0..s.x.len() {
            let mut direction = vec![0.; s.x.len()];
            direction[j] = 1.;
            let (dx, dt) = map.apply_with_time(&direction).unwrap();
            let eps = 1e-5;
            let [(a, ta), (b, tb)] = [eps, -eps].map(|d| {
                s.restore(&mark).unwrap();
                std::sync::Arc::make_mut(&mut s.x)[j] += d;
                cycle(&mut s, auto).check_path(tape.path()).unwrap();
                (s.x.clone(), s.time)
            });
            for (i, &v) in dx.iter().enumerate() {
                let fd = (a[i] - b[i]) / (2. * eps);
                assert!(
                    (fd - v).abs() < 1e-3 * (1. + fd.abs()),
                    "auto={auto} ({i},{j}) {v} vs {fd}"
                )
            }
            let fd = (ta - tb) / (2. * eps);
            assert!((dt - fd).abs() < 1e-3 * (T + fd.abs()), "{dt} {fd}");
        }
        s.restore(&mark).unwrap();
        if auto {
            s.advance(start + 100. * T).unwrap();
            cycle(&mut s, true);
        } else {
            s.advance(1800. * T).unwrap();
        }
        let left = s.time;
        let wave = cycle(&mut s, auto);
        let period = s.time - left;
        assert!((period / solution.coarse.period - 1.).abs() < 1e-5);
        let origin = solution.coarse.samples().next().unwrap().0;
        let samples: Vec<_> = wave.samples().collect();
        for (t, x) in solution.coarse.samples() {
            assert!(
                samples
                    .iter()
                    .any(|(u, y)| ((t - origin) - (u - left)).abs() < 1e-6 * T
                        && error_ratio(x, y) < 10.),
                "auto={auto} t={} x={x:?}",
                t - origin
            )
        }
    }
    for grazing in [false, true] {
        let mut b = CircuitBuilder::new();
        for i in 0..2 {
            let gate = b.node(&format!("g{i}"));
            b.voltage(
                gate,
                GROUND,
                if grazing {
                    Source::Dc(0.5)
                } else {
                    Source::Pwl(vec![(0., 0.), (T, 1.)])
                },
            );
            b.switch(Switch {
                p: gate,
                n: GROUND,
                control: Some((gate, GROUND)),
                ron: 1.,
                roff: 1e6,
                threshold: 0.5,
                hysteresis: 0.,
                on: false,
            });
        }
        let mut s = Simulator::new(b.build().unwrap(), config(63), vec![], true).unwrap();
        let result = CellTape::record(&mut s, T, &[], |_, _| vec![]);
        if grazing {
            assert!(matches!(result, Err(CellError::Grazing(_))))
        } else {
            assert!(matches!(result, Err(CellError::PathChanged(_))))
        }
    }
}

fn check_poincare_power(c: &Circuit, check: impl Fn(&PeriodicOrbit, &energy::CycleEnergy)) {
    let run = |osdi_workers| {
        let cfg = Config {
            initial_step: 1e-9,
            max_step: 1e-9,
            adaptive: false,
            osdi_workers,
            ..Config::default()
        };
        let sim = Simulator::new(c.clone(), cfg, vec![], true).unwrap();
        let shooting = Shooting {
            period: 1e-6,
            rtol: 1e-7,
            ..shot()
        };
        let orbit = PeriodicOrbit::shoot_events(&sim, shooting, None).unwrap();
        let (a, b) = orbit.power_breakdown().unwrap();
        let mut bits = vec![orbit.newton_iterations as u64];
        for (grid, energy) in [(&orbit.coarse, a), (&orbit.refined, b)] {
            check(grid, &energy);
            bits.extend(
                [grid.closure_error, energy.delivered_j, energy.residual].map(f64::to_bits),
            );
            for (t, x) in grid.samples() {
                bits.push(t.to_bits());
                bits.extend(x.iter().map(|v| v.to_bits()));
            }
            for row in energy.rows {
                bits.extend(row.instance.bytes().map(u64::from));
                bits.extend([row.flow_j, row.charge_j, row.total_j, row.avg_w].map(f64::to_bits));
            }
        }
        bits
    };
    let one = run(1);
    let four = run(4);
    assert_eq!(one.len(), four.len());
    for (i, (a, b)) in one.iter().zip(&four).enumerate() {
        assert_eq!(a, b, "mismatch at value {i}");
    }
}

#[test]
fn poincare_checks_tank_ripple_above_dc_inductor_current() {
    for bias in [1., 0.1] {
        let deck = format!(
            "Iac out 0 SIN(0 500p 1meg)
             Ib out 0 {bias}
             R1 out ref 100k
             C1 out ref 159.15494309189535p
             L1 out ref 159.15494309189535u
             Vref ref 0 5"
        );
        let c = parse_netlist(&deck).unwrap();
        let out = c.node("out").unwrap().0;
        check_poincare_power(&c, |grid, energy| {
            // At resonance Vpk = 500 pA * 100 kOhm, and P = Vpk² / (2 R).
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for (_, x) in grid.samples() {
                lo = lo.min(x[out]);
                hi = hi.max(x[out]);
            }
            let r = energy.rows.iter().find(|r| r.instance == "r1").unwrap();
            assert!(((hi - lo) / 100e-6 - 1.).abs() < 1e-3, "{lo}..{hi}");
            assert!((r.avg_w / 1.25e-14 - 1.).abs() < 1e-3, "{r:?}");
        });
    }
}

#[test]
fn poincare_power_breakdown_combines_smooth_switch_stamps() {
    for (name, switch) in [
        ("s1", "S1 in o g 0 sm\n.model sm sw vt=0.5 vh=-0.1"),
        (
            "w1",
            "Rg g gi 1k\nVs gi 0 0\nW1 in o Vs sm\n.model sm csw it=0.5m ih=-0.1m",
        ),
        ("s1", "S1 in o g 0 sm\n.model sm sw vt=0.5 vh=0.1"),
    ] {
        let deck = format!(
            "Vin in 0 5
             Vg g 0 PULSE(0 1 0 10n 10n 490n 1u)
             {switch} ron=1 roff=1meg
             Rload o 0 4
             C1 o 0 1p"
        );
        check_poincare_power(&parse_netlist(&deck).unwrap(), |_, energy| {
            let joules = |id| {
                energy
                    .rows
                    .iter()
                    .find(|r| r.instance == id)
                    .unwrap()
                    .total_j
            };
            // 1 A through 1 Ohm for half a microsecond, plus ramp losses.
            assert!((joules(name) / 5e-7 - 1.).abs() < 0.01, "{energy:?}");
            assert!(joules("<unattributed>").abs() < 1e-15, "{energy:?}");
        });
    }
}

#[test]
fn capacitive_switch_node_cycle_work() {
    let diode = "D1 0 sw dd\n.model dd d is=1e-9 rs=0.02";
    let cap = "Csw sw 0 100p";
    let sync = "S2 sw 0 0 ck sl on\n.model sl sw(ron=0.05 roff=1meg vt=-0.5 vh=0)";
    let cjo = |value: &str| format!("{diode} cjo={value}");
    let linear = format!("{diode}\n{cap}");
    // Transient averages over 390..400 us, in watts. Measure the high-side
    // loss as -v(in,sw)*i(Vin) and the series loss as 0.02*i(Vd)^2 with
    // a zero-volt ammeter Vd in series with D1.
    for (low, supply, load, loss, series) in [
        (cjo("10f"), 6.829, 6.476, 0.03267, Some(0.01303)),
        (cjo("10p"), 6.830, 6.476, 0.03300, Some(0.01316)),
        (cjo("100p"), 6.838, 6.481, 0.03598, Some(0.01434)),
        (linear, 6.850, 6.489, 0.04070, Some(0.01303)),
        (format!("{sync}\n{cap}"), 7.144, 7.057, 0.04292, None),
    ] {
        // Splitting the same 50 milliohms puts storage behind a resistor,
        // beyond the fixed TR-BDF2 mesh's switch-terminal step control.
        for (method, split) in [
            (Method::TrBdf2, false),
            (Method::BackwardEuler, false),
            (Method::TrBdf2, true),
            (Method::BackwardEuler, true),
        ] {
            let high = if split {
                "S1 in tap ck 0 sm\nRsw tap sw 0.02\n.model sm sw(ron=0.03 roff=1meg vt=0.5 vh=0)"
            } else {
                "S1 in sw ck 0 sm\n.model sm sw(ron=0.05 roff=1meg vt=0.5 vh=0)"
            };
            let deck = format!(
                "Vin in 0 12
                 Vck ck 0 pulse(0 1 13n 10n 10n 490n 1u)
                 {high}
                 {low}
                 L1 sw out 10u
                 C1 out 0 4.7u
                 Ro out 0 5"
            );
            let solve = |osdi_workers| {
                let cfg = Config {
                    method,
                    initial_step: 2e-9,
                    max_step: 2e-9,
                    adaptive: false,
                    osdi_workers,
                    ..Config::default()
                };
                let s = Simulator::new(parse_netlist(&deck).unwrap(), cfg, vec![], true).unwrap();
                let shooting = Shooting {
                    period: 1e-6,
                    ..shot()
                };
                let orbit = PeriodicOrbit::shoot_events(&s, shooting, None).unwrap();
                let (a, b) = orbit
                    .power_breakdown()
                    .unwrap_or_else(|e| panic!("{method:?} {deck}: {e}"));
                let mut bits = vec![];
                for energy in [a, b] {
                    let rows = &energy.rows;
                    let watts = |name| rows.iter().find(|r| r.instance == name).unwrap().avg_w;
                    let high_side = watts("s1") + if split { watts("rsw") } else { 0. };
                    assert!(energy.residual <= 1e-3);
                    assert!((watts("vin") / supply + 1.).abs() < 1e-3);
                    assert!((watts("ro") / load - 1.).abs() < 1e-3);
                    assert!((high_side / loss - 1.).abs() < 0.003, "{energy:?}");
                    if let Some(rs) = series {
                        assert!((watts("d1.rs") / rs - 1.).abs() < 0.003, "{energy:?}");
                    }
                    assert!(watts("l1").abs() < 1e-5);
                    bits.extend([energy.delivered_j, energy.residual].map(f64::to_bits));
                    for r in energy.rows {
                        assert!(r.charge_j.abs() < 1e-11, "{r:?}");
                        bits.extend(r.instance.bytes().map(u64::from));
                        bits.push(u64::from(r.source));
                        bits.extend([r.flow_j, r.charge_j, r.total_j, r.avg_w].map(f64::to_bits));
                    }
                }
                bits
            };
            assert_eq!(solve(1), solve(4), "{method:?} {deck}");
        }
    }
}

#[test]
fn poincare_mos_buck_resolves_body_charge_during_gate_ramps() {
    let c = parse_netlist(
        "Vin vi 0 12
         Rin vi in 1m
         Vgh gh0 sw pulse(0 8 100n 10n 10n 380n 1u)
         Rgh gh0 gh 0.1
         Vgl gl0 0 pulse(8 0 50n 10n 10n 480n 1u)
         Rgl gl0 gl 0.1
         M1 in gh sw sw nm w=20000u l=0.5u
         M2 sw gl 0 0 nm w=20000u l=0.5u
         L1 sw out 4.7u
         C1 out 0 22u
         Rld out 0 2
         .model nm nmos(level=1 vto=1 kp=100u cgso=0.2n cgdo=0.2n cbd=200p cbs=200p)",
    )
    .unwrap();
    let cfg = Config {
        initial_step: 2e-9,
        max_step: 2e-9,
        adaptive: false,
        method: Method::TrBdf2,
        ..Default::default()
    };
    let sim = Simulator::new(c, cfg, vec![], true).unwrap();
    let shooting = Shooting {
        period: 1e-6,
        rtol: 1e-7,
        ..shot()
    };
    let orbit = PeriodicOrbit::shoot_events(&sim, shooting, None).unwrap();
    let (a, b) = orbit.power_breakdown_with_config(&sim.config).unwrap();
    for energy in [a, b] {
        assert!(energy.residual <= 1e-3);
        // Signed work from a 0.1 ns fixed mesh, in microjoules.
        for (name, reference) in [
            ("vin", -10.9023),
            ("rld", 10.5019),
            ("m1", 0.12647),
            ("m2", 0.27191),
        ] {
            let row = energy.rows.iter().find(|r| r.instance == name).unwrap();
            assert!(
                (1e6 * row.total_j / reference - 1.).abs() < 0.005,
                "{row:?}"
            );
        }
    }
}

#[test]
fn switch_energy_after_a_short_gate_corner() {
    // The ramp ends 10 ps after turn-on, well inside the 100 ps RC pulse.
    // The first full step follows the corner, possibly in the next period.
    let deck = "Vin in 0 1
                Vck ck 0 pulse(0 1 130n 20p 20p 4.99998u 10u)
                S1 in x ck 0 sm
                .model sm sw(ron=1 roff=1e12 vt=0.5 vh=0)
                C1 x 0 100p
                R1 x 0 1k";
    for start in [0., 130.03e-9] {
        let cfg = Config {
            method: Method::BackwardEuler,
            rtol: 5e-7,
            ..config(500)
        };
        let mut sim = Simulator::new(parse_netlist(deck).unwrap(), cfg, vec![], true).unwrap();
        sim.advance(start).unwrap();
        let orbit = PeriodicOrbit::shoot_events(&sim, shot(), None).unwrap();
        let (a, b) = orbit.power_breakdown_with_config(&sim.config).unwrap();
        // Integrate (1 - v + v exp(-t/tau))² / Ron over the on interval.
        // Both half-cycles last at least 50 time constants.
        let v = 1000. / 1001.;
        let tau = v * 100e-12;
        let loss = (1. - v) * (1. - v) * T / 2. + tau * (2. * (1. - v) * v + 0.5 * v * v);
        let [coarse, fine] = [a, b].map(|energy| {
            let sw = energy.rows.iter().find(|r| r.instance == "s1").unwrap();
            (sw.total_j / loss - 1.).abs()
        });
        assert!(
            coarse < 1e-3 && fine < 0.75 * coarse,
            "{start:e} {coarse:e} {fine:e}"
        );

        // A caller's minimum step can prevent the required refinement.
        let mut limited = sim.config.clone();
        limited.min_step = 1e-12;
        let err = orbit.coarse.cycle_energy_with_config(&limited).unwrap_err();
        assert!(
            err.to_string().contains("LTE tolerance at minimum"),
            "{err}"
        );
    }
}

const CMOS: &str = "CMOS synchronous buck
Vin in 0 3.3
Vdrive gate 0 pulse(0 3.3 1u 1u 1u 4u 10u)
Mp sw gate in in pm w=40u l=1u
Mn sw gate 0 0 nm w=50u l=1u
.model pm pmos(level=1 kp=0.1 vto=-0.6)
.model nm nmos(level=1 kp=0.1 vto=0.6)
L1 sw out 100u
C1 out 0 1u
Rload out 0 12
Rbias in 0 1000
.tran 10n 100u
.end";

#[test]
fn mos1_cycle_work_includes_private_drain_and_source_resistors() {
    let circuit = parse_netlist(
        "Vd d 0 3
         Vg g 0 3
         M1 d g 0 0 nm w=5u l=1u
         .model nm nmos(level=1 kp=0.1 vto=0.6 rd=200 rs=300)",
    )
    .unwrap();
    let drain = circuit.branch("vd").unwrap();
    let s = Simulator::new(circuit, config(64), vec![], true).unwrap();
    // The gate draws no DC current. The only load on Vd is the complete MOS.
    let expected = -3. * s.x[drain.0] * T;
    assert!(expected > 0.);
    let solution = PeriodicOrbit::shoot_events(&s, shot(), None).unwrap();
    let (a, b) = solution.power_breakdown().unwrap();
    for energy in [a, b] {
        let mos = energy.rows.iter().find(|r| r.instance == "m1").unwrap();
        assert!(
            (mos.total_j / expected - 1.).abs() < 1e-9,
            "{mos:?} vs {expected}"
        );
    }
}

#[test]
fn cmos_buck_energy_closes() {
    let deck = parse_spice_str(CMOS, None).unwrap();
    // SAFETY: literal deck with built-in device cards only.
    let circuit = unsafe { deck.build_circuit() }.unwrap();
    let output = circuit.probe_node("out").unwrap();
    let s = Simulator::new(circuit, config(16384), vec![], true).unwrap();
    let solution = PeriodicOrbit::shoot_events(&s, shot(), None).unwrap();
    let (a, b) = solution.power_breakdown().unwrap();
    for (energy, orbit) in [(a, &solution.coarse), (b, &solution.refined)] {
        assert!(energy.residual <= 1e-3);
        let row = |name: &str| {
            energy
                .rows
                .iter()
                .find(|r| r.instance.eq_ignore_ascii_case(name))
                .unwrap()
                .total_j
        };
        let points: Vec<_> = orbit.samples().collect();
        let load: f64 = points
            .windows(2)
            .map(|p| {
                let i = |k: usize| p[k].1[output.0] / 12.;
                6. * (i(0).powi(2) + i(1).powi(2)) * (p[1].0 - p[0].0)
            })
            .sum();
        let bias = (3.3_f64 / 1000.).powi(2) * 1000. * T;
        let oracle = |l: f64, b: f64| (l / load - 1.).abs() < 1e-4 && (b / bias - 1.).abs() < 1e-4;
        assert!(oracle(row("rload"), row("rbias")));
        assert!(!oracle(row("rbias"), row("rload")));
        for name in ["l1", "c1"] {
            assert!(row(name).abs() < 1e-4 * energy.delivered_j)
        }
        // Independently sample both channels on accepted endpoints. The
        // trapezoidal terminal integral must identify the right device even
        // when exchanging their rows leaves total power unchanged.
        let channel = |name: &str| {
            let m = s.circuit.mos1_instance(name).unwrap();
            let mut stamp = LocalStamp::default();
            let powers: Vec<f64> = points
                .iter()
                .map(|(time, x)| {
                    let local: Vec<_> = m.nodes().iter().map(|&n| voltage(x, n)).collect();
                    m.evaluate(
                        &EvalPoint {
                            x: &local,
                            time: *time,
                            init_lim: false,
                            enable_lim: false,
                            tran: true,
                        },
                        &mut stamp,
                    );
                    local.iter().zip(&stamp.f).map(|(v, i)| v * i).sum()
                })
                .collect();
            points
                .windows(2)
                .zip(powers.windows(2))
                .map(|(t, p)| 0.5 * (t[1].0 - t[0].0) * (p[0] + p[1]))
                .sum::<f64>()
        };
        let (p, n) = (channel("mp"), channel("mn"));
        let matches =
            |high: f64, low: f64| (high / p - 1.).abs() < 1e-3 && (low / n - 1.).abs() < 1e-3;
        assert!(matches(row("mp"), row("mn")));
        assert!(!matches(row("mn"), row("mp")));
        assert!(row("mp") > 0. && row("mn") > 0. && row("vin") < 0. && row("vdrive").is_finite());
    }
}

#[path = "../support/osdi_dir.rs"]
mod osdi_dir;
#[test]
#[ignore = "requires real asmhemt.osdi"]
fn gan_asmhemt_converter() {
    let path = osdi_dir::configured_dir()
        .and_then(|root| {
            [root.join("osdi/asmhemt.osdi"), root.join("asmhemt.osdi")]
                .into_iter()
                .find(|path| path.is_file())
        })
        .expect("NOT RUN: set ZAMS_OSDI_DIR to a bundle containing real asmhemt.osdi");
    check_gan_converter(&path, false);
    check_gan_converter(&path, true);
}

fn check_gan_converter(path: &std::path::Path, external_rth: bool) {
    let mut b = CircuitBuilder::new();
    // SAFETY: the installed native model bundle must be trusted by the test runner.
    unsafe { b.load_osdi_library(path) }.unwrap();
    let (rail, sw, gh, gl, out) = (
        b.node("rail"),
        b.node("sw"),
        b.node("gh"),
        b.node("gl"),
        b.node("out"),
    );
    b.voltage(rail, GROUND, Source::Dc(1.5));
    let die = [b.thermal_node("th"), b.thermal_node("tl")];
    if external_rth {
        // Exclude the external die-to-ambient heat flow from electrical work.
        b.rth(die[0], GROUND, 5.).unwrap();
    }
    for (i, (d, g, s, lo, hi)) in [(rail, gh, sw, -3., 0.), (sw, gl, GROUND, 0., -3.)]
        .into_iter()
        .enumerate()
    {
        b.voltage(
            g,
            s,
            Source::Pulse(PulseWaveform {
                lo,
                hi,
                delay: 1e-6,
                rise: 1e-6,
                fall: 1e-6,
                width: 4e-6,
                period: T,
            }),
        );
        b.add_osdi_instance(
            "asmhemt",
            &[
                ("shmod".into(), 1.),
                ("rth0".into(), 5.),
                ("cth0".into(), 1e-8),
            ],
            &[],
            &[],
            &[d, g, s, GROUND, die[i]],
            27.,
        )
        .unwrap();
    }
    b.inductor(sw, out, 200e-6);
    b.resistor(out, GROUND, 100.);
    b.capacitor(out, GROUND, 50e-9);
    let mut s = Simulator::new(b.build().unwrap(), config(2048), vec![], true).unwrap();
    let solution = PeriodicOrbit::shoot_events(&s, shot(), None).unwrap();
    let (a, refined) = solution.power_breakdown().unwrap();
    // Require a genuine switching waveform as well as native self-heating.
    assert!(
        solution.coarse.samples().any(|(_, x)| x[sw.0] < 0.3)
            && solution.coarse.samples().any(|(_, x)| x[sw.0] > 1.2)
    );
    assert!(a.residual <= 1e-3 && refined.residual <= 1e-3);
    eprintln!(
        "GaN external_rth={external_rth} residuals N={} 2N={}",
        a.residual, refined.residual
    );
    // Warm up independently with ordinary transient stepping.
    s.advance(30. * T).unwrap();
    let settled = PeriodicOrbit::settle(
        &mut s,
        WarmStart {
            period: T,
            max_periods: 150,
            atol: 1e-10,
            rtol: 1e-8,
        },
    )
    .unwrap();
    let reference = settled.cycle_energy().unwrap();
    for (i, p) in die.iter().enumerate() {
        assert!(settled.samples().any(|(_, x)| x[p.0] > 1e-8));
        let name = format!("osdi[{i}]");
        let value = |energy: &energy::CycleEnergy| {
            energy
                .rows
                .iter()
                .find(|r| r.instance == name)
                .unwrap()
                .total_j
        };
        eprintln!(
            "{name} shooting_j={} settled_j={}",
            value(&a),
            value(&reference)
        );
        assert!(value(&a) > 0. && (value(&a) / value(&reference) - 1.).abs() <= 0.005);
    }
}

fn poincare_cli() -> std::path::PathBuf {
    // The solver integration target does not get Cargo's cross-package
    // CARGO_BIN_EXE. Build the matching CLI if necessary.
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let cli = std::env::current_exe()
        .unwrap()
        .ancestors()
        .find(|p| p.ends_with("debug") || p.ends_with("release") || p.ends_with("release-fast"))
        .unwrap()
        .join(format!("zams{}", std::env::consts::EXE_SUFFIX));
    // A wrapper-defined profile is unavailable to nested Cargo invocations.
    // Use the CLI built alongside this test in the same workspace run.
    if cli.parent().unwrap().ends_with("release-fast") {
        assert!(cli.is_file(), "build zams-cli alongside the solver tests");
        return cli;
    }
    let mut cargo = std::process::Command::new(env!("CARGO"));
    cargo.current_dir(root).args([
        "build",
        "--offline",
        "--locked",
        "-p",
        "zams-cli",
        "--bin",
        "zams",
    ]);
    if cli.parent().unwrap().ends_with("release") {
        cargo.arg("--release");
    }
    assert!(cargo.status().unwrap().success());
    cli
}

fn switched_rc(branch: &str) -> String {
    format!(
        "switched RC with an extra branch at node o
Va a 0 1.5
Vc clk 0 pulse(0 1 0.1u 10n 10n 0.4u 1u)
S1 a x clk 0 sw1
R1 x o 100
R2 o 0 2k
Co o 0 2n
.model sw1 sw ron=1 roff=1meg vt=0.5 vh=0.1
.option method=trbdf2
.tran 1n 60u 59u 1n
{branch}
.end\n"
    )
}

const SERIES: &str = "L1 o p 1u\nL2 p q 1u\nR9 q 0 1k";
const COUPLED: &str = "L1 o p 1u\nL2 q 0 4u\nK1 L1 L2 1\nR9 p 0 1k\nR8 q 0 1k";
const SENSED: &str = "V1 o p 0\nC2 p 0 1n\nF1 0 q V1 0.5\nR9 q 0 100";

#[test]
fn issue_1505_poincare_matches_controls() {
    let cli = poincare_cli();
    let path = std::env::temp_dir().join(format!("pss-linear-{}.sp", std::process::id()));
    let strobe = |branch| {
        std::fs::write(&path, switched_rc(branch)).unwrap();
        let out = std::process::Command::new(&cli)
            .args(["pss", "--poincare", "--netlist"])
            .arg(&path)
            .args(["--period", "1u", "--probe", "v(o)"])
            .output()
            .unwrap();
        let log = String::from_utf8(out.stderr).unwrap();
        assert!(
            out.status.success() && log.lines().any(|line| line.starts_with("STABLE lambda=")),
            "{branch}\n{log}"
        );
        let csv = String::from_utf8(out.stdout).unwrap();
        let (t, v) = csv.lines().nth(1).unwrap().split_once(',').unwrap();
        assert_eq!(t.parse::<f64>().unwrap(), 0.);
        v.parse::<f64>().unwrap()
    };
    for (branch, control) in [
        (SERIES, "L1 o q 2u\nR9 q 0 1k"),
        (
            COUPLED,
            "L1 o p 1u\nL2 q 0 4u\nK1 L1 L2 0.999\nR9 p 0 1k\nR8 q 0 1k",
        ),
        (SENSED, "V1 o p 0\nC2 p 0 1n\nG1 0 q o 0 0.5m\nR9 q 0 100"),
    ] {
        // K = 0.999 has a small leakage inductance.
        let error = (strobe(branch) - strobe(control)).abs();
        assert!(error < 1e-8, "{branch}: {error:e}");
    }
    std::fs::remove_file(path).unwrap();
}

// The CLI elaborates K cards before passing the deck to the solver.
// Allocate terminals and branches in deck order for the same MNA rows
// and compare both meshes before CSV rounding.
fn switched_storage(branch: &str) -> (Circuit, Node) {
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    b.voltage(a, GROUND, Source::Dc(1.5));
    let clk = b.node("clk");
    b.voltage(
        clk,
        GROUND,
        Source::Pulse(PulseWaveform {
            lo: 0.,
            hi: 1.,
            delay: 0.1e-6,
            rise: 1e-8,
            fall: 1e-8,
            width: 0.4e-6,
            period: 1e-6,
        }),
    );
    let x = b.node("x");
    b.switch(Switch {
        p: a,
        n: x,
        control: Some((clk, GROUND)),
        ron: 1.,
        roff: 1e6,
        threshold: 0.5,
        hysteresis: 0.1,
        on: false,
    });
    let o = b.node("o");
    b.resistor(x, o, 100.);
    b.resistor(o, GROUND, 2e3);
    b.capacitor(o, GROUND, 2e-9);
    let p = b.node("p");
    match branch {
        SERIES => {
            b.inductor(o, p, 1e-6);
            let q = b.node("q");
            b.inductor(p, q, 1e-6);
            b.resistor(q, GROUND, 1e3);
        }
        COUPLED => {
            let primary = b.inductor(o, p, 1e-6);
            let q = b.node("q");
            let secondary = b.inductor(q, GROUND, 4e-6);
            b.mutual_inductance("k1", (primary, secondary), (1e-6, 4e-6), 1.);
            b.resistor(p, GROUND, 1e3);
            b.resistor(q, GROUND, 1e3);
        }
        SENSED => {
            let probe = b.voltage(o, p, Source::Dc(0.));
            b.capacitor(p, GROUND, 1e-9);
            let q = b.node("q");
            b.vccs(GROUND, q, probe, GROUND, 0.5);
            b.resistor(q, GROUND, 100.);
        }
        _ => unreachable!(),
    }
    (b.build().unwrap(), o)
}

#[test]
fn issue_1505_linear_storage_is_bitwise_deterministic() {
    // Exact strobe and leading multiplier from the linear flows on
    // [0,106], [106,516] and [516,1000] ns. The independent storage is
    // 2 uH in series, i1 + 2*i2 at unit coupling, or 3 nF at the probe.
    for (branch, strobe, lambda) in [
        (SERIES, 0.8725808784, 0.0618645276),
        (COUPLED, 0.8727110906, 0.0619502596),
        (SENSED, 1.2791552635, 0.2187121872),
    ] {
        let run = |workers| {
            let (circuit, out) = switched_storage(branch);
            let cfg = Config {
                osdi_workers: workers,
                initial_step: 1e-9,
                max_step: 1e-9,
                ..config(64)
            };
            let sim = Simulator::new(circuit, cfg, vec![], true).unwrap();
            let orbit = PeriodicOrbit::shoot_events(
                &sim,
                Shooting {
                    period: 1e-6,
                    ..shot()
                },
                None,
            )
            .unwrap_or_else(|e| panic!("{branch}: {e}"));
            let mut bits = vec![];
            for (grid, spectrum) in [
                (&orbit.coarse, &orbit.multipliers),
                (&orbit.refined, &orbit.refined_multipliers),
            ] {
                let v = grid.samples().next().unwrap().1[out.0];
                assert!((v - strobe).abs() < 2e-7, "{branch}: {v}");
                assert!(
                    (spectrum[0] - Complex64::new(lambda, 0.)).abs() < 2e-7,
                    "{branch}: {:?}",
                    spectrum[0]
                );
                for (t, x) in grid.samples() {
                    bits.push(t.to_bits());
                    bits.extend(x.iter().map(|v| v.to_bits()));
                }
                for z in spectrum {
                    bits.extend([z.re.to_bits(), z.im.to_bits()]);
                }
            }
            bits
        };
        let one = run(1);
        let four = run(4);
        assert_eq!(one.len(), four.len());
        for (i, (a, b)) in one.iter().zip(&four).enumerate() {
            assert_eq!(a, b, "{branch}: mismatch at value {i}");
        }
    }
}

#[test]
fn event_shooting_cannot_certify_a_numerically_damped_tank() {
    let solve = |method, g: f64, ron: f64, omega: f64| {
        let circuit = parse_netlist(&format!(
            "Vg gate 0 pulse(0 1 0.1 0.02 0.02 0.38 1)
             S1 tank 0 gate 0 sw
             .model sw sw(ron={ron} roff=1meg vt=0.5 vh=0)
             C1 tank 0 1
             L1 tank 0 {}
             G1 tank 0 tank 0 {g}",
            1. / omega.powi(2)
        ))
        .unwrap();
        let cfg = Config {
            method,
            initial_step: 1. / 32.,
            max_step: 1. / 32.,
            ..config(32)
        };
        let s = Simulator::new(circuit, cfg, vec![], true).unwrap();
        PeriodicOrbit::shoot_events(
            &s,
            Shooting {
                period: 1.,
                ..shot()
            },
            None,
        )
    };
    for method in [Method::BackwardEuler, Method::TrBdf2] {
        // dE/dt = -(g + 1/Rsw) v² is positive in both switch states.
        // Both numerical grids nevertheless damp this fast oscillation.
        assert!(matches!(
            solve(method, -0.2, 100., 128.),
            Err(CellError::Undecidable(..) | CellError::Unstable(..))
        ));
        solve(method, 0.2, 100., 128.).unwrap();
        // Local growth during the open phase need not imply cycle growth.
        solve(method, -0.2, 0.1, 4.).unwrap();
    }
}

#[test]
fn event_shooting_checks_oscillatory_growth_above_256_charge_rows() {
    // Independent RC loads put the two-row tank on the sparse path
    // without changing its energy balance.
    let solve = |loads: usize, g: f64| {
        let padding: String = (0..loads)
            .map(|i| format!("Rpad{i} pad{i} 0 1\nCpad{i} pad{i} 0 1u\n"))
            .collect();
        let circuit = parse_netlist(&format!(
            "Vg gate 0 pulse(0 1 1u 200n 200n 3.8u 10u)
             S1 tank 0 gate 0 sw
             .model sw sw(ron=100 roff=1meg vt=0.5 vh=0)
             C1 tank 0 1.25u
             L1 tank 0 1.25u
             G1 tank 0 tank 0 {g}
             {padding}"
        ))
        .unwrap();
        let mut cfg = config(32);
        cfg.method = Method::BackwardEuler;
        let s = Simulator::new(circuit, cfg, vec![], true).unwrap();
        PeriodicOrbit::shoot_events(&s, shot(), None)
    };
    for loads in [255, 300] {
        solve(loads, 0.02).unwrap();
        // g + 1/Rsw < 0 in both phases, even though BE damps both grids.
        assert!(matches!(
            solve(loads, -0.02),
            Err(CellError::Undecidable(..))
        ));
    }
}

#[test]
fn event_shooting_certifies_a_257_node_rc_ladder() {
    // Only the first node has a resistive path directly to ground.
    let (n, r, c) = (257, 1e3, 1e-12);
    for coupling in [0., c] {
        let mut b = CircuitBuilder::new();
        let mut previous = GROUND;
        for i in 0..n {
            let node = b.node(&format!("x{i}"));
            b.resistor(previous, node, r);
            b.capacitor(node, GROUND, c);
            if coupling > 0. {
                b.capacitor(previous, node, coupling);
            }
            previous = node;
        }
        let s = Simulator::new(b.build().unwrap(), config(32), vec![], true).unwrap();
        let orbit = PeriodicOrbit::shoot_events(&s, shot(), None).unwrap();
        // The end-grounded chain Laplacian has smallest eigenvalue lambda.
        // In that mode G = lambda / r and C = c + coupling * lambda.
        let angle = std::f64::consts::PI / (4 * n + 2) as f64;
        let lambda = 4. * angle.sin().powi(2);
        let expected = (-lambda * T / (r * (c + coupling * lambda))).exp();
        for values in [&orbit.multipliers, &orbit.refined_multipliers] {
            assert!((values[0].abs() - expected).abs() < 1e-5);
        }
    }
}

#[test]
fn four_section_lc_buck_is_stable() {
    // The slow RC sense pole puts a conjugate pair in slots eight and nine.
    let deck = "four-section buck
Vin in 0 10
Vgate gate 0 pulse(0 1 1u 200n 200n 3.8u 10u)
Shi in sw gate 0 sh off
Slo sw 0 0 gate sl on
.model sh sw(ron=0.02 roff=1e6 vt=0.5 vh=0)
.model sl sw(ron=0.02 roff=1e6 vt=-0.5 vh=0)
L0 sw n0 10u
C0 n0 0 1u
R1 n0 a1 0.03
L1 a1 n1 10u
C1 n1 0 1u
R2 n1 a2 0.03
L2 a2 n2 10u
C2 n2 0 1u
R3 n2 a3 0.03
L3 a3 n3 10u
C3 n3 0 1u
R4 n3 a4 0.03
L4 a4 n4 10u
C4 n4 0 1u
Rload n4 0 8
Rsense n4 sense 1meg
Csense sense 0 580p
.tran 125n 100u
.end";
    // Extra algebraic unknowns exercise the partial projection without
    // changing the filter dynamics.
    let padding: String = (0..237).map(|i| format!("Rpad{i} pad{i} 0 1k\n")).collect();
    let large = deck.replace(".tran", &(padding + ".tran"));
    for (input, n, retained) in [(deck, 20, 20), (large.as_str(), 257, 9)] {
        let parsed = parse_spice_str(input, None).unwrap();
        // SAFETY: test deck with built-in device cards only.
        let circuit = unsafe { parsed.build_circuit() }.unwrap();
        let s = Simulator::new(circuit, config(80), vec![], true).unwrap();
        assert_eq!(s.x.len(), n);
        let orbit = PeriodicOrbit::shoot_events(&s, shot(), None).unwrap();
        for values in [&orbit.multipliers, &orbit.refined_multipliers] {
            assert_eq!(values.len(), retained);
            assert!((values[0].abs() - 0.983).abs() < 1e-3);
            assert!(values[7].im.abs() > 0.4);
            assert!((values[7] - values[8].conj()).abs() < 1e-9);
        }
    }

    let path = std::path::Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("lc-buck-{}.sp", std::process::id()));
    std::fs::write(&path, deck).unwrap();
    let out = std::process::Command::new(poincare_cli())
        .args([
            "pss",
            "--poincare",
            "--period",
            "10u",
            "--probe",
            "v(n4)",
            "--netlist",
        ])
        .arg(&path)
        .output()
        .unwrap();
    std::fs::remove_file(path).unwrap();
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success() && err.starts_with("STABLE"), "{err}");
}

#[test]
fn pcm_subharmonic_is_flagged() {
    let cli = poincare_cli();
    let path = std::path::Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("pcm-{}.sp", std::process::id()));
    // A 1 V/A current sensor and a fast latch reset. After startup the
    // output is clamped at 6 V. The compensating slope is 0.3 V/us.
    for (ramp, target) in [("-1.6 9u -1.6", -1.5), ("0.1994 9u -2.2", -3. / 7.)] {
        std::fs::write(
            &path,
            format!(
                "peak-current synchronous buck
Vin in 0 10
Vout out 0 pwl(0 0 1n 6)
Vsense mid aux 0
Hsen sense 0 Vsense 1
L1 aux out 10u
Vref ref 0 pwl(0 -1.6 1u -1.6 1.001u 8 1.002u {ramp} 10u -1.6) r=0
Shi in mid ref sense swm off
Slo mid 0 sense ref swm on
.model swm sw(ron=0.0001 roff=1e8 vt=0 vh=4)
.tran 40n 100u
.end"
            ),
        )
        .unwrap();
        let out = std::process::Command::new(&cli)
            .args([
                "pss",
                "--poincare",
                "--power-breakdown",
                "--period",
                "10u",
                "--start",
                "10u",
                "--netlist",
            ])
            .arg(&path)
            .output()
            .unwrap();
        let err = String::from_utf8(out.stderr).unwrap();
        let table = String::from_utf8(out.stdout).unwrap();
        eprintln!("{err}");
        let lambda: f64 = err
            .split_once("lambda=")
            .unwrap()
            .1
            .split_once('+')
            .unwrap()
            .0
            .parse()
            .unwrap();
        assert!((lambda / target - 1.).abs() < 0.01);
        if target < -1. {
            assert!(!out.status.success() && err.contains("UNSTABLE") && table.is_empty())
        } else {
            assert!(
                out.status.success()
                    && err.starts_with("STABLE")
                    && table.contains("instance,flow_j,charge_j,total_j,avg_w")
            );
        }
    }
    // An ideal voltage/inductor loop fails topology checks before shooting.
    // Use conserved charge for a unit multiplier that reaches the solver.
    // An underresolved energy audit must also withhold the CSV.
    for (deck, option, diagnostic) in [
        (
            "neutral inductor
V1 input 0 1
R1 input 0 1
L1 loop 0 1
V2 loop 0 0
.tran 40n 100u uic
.end",
            &["--probe", "v(input)"][..],
            "VOLTAGE_INDUCTOR_LOOP",
        ),
        (
            "neutral capacitor
V1 input 0 1
R1 input 0 1
C1 isolated 0 1u
.tran 40n 100u uic
.end",
            &["--probe", "v(input)"][..],
            "UNDECIDABLE",
        ),
        (
            &CMOS.replace("10n 100u", "200n 100u"),
            &["--power-breakdown"][..],
            "conservation residual=",
        ),
    ] {
        std::fs::write(&path, deck).unwrap();
        let out = std::process::Command::new(&cli)
            .args(["pss", "--poincare", "--period", "10u", "--netlist"])
            .arg(&path)
            .args(option)
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && out.stdout.is_empty() && err.contains(diagnostic),
            "{err}"
        );
    }
    std::fs::remove_file(path).unwrap();
}

#[test]
fn neutral_section_mode_is_not_waived() {
    // The isolated charge coordinate is conserved, independently of phase.
    let s = hysteretic(true);
    let err = PeriodicOrbit::shoot_events(&s, shot(), Some((GuardId::Switch(0), Logic::High)))
        .err()
        .unwrap();
    assert!(err.to_string().contains("UNDECIDABLE"), "{err}");
}

#[test]
fn ideal_switch_energy_is_refused() {
    let mut b = CircuitBuilder::new();
    let v = b.node("v");
    let load = b.node("load");
    b.voltage(v, GROUND, Source::Dc(1.));
    b.resistor(load, GROUND, 10.);
    b.branch_switch(Switch {
        p: v,
        n: load,
        control: None,
        ron: 0.,
        roff: 1e6,
        threshold: 0.,
        hysteresis: 0.,
        on: true,
    });
    let s = Simulator::new(b.build().unwrap(), config(64), vec![], true).unwrap();
    let result = PeriodicOrbit::shoot_events(&s, shot(), None).unwrap();
    assert!(result
        .power_breakdown()
        .unwrap_err()
        .to_string()
        .contains("ron=0"));
}
