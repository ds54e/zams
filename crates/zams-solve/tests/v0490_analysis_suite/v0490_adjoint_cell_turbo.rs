//! Fixed-path cell sensitivities. The time probe integrates 1 V/ns, so the
//! terminal voltage pullback at a section gives its crossing-time derivative.
use zams_solve::{
    adjoint::{CellError, CellTape, Event, GuardId},
    CircuitBuilder, Config, Logic, Method, Mos1, MosType, Node, Simulator, Source, Switch, GROUND,
};

const DRIVE: f64 = 0.937;
const NS: f64 = 1e-9;

struct Cell {
    sim: Simulator,
    drive: Node,
    timer: Node,
    supply: Node,
}

// Resistively loaded NMOS inverter. The stored drive voltage sets input
// slew. Four switches on an isolated sense node mark the input 50% and
// falling output 80/50/20% crossings without loading the signal path.
fn inverter(method: Method, drive_v: f64, workers: usize, h: f64) -> Cell {
    let mut b = CircuitBuilder::new();
    let [drive, gate, rail, out, timer, sense] =
        ["drive", "gate", "vdd", "out", "time", "sense"].map(|s| b.node(s));
    b.ic(drive, drive_v);
    b.ic(out, 1.);
    b.ic(rail, 1.);
    for n in [drive, gate, timer] {
        b.capacitor(n, GROUND, 1e-12);
    }
    b.current(GROUND, timer, Source::Dc(1e-3));
    b.vccs(GROUND, gate, drive, GROUND, 1e-3);
    let supply = b.voltage(rail, GROUND, Source::Dc(1.));
    b.resistor(rail, out, 1e4);
    b.capacitor(out, GROUND, 120e-15);
    let mut m = Mos1::level1(MosType::Nmos, [out, gate, GROUND, GROUND]);
    m.vth = 0.4;
    m.kp = 4e-3;
    b.mos1(m);
    b.resistor(sense, GROUND, 1e3);
    for (p, n, threshold) in [
        (gate, GROUND, 0.5),
        (GROUND, out, -0.8),
        (GROUND, out, -0.5),
        (GROUND, out, -0.2),
    ] {
        b.switch(Switch {
            p: sense,
            n: GROUND,
            control: Some((p, n)),
            threshold,
            hysteresis: 0.,
            ron: 100.,
            roff: 1e9,
            on: false,
        });
    }
    let config = Config {
        method,
        initial_step: h,
        max_step: h,
        adaptive: false,
        osdi_workers: workers,
        atol: 1e-11,
        rtol: 1e-10,
        ..Default::default()
    };
    let sim = Simulator::new(b.build().unwrap(), config, vec![], false).unwrap();
    Cell {
        sim,
        drive,
        timer,
        supply,
    }
}

const METHODS: [Method; 5] = [
    Method::BackwardEuler,
    Method::Gear2,
    Method::Trapezoidal,
    Method::SpiceTrap,
    Method::TrBdf2,
];

struct Measurement {
    tape: CellTape,
    value: f64,
    drive: Node,
    objective: Vec<f64>,
    gradient: Vec<f64>,
}

fn record(method: Method, i: usize, drive_v: f64, workers: usize, h: f64) -> Measurement {
    let Cell {
        mut sim,
        drive,
        timer,
        supply,
    } = inverter(method, drive_v, workers, h);
    let mut objective = vec![-0.; sim.x.len()];
    let (tape, value) = if i < 4 {
        let tape = CellTape::record_to_section(&mut sim, 1.5 * NS, GuardId::Switch(i), Logic::High)
            .unwrap();
        assert_eq!(tape.path().events.len(), i + 1);
        for (k, event) in tape.path().events.iter().enumerate() {
            assert_eq!(
                event,
                &Event::Guard {
                    id: GuardId::Switch(k),
                    level: Logic::High
                }
            );
        }
        assert!((NS * sim.voltage(timer) - sim.time).abs() < 1e-19);
        objective[timer.0] = NS;
        (tape, sim.time)
    } else {
        // Instantaneous power delivered by the 1 V supply at a fixed strobe.
        let tape = CellTape::record(&mut sim, 0.947 * NS, &[], |_, _| vec![]).unwrap();
        objective[supply.0] = -1.;
        (tape, -sim.x[supply.0])
    };
    Measurement {
        tape,
        value,
        drive,
        objective,
        gradient: vec![],
    }
}

fn metrics([input, early, mid, late, power]: [f64; 5]) -> [f64; 3] {
    [mid - input, late - early, power]
}

fn fixtures(workers: usize, h: f64) -> Vec<Measurement> {
    METHODS
        .into_iter()
        .flat_map(|method| (0..5).map(move |i| record(method, i, DRIVE, workers, h)))
        .collect()
}

// The reverse step is serial. Distribute independent objectives over real
// workers, preserving the order of the library table and of each reduction.
fn sweep(cases: &mut [Measurement], workers: usize, repeats: usize) {
    std::thread::scope(|scope| {
        let mut rest = cases;
        for lanes in (1..=workers).rev() {
            let (cases, tail) = rest.split_at_mut(rest.len().div_ceil(lanes));
            rest = tail;
            scope.spawn(move || {
                for _ in 0..repeats {
                    for case in &mut *cases {
                        case.gradient = case
                            .tape
                            .backward(&case.objective, case.tape.path())
                            .unwrap();
                    }
                }
            });
        }
    });
}

fn bits(cases: &[Measurement]) -> Vec<u64> {
    let mut words = Vec::new();
    for case in cases {
        words.push(case.value.to_bits());
        words.extend(case.gradient.iter().map(|v| v.to_bits()));
        for (t, x) in case.tape.samples() {
            words.push(t.to_bits());
            words.extend(x.iter().map(|v| v.to_bits()));
        }
    }
    words
}

fn compare(a: &[u64], b: &[u64]) {
    assert_eq!(a.len(), b.len());
    for (i, (x, y)) in a.iter().zip(b).enumerate() {
        assert_eq!(x, y, "cell result at word {i}");
    }
}

#[test]
fn delay_slew_power_match_finite_differences_and_workers() {
    let h = 9.7e-12;
    let mut cases = fixtures(1, h);
    sweep(&mut cases, 1, 1);
    let reference = bits(&cases);
    let delta = 2e-6;
    for (method, group) in METHODS.into_iter().zip(cases.as_chunks::<5>().0) {
        let grad = metrics(std::array::from_fn(|i| group[i].gradient[group[i].drive.0]));
        let [lo, hi] = [DRIVE - delta, DRIVE + delta].map(|v| {
            metrics(std::array::from_fn(|i| {
                let other = record(method, i, v, 1, h);
                other.tape.check_path(group[i].tape.path()).unwrap();
                other.value
            }))
        });
        for i in 0..3 {
            let fd = (hi[i] - lo[i]) / (2. * delta);
            assert!(lo[i] > 0. && hi[i] > 0. && fd.abs() > 1e-12);
            assert!(
                (grad[i] / fd - 1.).abs() < 2e-6,
                "{method:?} metric {i} adjoint {} FD {fd}",
                grad[i]
            );
        }
    }
    for workers in [1, 4, 8] {
        let mut replay = fixtures(workers, h);
        sweep(&mut replay, workers, 1);
        compare(&reference, &bits(&replay));
    }
}

// Build the same test file on 405dff43 with --release --no-run. Save its
// executable and export CELL_BASELINE with its path on the candidate.
// Timings exclude recording and compare medians of five batches of 75 pulls.
// flock -x /tmp/zams-bench.lock cargo test --offline --locked --release \
//   -p zams-solve --test v0490_analysis_suite -- v0490_adjoint_cell_turbo:: --ignored --nocapture
#[test]
#[ignore = "paired release wall times"]
fn paired_release() {
    use std::{process::Command, time::Instant};
    let baseline = std::env::var_os("CELL_BASELINE").map(|exe| {
        let output = Command::new(exe)
            .env_remove("CELL_BASELINE")
            .env("CELL_EMIT_BITS", "1")
            .args(["--ignored", "--exact", "paired_release", "--nocapture"])
            .arg("v0490_adjoint_cell_turbo::paired_release")
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        String::from_utf8(output.stdout).unwrap()
    });
    let mut reference = Vec::new();
    for workers in [1, 4, 8] {
        let mut cases = fixtures(workers, 2.3e-12);
        sweep(&mut cases, workers, 1);
        let mut times = [0; 5];
        for t in &mut times {
            let start = Instant::now();
            sweep(&mut cases, workers, 3);
            *t = start.elapsed().as_nanos();
        }
        times.sort_unstable();
        let ns = times[2];
        let words = bits(&cases);
        if workers == 1 {
            reference = words;
        } else {
            compare(&reference, &words);
        }
        let key = format!("{workers}T ");
        if let Some(base) = &baseline {
            let row = base.lines().find_map(|r| r.strip_prefix(&key)).unwrap();
            let old: u128 = row.parse().unwrap();
            println!(
                "{key}backward baseline {old} ns optimized {ns} ns {:.3}×",
                old as f64 / ns as f64
            );
        } else {
            println!("\n{key}{ns}");
        }
    }
    if let Some(base) = baseline {
        let words = base.lines().find_map(|r| r.strip_prefix("bits ")).unwrap();
        let words: Vec<_> = words
            .split_whitespace()
            .map(|v| u64::from_str_radix(v, 16).unwrap())
            .collect();
        compare(&reference, &words);
    } else if std::env::var_os("CELL_EMIT_BITS").is_some() {
        use std::fmt::Write;
        let mut result = String::from("bits");
        for word in reference {
            write!(result, " {word:x}").unwrap();
        }
        println!("{result}");
    }
}

#[test]
fn rejects_unresolved_crossings_and_nonfinite_data() {
    let build = || inverter(Method::TrBdf2, DRIVE, 1, 9.7e-12).sim;
    let section = |mut sim, until| {
        CellTape::record_to_section(&mut sim, until, GuardId::Switch(0), Logic::High)
    };
    assert!(matches!(
        section(build(), 0.1 * NS),
        Err(CellError::PathChanged(0))
    ));
    let mut flat = inverter(Method::BackwardEuler, 0., 1, 9.7e-12).sim;
    flat.circuit.switch_mut(0).threshold = 0.;
    assert!(matches!(section(flat, NS), Err(CellError::Grazing(0))));
    // The forward map supplies only two endpoints. The reverse sweep has
    // the full Gear history and must remain usable after the failed request.
    let gear = record(Method::Gear2, 1, DRIVE, 1, 9.7e-12);
    assert!(matches!(
        gear.tape.monodromy(zams_solve::floquet::Boundary::Periodic),
        Err(CellError::Solver(_))
    ));
    assert!(gear
        .tape
        .backward(&gear.objective, gear.tape.path())
        .is_ok());
    let case = record(Method::TrBdf2, 3, DRIVE, 1, 9.7e-12);
    let mut expected = case.tape.path().clone();
    expected.events.pop();
    assert_eq!(
        case.tape.backward(&case.objective, &expected),
        Err(CellError::PathChanged(3))
    );
    expected
        .events
        .extend_from_slice(&case.tape.path().events[2..]);
    assert_eq!(
        case.tape.backward(&case.objective, &expected),
        Err(CellError::PathChanged(3))
    );
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut obj = case.objective.clone();
        obj[case.drive.0] = bad;
        assert!(matches!(
            case.tape.backward(&obj, case.tape.path()),
            Err(CellError::Solver(_))
        ));
        let mut sim = build();
        std::sync::Arc::make_mut(&mut sim.x)[case.drive.0] = bad;
        assert!(matches!(section(sim, NS), Err(CellError::Solver(_))));
        let mut sim = build();
        sim.circuit.switch_mut(0).threshold = bad;
        assert!(section(sim, NS).is_err());
    }
}

#[test]
fn unrelated_and_coincident_landings_have_no_ordered_derivative() {
    use zams_solve::{
        api::{AmsDriverHandle, AmsSignalId},
        cross, Threshold,
    };
    let sim = inverter(Method::BackwardEuler, DRIVE, 1, 0.1 * NS).sim;
    let gate = sim.circuit.node("gate").unwrap();
    let driver = AmsDriverHandle {
        net: AmsSignalId(0),
        ordinal: 0,
    };
    // A passive 49% publication is inside the step ending on the invasive
    // input 50% guard. The tape cannot differentiate it as the 50% event.
    let monitor = cross(
        gate,
        Threshold::Absolute {
            low: 0.49,
            high: 0.49,
        },
        7,
        0,
        driver,
    );
    let mut sim = Simulator::new(sim.circuit, sim.config, vec![monitor], false).unwrap();
    let id = GuardId::Monitor {
        part: 7,
        slot: 0,
        driver,
    };
    let section = CellTape::record_to_section(&mut sim, NS, id, Logic::High);
    assert!(matches!(section, Err(CellError::PathChanged(0))));
    assert!((sim.voltage(gate) - 0.5).abs() < 1e-10);

    let Cell { mut sim, timer, .. } = inverter(Method::BackwardEuler, 1., 1, 9.7e-12);
    let sw = sim.circuit.switch_mut(1);
    sw.control = Some((timer, GROUND));
    sw.threshold = 0.5;
    let r = CellTape::record(&mut sim, NS, &[], |_, _| vec![]);
    assert!(matches!(r, Err(CellError::PathChanged(1))));
}

// Uncached one-stage reference in release arithmetic order. Restamp both
// endpoints and factor from scratch, including when G changes with Vgs.
#[test]
fn fresh_backward_euler_matches_every_initial_component() {
    use zams_solve::adjoint::step_linearize;

    let Cell {
        mut sim, supply, ..
    } = inverter(Method::BackwardEuler, DRIVE, 1, 7.3e-12);
    for i in 0..4 {
        sim.circuit.switch_mut(i).control = None;
    }
    let tape = CellTape::record(&mut sim, 0.973 * NS, &[], |_, _| vec![]).unwrap();
    assert!(tape.path().events.is_empty());
    let samples: Vec<_> = tape.samples().collect();
    let mut rhs = vec![-0.; sim.x.len()];
    rhs[supply.0] = -1.;
    let actual = tape.backward(&rhs, tape.path()).unwrap();
    for pair in samples.windows(2).rev() {
        let ((t0, x0), (t1, x1)) = (pair[0], pair[1]);
        let alpha = 1. / (t1 - t0);
        let (_, left_q) = sim.circuit.transient_jacobians(t0, x0).unwrap();
        let (f, q) = sim.circuit.transient_jacobians(t1, x1).unwrap();
        let lu = step_linearize(&f, &q, alpha, &[]).unwrap();
        lu.solve_transpose(&mut rhs, &mut vec![0.; sim.x.len()]);
        let mut left = vec![0.; sim.x.len()];
        for (i, &v) in rhs.iter().enumerate() {
            for &(j, a) in left_q.row(i) {
                left[j] += a * (alpha * v);
            }
        }
        rhs = left;
    }
    for (a, b) in actual.iter().zip(rhs) {
        assert_eq!(a.to_bits(), b.to_bits());
    }
}

#[test]
fn repeated_crossings_preserve_hysteresis_and_time_derivatives() {
    // The source has explicit time dependence at moving mesh points. Each
    // change of contact state starts a different linear RC segment.
    let trace = |v, method| {
        let mut b = CircuitBuilder::new();
        let x = b.node("storage");
        b.ic(x, v);
        b.capacitor(x, GROUND, 1e-12);
        b.smooth_current(GROUND, x, |t| (5e-4 + 2e4 * t, 2e4));
        b.switch(Switch {
            p: x,
            n: GROUND,
            control: Some((x, GROUND)),
            threshold: 0.5,
            hysteresis: 0.1,
            ron: 500.,
            roff: 1e6,
            on: false,
        });
        let config = Config {
            method,
            initial_step: 12.3e-12,
            max_step: 12.3e-12,
            adaptive: false,
            atol: 1e-11,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build().unwrap(), config, vec![], false).unwrap();
        let tape = CellTape::record(&mut sim, 2.4 * NS, &[], |_, _| vec![]).unwrap();
        (tape, sim.voltage(x))
    };
    for method in METHODS {
        let (tape, _) = trace(0.1, method);
        assert_eq!(
            tape.path().events,
            [Logic::High, Logic::Low, Logic::High, Logic::Low].map(|level| Event::Guard {
                id: GuardId::Switch(0),
                level,
            })
        );
        let grad = tape.backward(&[1.], tape.path()).unwrap()[0];
        let [lo, hi] = [0.1 - 1e-6, 0.1 + 1e-6].map(|v| {
            let (replay, val) = trace(v, method);
            replay.check_path(tape.path()).unwrap();
            val
        });
        let fd = (hi - lo) / 2e-6;
        assert!((grad / fd - 1.).abs() < 2e-6, "{method:?} {grad} vs {fd}");
    }
}
