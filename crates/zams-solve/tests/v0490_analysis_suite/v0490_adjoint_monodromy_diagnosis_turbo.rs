//! Build this target with --release --no-run on 405dff43 and keep the test executable.
//! Then run the candidate with the same toolchain and flags.
//! ```sh
//! V0490_BASELINE=/path/to/saved/executable flock -x /tmp/zams-bench.lock \
//!   cargo test --offline --locked --release -p zams-solve \
//!   --test v0490_analysis_suite -- v0490_adjoint_monodromy_diagnosis_turbo:: --ignored --nocapture
//! ```
use std::{hint::black_box, process::Command, thread, time::Instant};
use zams_solve::{
    adjoint::{CellTape, GuardId},
    floquet::{BlochEntry, Boundary, Monodromy},
    linear::Backend,
    Circuit, CircuitBuilder, Config, ConstraintAnalysis, Logic, Method, Node, RowId, Simulator,
    Source, SourceLine, Switch, GAMMA, GROUND,
};

fn simulator(b: CircuitBuilder, workers: usize, steps: usize, method: Method) -> Simulator {
    let config = Config {
        method,
        osdi_workers: workers,
        initial_step: 1. / steps as f64,
        max_step: 1. / steps as f64,
        adaptive: false,
        ..Config::default()
    };
    Simulator::new(b.build().unwrap(), config, vec![], false).unwrap()
}

// A fixed point at zero, two charge projections and an asymmetric coupling.
fn record(workers: usize, steps: usize, initial: &[f64]) -> CellTape {
    let mut b = CircuitBuilder::new();
    let mut prev = GROUND;
    for (i, &v) in initial.iter().enumerate() {
        let p = b.node(&format!("x{i}"));
        b.ic(p, v);
        b.capacitor(p, GROUND, 1. + i as f64 / 32.);
        b.resistor(p, GROUND, 2.);
        if i > 0 {
            b.resistor(prev, p, 4.);
            b.vccs(p, GROUND, prev, GROUND, 0.125);
        }
        prev = p;
    }
    let sw = b.switch(Switch {
        p: prev,
        n: GROUND,
        control: None,
        ron: 1.,
        roff: 16.,
        threshold: 0.,
        hysteresis: 0.,
        on: false,
    });
    let mut sim = simulator(b, workers, steps, Method::TrBdf2);
    CellTape::record(&mut sim, 1., &[0.25, 0.75], |i, _| vec![(sw, i == 0)]).unwrap()
}

fn bank(workers: usize, size: usize) -> Circuit {
    let mut b = CircuitBuilder::new();
    let mut pins = Vec::new();
    for i in 0..size {
        let p = b.node(&format!("p{i}"));
        b.named_voltage(
            &format!("v{i}"),
            p,
            GROUND,
            Source::Dc(1.),
            Default::default(),
        )
        .unwrap();
        pins.push(p);
    }
    // Both pairs conflict. Preserve the first witness even though the next is larger.
    for (i, value) in [1.25, 8.].into_iter().enumerate() {
        b.named_voltage(
            &format!("dup{i}"),
            pins[i],
            GROUND,
            Source::Dc(value),
            Default::default(),
        )
        .unwrap();
    }
    let floating = b.node("floating");
    b.capacitor(floating, GROUND, 1.);
    let c = b.build().unwrap();
    c.set_osdi_workers(workers);
    c
}

fn direction(n: usize, k: usize) -> Vec<f64> {
    (0..n)
        .map(|i| ((i * 3 + k * 5) % 17) as f64 / 8. - 1.)
        .collect()
}

fn products(map: &Monodromy, k: usize) -> Vec<u64> {
    let v = direction(map.dimension(), k);
    let w = direction(map.dimension(), k + 1);
    let (x, time) = map.apply_with_time(&v).unwrap();
    let y = map.apply_transpose(&w).unwrap();
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    assert!((dot(&x, &w) - dot(&v, &y)).abs() < 1e-9);
    x.into_iter()
        .chain(y)
        .chain([time])
        .map(f64::to_bits)
        .collect()
}

// The gate voltage rises at one volt per second, so dT/dVgate = -1.
fn guard_map(workers: usize, method: Method) -> Monodromy {
    let mut b = CircuitBuilder::new();
    let gate = b.node("gate");
    let out = b.node("out");
    for p in [gate, out] {
        b.capacitor(p, GROUND, 1.);
        b.current(GROUND, p, Source::Dc(1.));
    }
    let id = b.switch(Switch {
        p: out,
        n: GROUND,
        control: Some((gate, GROUND)),
        ron: 0.5,
        roff: 2.,
        threshold: 0.41,
        hysteresis: 0.,
        on: false,
    });
    let mut sim = simulator(b, workers, 16, method);
    let tape = CellTape::record_to_section(&mut sim, 1., GuardId::Switch(id), Logic::High).unwrap();
    tape.monodromy(Boundary::Periodic).unwrap()
}

// Use independent callers of the same immutable factors.
fn snapshot(workers: usize) -> Vec<u64> {
    let tape = record(workers, 64, &[0.; 12]);
    let map = tape.monodromy(Boundary::Periodic).unwrap();
    let bloch = tape
        .monodromy(Boundary::Bloch {
            k: 0.73,
            entries: &[BlochEntry {
                row: Node(1),
                column: Node(0),
                offset: 1,
            }],
        })
        .unwrap();
    let mut words = thread::scope(|s| {
        let (map, bloch) = (&map, &bloch);
        let jobs: Vec<_> = (0..workers)
            .map(|i| {
                s.spawn(move || {
                    (i * 8 / workers..(i + 1) * 8 / workers)
                        .flat_map(|k| products(map, k).into_iter().chain(products(bloch, k)))
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        jobs.into_iter()
            .flat_map(|j| j.join().unwrap())
            .collect::<Vec<_>>()
    });
    for method in [Method::BackwardEuler, Method::TrBdf2, Method::Trapezoidal] {
        let guard = guard_map(workers, method);
        let (v, dt) = guard.apply_with_time(&[1., 0.]).unwrap();
        assert!(v[0].abs() < 1e-9 && (dt + 1.).abs() < 1e-9);
        words.extend(products(&guard, 0));
    }
    let c = bank(workers, 256);
    let e = c.initial_dc_evidence().unwrap();
    assert_eq!(e.floating_nodes, [c.node("floating").unwrap()]);
    let hall = e.structural_singularity.unwrap();
    let first = ["v0", "dup0"].map(|name| c.branch(name).unwrap());
    assert_eq!(hall.columns, first.map(|n| n.0));
    assert_eq!(hall.rows, [c.node("p0").unwrap().0]);
    assert_eq!(hall.unmatched, first[1].0);
    for analysis in [ConstraintAnalysis::Dc, ConstraintAnalysis::Transient] {
        let conflict = c.ideal_constraint_conflict(0., analysis).unwrap();
        assert_eq!(conflict.contradiction.to_bits(), 0.25_f64.to_bits());
        assert_eq!(conflict.terms.len(), 2);
        for (i, t) in conflict.terms.iter().enumerate() {
            assert_eq!(t.row, first[i]);
            assert_eq!(t.origin, ["v0", "dup0"][i]);
            assert_eq!(t.weight, [-1., 1.][i]);
            words.extend([t.rhs.to_bits(), t.weight.to_bits()]);
            for &(n, a) in &t.coefficients {
                words.extend([n.0 as u64, a.to_bits()]);
            }
        }
        assert!(c.ideal_constraint_conflict(f64::NAN, analysis).is_none());
    }
    check_ranking(workers);
    words
}

fn scalar(method: Method, gain: f64, steps: usize) -> CellTape {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.capacitor(p, GROUND, 1.);
    b.vccs(p, GROUND, p, GROUND, gain);
    let mut sim = simulator(b, 1, steps, method);
    CellTape::record(&mut sim, 1., &[], |_, _| vec![]).unwrap()
}

fn check_degenerate_steps() {
    let empty = record(1, 4, &[]).monodromy(Boundary::Periodic).unwrap();
    assert_eq!(empty.dimension(), 0);
    assert_eq!(empty.apply_with_time(&[]).unwrap(), (vec![], 0.));
    assert!(empty.apply_transpose(&[]).unwrap().is_empty());
    let gear = scalar(Method::Gear2, 0.5, 8);
    assert!(gear.monodromy(Boundary::Periodic).is_err());

    // At k = pi the two seam stamps are conjugates. Eliminating the first
    // two unit pivots cancels the last diagonal (-2) exactly.
    let mut b = CircuitBuilder::new();
    let [x, y, z] = ["left", "right", "center"].map(|s| b.node(s));
    for p in [x, y] {
        b.capacitor(p, GROUND, 1.);
        b.vccs(p, GROUND, z, GROUND, 1.);
        b.vccs(z, GROUND, p, GROUND, 1.);
    }
    b.capacitor(z, GROUND, 1.);
    b.vccs(z, GROUND, z, GROUND, -3.);
    let mut sim = simulator(b, 1, 1, Method::BackwardEuler);
    let tape = CellTape::record(&mut sim, 1., &[], |_, _| vec![]).unwrap();
    let entries = [(x, 1), (y, -1)].map(|(column, offset)| BlochEntry {
        row: z,
        column,
        offset,
    });
    tape.monodromy(Boundary::Periodic).unwrap();
    let err = tape
        .monodromy(Boundary::Bloch {
            k: std::f64::consts::PI,
            entries: &entries,
        })
        .err()
        .unwrap();
    assert!(err.to_string().contains("singular"), "{err}");

    // The second BE step drops the first algebraic voltage. Its own output
    // would be finite even after overflow at the first step. In reverse
    // the uncoupled third row has no charge history to carry an infinity.
    let mut b = CircuitBuilder::new();
    let [p, q, r] = ["p", "q", "r"].map(|s| b.node(s));
    b.capacitor(p, GROUND, 1.);
    b.resistor(p, GROUND, 0.5);
    b.resistor(q, GROUND, 4.);
    b.vccs(q, GROUND, p, GROUND, -2.);
    b.resistor(r, GROUND, 4.);
    let mut sim = simulator(b, 1, 2, Method::BackwardEuler);
    let tape = CellTape::record(&mut sim, 1., &[], |_, _| vec![]).unwrap();
    let map = tape.monodromy(Boundary::Periodic).unwrap();
    assert!(map.apply(&[0.375 * f64::MAX, 0., 0.]).is_err());
    assert!(map.apply_transpose(&[0., 0., f64::MAX]).is_err());
    assert_eq!(map.apply(&[1., 0., 0.]).unwrap(), [0.25, 2., 0.]);
}

fn check_ranking(workers: usize) {
    // Finite endpoints overflow in interpolation. Equal non-finite scores
    // must keep MNA order, even when the names sort differently.
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let ids = [3, 0, 2, 1];
    for i in ids {
        let wave = Source::Pwl(vec![(0., -f64::MAX), (1., f64::MAX)]);
        let row = b
            .named_voltage(&format!("v{i}"), p, GROUND, wave, Default::default())
            .unwrap();
        b.record_source_line(
            row,
            SourceLine {
                file: std::path::Path::new("paths.sp").into(),
                line: i + 1,
            },
        );
    }
    let mut c = b.build().unwrap();
    c.set_osdi_workers(workers);
    c.enable_convergence_trace();
    assert!(c
        .ideal_constraint_conflict(0.5, ConstraintAnalysis::Dc)
        .is_none());
    let failure = c.dc(0.5, &Backend::Auto).unwrap_err().to_string();
    assert!(
        failure.contains("columns [i(v3) at paths.sp:4, i(v0) at paths.sp:1], rows [p]"),
        "{failure}"
    );
    let rows = c.convergence_trace().residuals;
    assert_eq!(rows.len(), ids.len());
    for (r, id) in rows.iter().zip(ids) {
        assert!(matches!(&r.row, RowId::Branch(name) if *name == format!("v{id}")));
        assert_eq!(r.residual.to_bits(), f64::NEG_INFINITY.to_bits());
        assert_eq!(r.ratio.to_bits(), f64::INFINITY.to_bits());
    }
}

#[test]
fn same_machine_parity_and_finite_differences() {
    let reference = snapshot(1);
    for workers in [4, 8] {
        assert_eq!(snapshot(workers), reference, "{workers} workers");
    }
    check_degenerate_steps();
    // Reproduce the scalar TR-BDF2 recurrence, including the two different
    // rounding orders of the forward and transposed triangular solves.
    let map = scalar(Method::TrBdf2, 0.5, 16)
        .monodromy(Boundary::Periodic)
        .unwrap();
    let alpha = 2. / (GAMMA / 16.);
    let w = 1. / (GAMMA * (2. - GAMMA));
    let (a, b, d) = (alpha * (1. - w), alpha * w, alpha + 0.5);
    let (mut x, mut y) = (0.625, 0.625);
    for _ in 0..16 {
        let mid = (alpha - 0.5) * x / d;
        x = (a * x + b * mid) / d;
        let z = y / d;
        y = a * z + (alpha - 0.5) * (b * z / d);
    }
    assert_eq!(map.apply(&[0.625]).unwrap()[0].to_bits(), x.to_bits());
    assert_eq!(
        map.apply_transpose(&[0.625]).unwrap()[0].to_bits(),
        y.to_bits()
    );
    for bad in [&[][..], &[f64::INFINITY], &[f64::NAN], &[1., 2.]] {
        assert!(map.apply(bad).is_err());
        assert!(map.apply_transpose(bad).is_err());
    }

    let map = record(1, 16, &[0.; 8])
        .monodromy(Boundary::Periodic)
        .unwrap();
    let v = direction(8, 0);
    let endpoint = |eps: f64| {
        let init: Vec<_> = v.iter().map(|x| x * eps).collect();
        record(1, 16, &init).samples().last().unwrap().1.to_vec()
    };
    let h = 1. / 64.;
    let dx = map.apply(&v).unwrap();
    for ((x, plus), minus) in dx.iter().zip(endpoint(h)).zip(endpoint(-h)) {
        assert!((x - (plus - minus) / (2. * h)).abs() < 1e-9);
    }

    let empty = CircuitBuilder::new().build().unwrap();
    assert!(empty
        .ideal_constraint_conflict(0., ConstraintAnalysis::Dc)
        .is_none());
    let e = empty.initial_dc_evidence().unwrap();
    assert!(e.floating_nodes.is_empty() && e.structural_singularity.is_none());
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.voltage(p, GROUND, Source::Dc(f64::MAX));
    b.voltage(p, GROUND, Source::Dc(-f64::MAX));
    assert!(b
        .build()
        .unwrap()
        .ideal_constraint_conflict(0., ConstraintAnalysis::Dc)
        .is_none());
}

fn sample(workers: usize) -> [u128; 4] {
    let tape = record(workers, 64, &[0.; 12]);
    let map = tape.monodromy(Boundary::Periodic).unwrap();
    let v = direction(map.dimension(), 0);
    let c = bank(workers, 256);
    let time = |count, run: &mut dyn FnMut()| {
        let start = Instant::now();
        for _ in 0..count {
            run();
        }
        start.elapsed().as_nanos()
    };
    // Keep batches short so a scheduler pause affects one sample.
    [
        time(2, &mut || {
            black_box(tape.monodromy(Boundary::Periodic).unwrap());
        }),
        time(64, &mut || {
            black_box(map.apply(black_box(&v)).unwrap());
        }),
        time(64, &mut || {
            black_box(map.apply_transpose(black_box(&v)).unwrap());
        }),
        time(12, &mut || {
            black_box(
                c.ideal_constraint_conflict(0., ConstraintAnalysis::Dc)
                    .unwrap(),
            );
            black_box(c.initial_dc_evidence().unwrap());
        }),
    ]
}

#[test]
#[ignore = "paired release timings under flock -x /tmp/zams-bench.lock"]
fn paired_release() {
    let reference = snapshot(1);
    for workers in [4, 8] {
        assert_eq!(snapshot(workers), reference);
    }
    let Some(exe) = std::env::var_os("V0490_BASELINE") else {
        println!("bits {reference:x?}");
        for workers in [1, 4, 8] {
            let [a, b, c, d] = sample(workers);
            println!("ns {a} {b} {c} {d}");
        }
        return;
    };
    let expected = format!("bits {reference:x?}");
    let current = || [1, 4, 8].map(sample);
    let original = || {
        let out = Command::new(&exe)
            .env_remove("V0490_BASELINE")
            .args(["--ignored", "--exact", "paired_release", "--nocapture"])
            .arg("v0490_adjoint_monodromy_diagnosis_turbo::paired_release")
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let stdout = String::from_utf8(out.stdout).unwrap();
        assert!(
            stdout.lines().any(|l| l.ends_with(&expected)),
            "release output mismatch"
        );
        let mut times = stdout.lines().filter_map(|s| s.strip_prefix("ns "));
        std::array::from_fn::<_, 3, _>(|_| {
            let mut fields = times.next().unwrap().split_whitespace();
            std::array::from_fn::<u128, 4, _>(|_| fields.next().unwrap().parse().unwrap())
        })
    };
    // Reverse the order on alternate pairs to limit clock drift and warm-up bias.
    const PAIRS: usize = 21;
    let runs = std::array::from_fn::<_, PAIRS, _>(|i| {
        if i % 2 == 0 {
            (original(), current())
        } else {
            let new = current();
            (original(), new)
        }
    });
    println!("Median of {PAIRS} release pairs on identical inputs, 405dff43 then candidate");
    for (i, workers) in [1, 4, 8].into_iter().enumerate() {
        for (j, label) in ["2 builds", "64 forward", "64 transpose", "12 diagnoses"]
            .iter()
            .enumerate()
        {
            let median = |mut t: [u128; PAIRS]| {
                t.sort_unstable();
                t[PAIRS / 2] as f64 / 1e6
            };
            let old = median(runs.map(|r| r.0[i][j]));
            let new = median(runs.map(|r| r.1[i][j]));
            println!(
                "{workers}T {label} {old:.6} ms -> {new:.6} ms ({:.3}×)",
                old / new
            );
        }
    }
}
