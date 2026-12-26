//! With the three device sources at 405dff43, build this standalone test using
//! `cargo test --offline --locked --release -p zams-solve --test v0490_device_mos1_jfet_turbo --no-run`.
//! Copy the reported executable to a separate path. Run the candidate on the
//! same host and toolchain. Each result is the median of seven alternating pairs.
//! ```sh
//! MOS1_JFET_BASELINE=/path/to/saved-test flock -x /tmp/zams-bench.lock \
//!   cargo test --offline --locked --release -p zams-solve \
//!   --test v0490_circuits_suite -- v0490_device_mos1_jfet_turbo:: --ignored --nocapture
//! ```
use std::{hint::black_box, process::Command, time::Instant};
use zams_solve::{
    parse_netlist, Circuit, Config, DeviceEval, EvalPoint, LocalStamp, Method, Mos1, MosType, Node,
    Simulator,
};

fn point(x: &[f64], tran: bool) -> EvalPoint<'_> {
    EvalPoint {
        x,
        time: 0.,
        init_lim: false,
        enable_lim: false,
        tran,
    }
}

fn mos(kind: MosType, gamma: f64, xqc: f64) -> Mos1 {
    let mut m = Mos1::new(kind, Node(0), Node(1), Node(2), Node(3));
    m.vth = 0.5;
    m.xqc = xqc;
    m.gamma = gamma;
    m
}

fn jfets(kind: &str, params: &str, count: usize) -> Circuit {
    let mut deck = format!(".options gmin=0\n.model ch {kind}(vto=-2 lambda=.03 {params})\n");
    for i in 0..count {
        deck.push_str(&format!("J{i} d g s ch m=2\n"));
    }
    let c = parse_netlist(&deck).unwrap();
    assert_eq!(["d", "g", "s"].map(|p| c.node(p).unwrap().0), [0, 1, 2]);
    c
}

fn circuit_stamp(c: &Circuit, x: &[f64]) -> LocalStamp {
    let (g, cap) = c.transient_jacobians(0., x).unwrap();
    let mut s = LocalStamp {
        f: c.flow(0., x).unwrap(),
        q: c.charges(x).unwrap(),
        ..Default::default()
    };
    for i in 0..x.len() {
        for j in 0..x.len() {
            s.jf.push(g.get(i, j));
            s.jq.push(cap.get(i, j));
        }
    }
    s
}

fn bits(s: &LocalStamp) -> impl Iterator<Item = u64> + '_ {
    s.f.iter()
        .chain(&s.q)
        .chain(&s.jf)
        .chain(&s.jq)
        .chain(&s.dq_dt)
        .map(|v| v.to_bits())
}

fn close(a: f64, b: f64, rel: f64, abs: f64) {
    assert!(
        (a - b).abs() <= abs + rel * a.abs().max(b.abs()),
        "{a:e} vs {b:e}"
    );
}

// Check both orientations, including the row and column permutations. Meyer AC
// supplies differential capacitances, so only differentiate its matrix.
fn check<const N: usize>(
    mut x: [f64; N],
    eval: impl Fn([f64; N]) -> LocalStamp,
    ac: Option<&Mos1>,
) {
    let flip = |i| [2, 1, 0, 3][i];
    let a = eval(x);
    x.swap(0, 2);
    let b = eval(x);
    for (f, r, tol) in [
        (&a.f, &b.f, 1e-18),
        (&a.q, &b.q, 1e-26),
        (&a.jf, &b.jf, 1e-18),
        (&a.jq, &b.jq, 1e-26),
    ] {
        for (i, &v) in f.iter().enumerate() {
            let j = if f.len() == N {
                flip(i)
            } else {
                N * flip(i / N) + flip(i % N)
            };
            close(v, r[j], 2e-13, tol);
        }
    }
    for s in [&b, &a] {
        let h = 2e-6;
        for axis in 0..N {
            let [lo, hi] = [-h, h].map(|d| {
                let mut y = x;
                y[axis] += d;
                eval(y)
            });
            let fd = |a, b| (b - a) / (2. * h);
            for i in 0..N {
                close(s.jf[i * N + axis], fd(lo.f[i], hi.f[i]), 2e-8, 2e-12);
                if ac.is_none_or(|m| m.ac_charge_integrable()) {
                    close(
                        s.jq[i * N + axis],
                        fd(lo.q[i], hi.q[i]),
                        2e-8,
                        if N == 3 { 2e-21 } else { 5e-23 },
                    );
                }
            }
            if let Some(m) = ac {
                let mut part = LocalStamp::default();
                assert!(m.ac_jacobian_partial(&x, axis, &mut part));
                for i in 0..N * N {
                    close(part.jf[i], fd(lo.jf[i], hi.jf[i]), 5e-8, 2e-12);
                    close(part.jq[i], fd(lo.jq[i], hi.jq[i]), 5e-8, 5e-23);
                }
            }
        }
        x.swap(0, 2);
    }
}

const BIASES: [[f64; 4]; 8] = [
    [0.2, 0.1, 0., -0.2],
    [0.125, 1.125, 0., -0.25],
    [1.25, 1., 0., 0.],
    [0., 1.1, 0.15, -0.3],
    [0.01, 0.49, 0., 0.],
    [0., 0.83, 1., -0.15],
    [0.5, 0.5, 0., 0.05],
    [0., 1.25, 0., 0.],
];

fn sweep(start: usize, biases: &[[f64; 4]]) -> Vec<u64> {
    let mut rows = vec![Vec::new(); biases.len()];
    let mut stamps = vec![LocalStamp::default(); biases.len()];
    for stamp in &mut stamps {
        stamp.clear(7);
        stamp.dq_dt.push(1.);
    }
    let mut scalar = LocalStamp::default();
    for (kind, sign, name) in [(MosType::Nmos, 1., "njf"), (MosType::Pmos, -1., "pjf")] {
        let mut models = [
            mos(kind, 0., 0.4),
            mos(kind, 0.35, 0.8),
            mos(kind, 0.4, 0.4),
            Mos1::level1(kind, [Node(0), Node(1), Node(2), Node(3)]),
        ];
        models[1].multiplier = 3.;
        models[2].mj = 0.33;
        models[2].js = 0.01;
        models[2].ad = 1e-12;
        models[2].asrc = 2e-12;
        for tran in [false, true] {
            for shift in 0..models.len() {
                let mut lanes: Vec<_> = stamps
                    .iter_mut()
                    .zip(biases)
                    .enumerate()
                    .map(|(i, (out, x))| {
                        (
                            &models[(start + i + shift) % models.len()],
                            x.map(|v| sign * v),
                            out,
                        )
                    })
                    .collect();
                Mos1::evaluate_batch(&mut lanes, tran);
                for ((m, x, out), result) in lanes.into_iter().zip(&mut rows) {
                    m.evaluate(&point(&x, tran), &mut scalar);
                    assert!(bits(&scalar).eq(bits(out)), "{x:?}");
                    assert!(out.dq_dt.is_empty());
                    for word in bits(out) {
                        if f64::from_bits(word).is_nan() {
                            assert_eq!(word, f64::NAN.to_bits());
                        }
                        result.push(word);
                    }
                    if !tran && x.iter().all(|v| v.abs() < 1e6) {
                        for axis in 0..4 {
                            assert!(m.ac_jacobian_partial(&x, axis, &mut scalar));
                            result.extend(bits(&scalar));
                        }
                    }
                }
            }
        }
        for params in ["", "b=.8 cgd=3p cgs=5p", "rd=15 rs=20 cgd=2p cgs=2p"] {
            let c = jfets(name, params, 1);
            let n = c.initial().len();
            for (&[d, g, s, _], result) in biases.iter().zip(&mut rows) {
                if !(d.abs() < 1e6 && g.abs() < 1e6 && s.abs() < 1e6) {
                    continue;
                }
                let x = [d, g - 1.5, s, d + 0.01, s - 0.01].map(|v| sign * v);
                result.extend(bits(&circuit_stamp(&c, &x[..n])));
            }
        }
    }
    rows.into_iter().flatten().collect()
}

fn snapshot(workers: usize) -> Vec<u64> {
    let mut xs = BIASES.to_vec();
    for v in [0.5_f64.next_down(), 0.5, 0.5_f64.next_up()] {
        xs.extend([[1., v, 0., 0.], [v, 1., 0., 0.], [0., 1., v, 0.]]);
    }
    xs.extend([
        [-0., 1., 0., -0.],
        [f64::from_bits(1), 0.51, 0., 0.],
        [0.01, 0.503, 0., 0.],
        [0.125, 1., 0., 0.45],
        [0., -1., 1., 1.],
        [f64::MAX, f64::MAX, -f64::MAX, 1.],
        [f64::INFINITY, 0., 0., 0.],
        [0., f64::NAN, 1., 0.],
        [f64::NAN, 0., 0., 0.],
        [0., 1., 0., -f64::NAN],
        [0.25, 1.5, 0., 0.],
        [0.5, 1.5, 0., 0.],
        [0., 1.5, 0., 0.],
        [1., 2.05, 0., 0.],
        [0., 1., 0., 0.4],
        [0., 0.99, 0., 0.4],
        [0., 0.5, 0., 0.4],
        [0.25, -0.5, 0., 0.],
        [0.25, -0.25, 0., 0.],
    ]);
    xs.extend((0..64).map(|i| {
        let v = |n| f64::from((i * n) % 67) / 64.;
        [v(23), v(37) * 2. - 0.5, v(13), v(19) - 0.5]
    }));
    // Repartition the same sequence into full quads and different tails.
    std::thread::scope(|scope| {
        let tasks: Vec<_> = (0..workers)
            .map(|i| {
                let start = xs.len() * i / workers;
                let chunk = &xs[start..xs.len() * (i + 1) / workers];
                scope.spawn(move || sweep(start, chunk))
            })
            .collect();
        tasks.into_iter().flat_map(|t| t.join().unwrap()).collect()
    })
}

// Exercise the solver's own worker pool too. Eight full 128-device chunks
// plus a tail share the same rows while the drain sweeps through reversal.
fn mixed_transient() {
    let mut deck = String::from(
        "Vd d 0 pwl(0 0.8 1n -0.1 2n 0.8)
         Vg g 0 pwl(0 0.1 1n 1.1 2n 0.1)
         Vk k 0 -1.25
         .model mn nmos(level=1 vto=0.5 kp=100u gamma=0.2 cox=3m)
         .model jn njf(vto=-2 lambda=.03 cgd=3p cgs=5p)\n",
    );
    for i in 0..513 {
        deck.push_str(&format!("M{i} d g 0 0 mn w=10u l=1u\nJ{i} d k 0 jn\n"));
    }
    let circuit = parse_netlist(&deck).unwrap();
    let run = |osdi_workers| {
        let config = Config {
            osdi_workers,
            method: Method::TrBdf2,
            adaptive: false,
            initial_step: 2.5e-10,
            max_step: 2.5e-10,
            ..Config::default()
        };
        let mut sim =
            Simulator::new(circuit.worker_clone().unwrap(), config, vec![], true).unwrap();
        let mut words = Vec::new();
        while sim.time < 2e-9 {
            let step = sim.step(2e-9).unwrap().0;
            words.push(step.end.to_bits());
            for values in [
                &step.stage[..],
                &step.last,
                sim.accepted_charge(),
                sim.accepted_qdot(),
            ] {
                words.extend(values.iter().map(|v| v.to_bits()));
            }
        }
        words
    };
    let serial = run(1);
    for workers in [4, 8] {
        assert_eq!(serial, run(workers), "{workers}T transient");
    }
}

#[test]
fn device_physics_and_bit_parity() {
    for (kind, sign, name) in [(MosType::Nmos, 1., "njf"), (MosType::Pmos, -1., "pjf")] {
        // Unit beta, no modulation or junction current. Check the actual
        // cutoff and pinch-off values separately from the smooth FD points.
        let mut unit = mos(kind, 0., 0.8);
        unit.w = unit.l;
        unit.kp = 1.;
        unit.isat = 0.;
        unit.gmin = 0.;
        unit.lambda = 0.;
        for (vd, vg, id, gm, gd) in [
            (0.25, 0.5, 0., 0., 0.),
            (0., 1., 0., 0., 0.5),
            (0.25, 1., 0.09375, 0.25, 0.25),
            (0.5, 1., 0.125, 0.5, 0.),
            (1., 1., 0.125, 0.5, 0.),
        ] {
            for d in [0, 2] {
                let mut x = [0., sign * vg, 0., 0.];
                x[d] = sign * vd;
                let mut s = LocalStamp::default();
                unit.evaluate(&point(&x, true), &mut s);
                assert_eq!(
                    [s.f[d], s.jf[4 * d + 1], s.jf[4 * d + d]],
                    [sign * id, gm, gd]
                );
            }
        }
        unit.vth = f64::NAN;
        assert!(unit.validate_parameters().is_err());
        for xqc in [0.4, 0.8] {
            let mut m = mos(kind, 0.35, xqc);
            for x in [
                [0.12, 1.1, 0., -0.24],
                [0.9, 0.85, 0., -0.23],
                [0.01, 0.47, 0., -0.1],
            ] {
                check(
                    x.map(|v| sign * v),
                    |x| {
                        let mut s = LocalStamp::default();
                        m.evaluate(&point(&x, false), &mut s);
                        s
                    },
                    Some(&m),
                );
            }
            m.w = 0.;
            assert!(m.validate_parameters().is_err());
            m.w = 1e-6;
            for l in [0., f64::NAN] {
                m.l = l;
                assert!(m.validate_parameters().is_err());
            }
        }
        for params in ["", "b=.8 cgd=3p cgs=3p"] {
            let c = jfets(name, params, 1);
            for x in [[0.2, -0.6, 0.], [1.5, -1., 0.], [0.2, -2.4, 0.]] {
                check(x.map(|v| sign * v), |x| circuit_stamp(&c, &x), None);
            }
            assert!(c.flow(0., &[0., f64::NAN, 0.]).is_err());
            let reverse_gate = circuit_stamp(&c, &[sign * 1e200, -sign, 0.]);
            assert!(bits(&reverse_gate).all(|w| f64::from_bits(w).is_finite()));
        }
        let j = jfets(name, "is=0", 1);
        for gate in [-2.5, -2.] {
            let s = circuit_stamp(&j, &[sign, sign * gate, 0.]);
            assert!(s.f.iter().chain(&s.jf).all(|&v| v == 0.));
        }
        // Keep the overflow diagnostic even on the default square law.
        assert!(j.flow(0., &[0., sign * 1e155, 0.]).is_err());
    }
    let reference = snapshot(1);
    for workers in [4, 8] {
        let other = snapshot(workers);
        assert_eq!(reference.len(), other.len());
        for (i, (a, b)) in reference.iter().zip(other).enumerate() {
            assert_eq!(*a, b, "{workers}T at word {i}");
        }
    }
    mixed_transient();
}

const LABELS: [&str; 8] = [
    "MOS1 current",
    "Ward-Dutton",
    "Meyer AC",
    "MOS1 batch",
    "Ward-Dutton partial",
    "Meyer partial",
    "JFET + assembly",
    "JFET Cgs/Cgd + asm",
];

fn timings() -> [f64; LABELS.len()] {
    const COUNT: usize = 256;
    let mut m = mos(MosType::Nmos, 0.35, 0.4);
    let resist = Mos1::level1(m.kind, m.terminals);
    let mut meyer = m.clone();
    meyer.xqc = 0.8;
    m.multiplier = 3.;
    let mut stamps = vec![LocalStamp::default(); COUNT];
    let mut lanes: Vec<_> = stamps
        .iter_mut()
        .enumerate()
        .map(|(i, s)| (&m, BIASES[i % BIASES.len()], s))
        .collect();
    fn measure(mut pass: impl FnMut(usize)) -> f64 {
        for r in 0..16 {
            pass(r);
        }
        let start = Instant::now();
        for r in 0..1024 {
            pass(r);
        }
        start.elapsed().as_secs_f64() * 1e9 / (1024 * COUNT) as f64
    }
    let scalar = |dev: &Mos1, tran, partial| {
        let mut stamp = LocalStamp::default();
        measure(|_| {
            for i in 0..COUNT {
                let x = black_box(&BIASES[i % BIASES.len()]);
                if partial {
                    dev.ac_jacobian_partial(x, (i / BIASES.len()) % 4, &mut stamp);
                } else {
                    dev.evaluate(&point(x, tran), &mut stamp);
                }
                black_box(&stamp);
            }
        })
    };
    // Jfet is private. Amortize the public circuit call across COUNT parallel
    // instances, including the same matrix scatter in both release binaries.
    let jfet = |params| {
        let c = jfets("njf", params, COUNT);
        measure(|r| {
            let [d, g, s, _] = BIASES[r % BIASES.len()];
            black_box(
                c.transient_jacobians(0., black_box(&[d, g - 1.5, s]))
                    .unwrap(),
            );
        })
    };
    [
        scalar(&resist, false, false),
        scalar(&m, true, false),
        scalar(&meyer, false, false),
        measure(|_| Mos1::evaluate_batch(black_box(&mut lanes), true)),
        scalar(&m, false, true),
        scalar(&meyer, false, true),
        jfet(""),
        jfet("cgd=3p cgs=5p"),
    ]
}

#[test]
#[ignore = "paired release timings, run under flock -x /tmp/zams-bench.lock"]
fn paired_release() {
    const BASE: &str = "MOS1_JFET_BASELINE";
    let Some(exe) = std::env::var_os(BASE) else {
        // A saved baseline runs the same harness. Send raw words separately
        // from the libtest status lines on stdout, outside the timed interval.
        if std::env::var_os("MOS1_JFET_SAMPLE").is_some() {
            use std::io::Write;
            let bytes: Vec<_> = snapshot(1).into_iter().flat_map(u64::to_le_bytes).collect();
            std::io::stderr().write_all(&bytes).unwrap();
        }
        println!("\nns/device {:?}", timings());
        return;
    };
    let bits = snapshot(1);
    let mut pairs = [const { [Vec::new(), Vec::new()] }; LABELS.len()];
    for round in 0..7 {
        let baseline = || {
            let mut cmd = Command::new(&exe);
            cmd.env_remove(BASE)
                .args(["--ignored", "--exact", "paired_release", "--nocapture"])
                .arg("v0490_device_mos1_jfet_turbo::paired_release");
            if round == 0 {
                cmd.env("MOS1_JFET_SAMPLE", "1");
            }
            let out = cmd.output().unwrap();
            assert!(out.status.success());
            if round == 0 {
                assert_eq!(bits.len() * 8, out.stderr.len());
                for (i, (&a, &b)) in bits.iter().zip(out.stderr.as_chunks::<8>().0).enumerate() {
                    assert_eq!(a, u64::from_le_bytes(b), "405dff43 mismatch at word {i}");
                }
                println!("{} words match 405dff43", bits.len());
            }
            let stdout = String::from_utf8(out.stdout).unwrap();
            let ns = stdout
                .lines()
                .find_map(|s| s.strip_prefix("ns/device ["))
                .unwrap();
            let values: Vec<f64> = ns
                .trim_end_matches(']')
                .split(", ")
                .map(|s| s.parse().unwrap())
                .collect();
            <[f64; LABELS.len()]>::try_from(values).unwrap()
        };
        let (old, new) = if round % 2 == 0 {
            (baseline(), timings())
        } else {
            let new = timings();
            (baseline(), new)
        };
        for (i, [a, b]) in pairs.iter_mut().enumerate() {
            a.push(old[i]);
            b.push(new[i]);
        }
    }
    for (name, samples) in LABELS.into_iter().zip(pairs) {
        let [a, b] = samples.map(|mut v| {
            v.sort_by(f64::total_cmp);
            v[v.len() / 2]
        });
        println!(
            "{name:20} 405dff43 {a:8.3} optimized {b:8.3} ns/device  {:.3}×",
            a / b
        );
    }
}
