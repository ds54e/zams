//! Build this test with --release --no-run on 405dff43 and save the executable
//! as $CARGO_TARGET_DIR/release/v0490_device_bjt_diode_turbo_405dff43
//! (with .exe on Windows), or supply its path via BJT_DIODE_BASELINE.
//! Then run the same module on the candidate with the saved binary as follows.
//! BJT_DIODE_BASELINE=/path/to/saved/binary flock -x /tmp/zams-bench.lock \
//!   cargo test --offline --locked --release -p zams-solve \
//!   --test v0490_circuits_suite -- v0490_device_bjt_diode_turbo:: --ignored --nocapture
use std::{
    hint::black_box,
    path::{Path, PathBuf},
    process::Command,
    time::Instant,
};
use zams_solve::{
    Bjt, BjtModel, BjtType, Circuit, CircuitBuilder, DeviceEval, DiodeCapacitance, DiodeModel,
    EvalPoint, FoundryDiodeModel, LocalStamp, Node, NonlinearDiode, Result,
};

const PINS: [Node; 4] = [Node(0), Node(1), Node(2), Node(3)];
const IS: f64 = 3.1e-15;
const VT: f64 = 0.026;
const TT: f64 = 1.7e-9;
const CJO: f64 = 2.3e-12;
const VJ: f64 = 0.73;
const M: f64 = 0.42;
const COUNT: usize = 128;

fn point(x: &[f64]) -> EvalPoint<'_> {
    EvalPoint {
        x,
        time: 0.,
        init_lim: false,
        enable_lim: false,
        tran: true,
    }
}

// Cutoff, active, saturation and reverse operation. The last three voltages
// are the external pins for the split-base case.
fn biases() -> Vec<[f64; 7]> {
    (0..COUNT)
        .map(|i| {
            let t = i as f64 / COUNT as f64;
            let be = if i % 8 == 0 {
                -0.5 * t
            } else {
                0.47 + 0.36 * t
            };
            let bc = if i % 4 == 0 { 0.67 * t } else { -2.5 * t };
            let c = be - bc;
            [c, be, 0., -0.15, c + 0.01, be + 0.002, -0.003]
        })
        .collect()
}

fn bjts() -> [Bjt; 3] {
    let mut m = BjtModel::default();
    let simple = Bjt::new(BjtType::Npn, PINS, m, 300.15).unwrap();
    for (name, value) in [
        ("vaf", 72.),
        ("var", 25.),
        ("ikf", 0.013),
        ("ikr", 0.003),
        ("ise", 3e-15),
        ("isc", 1e-14),
        ("iss", 1e-15),
        ("cje", 3e-12),
        ("cjc", 2e-12),
        ("cjs", 1e-12),
        ("mjs", 0.4),
        ("tf", 4e-10),
        ("tr", 7e-9),
        ("xtf", 1.2),
        ("vtf", 4.5),
        ("itf", 0.005),
    ] {
        m.set(name, value).unwrap();
    }
    let full = Bjt::new(BjtType::Npn, PINS, m, 300.15).unwrap();
    for (name, value) in [
        ("rb", 100.),
        ("rbm", 15.),
        ("rc", 4.),
        ("re", 0.5),
        ("irb", 1e-4),
        ("xcjc", 0.35),
        ("nkf", 0.65),
        ("ne", 1.),
        ("nc", 1.),
        ("fc", 0.31),
    ] {
        m.set(name, value).unwrap();
    }
    let mut next = 4;
    let split = Bjt::with_prime_nodes(BjtType::Pnp, PINS, m, 330., 1.3, || {
        next += 1;
        Node(next - 1)
    })
    .unwrap();
    [simple, full, split]
}

fn bank(count: usize, model: DiodeModel) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let [a, k] = ["a", "k"].map(|s| b.node(s));
    for _ in 0..count {
        b.diode_model(a, k, model)?;
    }
    b.build()
}

fn diodes(count: usize, foundry: bool) -> Circuit {
    let model = DiodeModel {
        isat: IS,
        vt: VT,
        capacitance: DiodeCapacitance::new(CJO, VJ, M, 0.5, TT).unwrap(),
        foundry: foundry.then(|| FoundryDiodeModel {
            isr: 2e-15,
            ik: 0.001,
            multiplier: 3.,
            ..Default::default()
        }),
        ..Default::default()
    };
    bank(count, model).unwrap()
}

fn balanced(values: impl Iterator<Item = f64> + Clone) {
    let scale = values.clone().map(f64::abs).sum::<f64>();
    assert!(values.sum::<f64>().abs() <= 16. * f64::EPSILON * scale);
}

fn check_stamp(s: &LocalStamp, bits: &mut Vec<u64>) {
    let n = s.f.len();
    for (f, jac) in [(&s.f, &s.jf), (&s.q, &s.jq)] {
        assert!(f.iter().chain(jac).all(|v| v.is_finite()));
        balanced(f.iter().copied());
        for col in 0..n {
            balanced(jac.iter().skip(col).step_by(n).copied());
        }
        bits.extend(f.iter().chain(jac).map(|v| v.to_bits()));
    }
}

fn diode_stamp(c: &Circuit, v: f64) -> LocalStamp {
    let x = &[v, 0.];
    let (g, cap) = c.jacobians(0., x).unwrap();
    let entries =
        |j: &zams_solve::linear::Matrix| vec![j.get(0, 0), j.get(0, 1), j.get(1, 0), j.get(1, 1)];
    LocalStamp {
        f: c.dc_residual(0., x).unwrap(),
        q: c.charges(x).unwrap(),
        jf: entries(&g),
        jq: entries(&cap),
        ..Default::default()
    }
}

// Independent worker-local scratch, deterministic concatenation in bias order.
fn words(workers: usize) -> Vec<u64> {
    let devices = bjts();
    let mut inputs = biases();
    for v in [
        -12.,
        -1.05,
        -0.0,
        0.,
        1e-20,
        VJ * 0.5,
        0.375,
        0.75,
        1.8,
        18.5,
    ] {
        inputs.push([0., v, 0., v, 0., v, 0.]);
    }
    std::thread::scope(|scope| {
        let run = |chunk: &[[f64; 7]]| {
            let mut out = LocalStamp::default();
            let mut bits = vec![];
            let circuits = [diodes(1, false), diodes(1, true)];
            for x in chunk {
                for d in &devices {
                    let y = if d.nodes().len() == 7 {
                        x.map(|v| -v)
                    } else {
                        *x
                    };
                    d.evaluate(&point(&y[..d.nodes().len()]), &mut out);
                    check_stamp(&out, &mut bits);
                }
                for c in &circuits {
                    check_stamp(&diode_stamp(c, x[1]), &mut bits);
                }
            }
            bits
        };
        let jobs: Vec<_> = inputs
            .chunks(inputs.len().div_ceil(workers))
            .map(|chunk| scope.spawn(move || run(chunk)))
            .collect();
        jobs.into_iter()
            .flat_map(|job| job.join().unwrap())
            .collect()
    })
}

fn check_derivatives() {
    // The default unit-area BJT has no Early or injection correction.
    // Round exp(V/VT) at each binary64 quotient using 140 decimal digits.
    // For these biases subtracting one also gives the rounded expm1 value.
    let d = Bjt::new(BjtType::Npn, PINS, BjtModel::default(), 300.15).unwrap();
    let vt = 300.15 * (1.380649e-23 / 1.602176634e-19);
    let junction = |e: f64| (1e-16 * (e - 1.), (1e-16 / vt) * e);
    let mut stamp = LocalStamp::default();
    for (be, bc, exp_be, exp_bc) in [
        (-30., -25., 0., 0.),
        (-0., 0., 1., 1.),
        (0.66, -1.4, 120773324788.08092, 3.1102030343022834e-24),
        (-1.1, 0.62, 3.3888183984401834e-19, 25723876437.555405),
        (0.79, 0.7, 18398545718435.703, 567029468353.0748),
    ] {
        let x = black_box([-bc, 0., -be, 0.]);
        d.evaluate(&point(&x), &mut stamp);
        let (f, gf) = junction(exp_be);
        let (r, gr) = junction(exp_bc);
        let t = f - r;
        let base = f / 100. + 0.;
        let collector = r + 0.;
        for (i, expected) in [t - collector, base + collector, -(t + base)]
            .into_iter()
            .enumerate()
        {
            assert_eq!(stamp.f[i].to_bits(), expected.to_bits());
        }
        assert_eq!(stamp.jf[2].to_bits(), (-gf).to_bits());
        assert_eq!(stamp.jf[8].to_bits(), (-gr - t / f64::INFINITY).to_bits());
    }

    let inputs = biases();
    for d in bjts() {
        let eval = |x: &[f64]| {
            let mut out = LocalStamp::default();
            d.evaluate(&point(x), &mut out);
            out
        };
        let n = d.nodes().len();
        let h = 1e-6;
        for i in [31, 96, 123] {
            let mut x = inputs[i];
            if n == 7 {
                x = x.map(|v| -v);
            }
            let s = eval(&x[..n]);
            for col in 0..n {
                let mut y = x;
                y[col] += h;
                let hi = eval(&y[..n]);
                y[col] = x[col] - h;
                let lo = eval(&y[..n]);
                for row in 0..n {
                    let j = row * n + col;
                    for (g, a, b) in [
                        (s.jf[j], hi.f[row], lo.f[row]),
                        (s.jq[j], hi.q[row], lo.q[row]),
                    ] {
                        let fd = (a - b) / (2. * h);
                        let roundoff = 16. * f64::EPSILON * (a.abs() + b.abs()) / h;
                        assert!(
                            (g - fd).abs() <= 5e-8 * g.abs() + roundoff,
                            "{i} [{row},{col}] {g:e} vs {fd:e}"
                        );
                    }
                }
            }
        }
    }

    // NonlinearDiode uses the original uncached depletion curve at FC=1/2.
    let c = diodes(1, false);
    let mut reference = NonlinearDiode::new(Node(0), Node(1), IS, VT);
    (reference.cj, reference.mj, reference.pb, reference.tt) = (CJO, M, VJ, TT);
    let k = 0.5 * VJ;
    // Independent (V, expm1(V/VT), exp(V/VT)) references. Evaluate at
    // the binary64 quotient with 140 decimal digits, then round each
    // function separately before applying the current and slope scales.
    for (v, em1, e) in [
        (-25., -1., 0.),
        (-1.3, -1., 1.9287498479639042e-22),
        (-1e-20, -3.846153846153846e-19, 1.),
        (0., 0., 1.),
        (1e-20, 3.846153846153846e-19, 1.),
        (k.next_down(), 1249758.3096545278, 1249759.3096545278),
        (k, 1249758.3096545301, 1249759.3096545301),
        (k.next_up(), 1249758.3096545322, 1249759.3096545322),
        (0.55, 1538149877.96788, 1538149878.96788),
        (0.84, 107411923102374.66, 107411923102375.66),
    ] {
        let v = black_box(v);
        let s = diode_stamp(&c, v);
        let mut r = LocalStamp::default();
        reference.evaluate(&point(&[v, 0.]), &mut r);
        for (lhs, rhs) in [
            (s.q[0], r.q[0]),
            (s.jq[0], r.jq[0]),
            (s.f[0], IS * em1),
            (s.jf[0], IS / VT * e),
        ] {
            assert_eq!(lhs.to_bits(), (0. + rhs).to_bits(), "V={v}");
        }
        let dep = if v <= k {
            CJO / (1. - v / VJ).powf(M)
        } else {
            CJO * (1. + M * (v - k) / (VJ - k)) / 0.5_f64.powf(M)
        };
        let expected = dep + TT * s.jf[0];
        assert!((s.jq[0] - expected).abs() <= 8. * f64::EPSILON * expected);
    }
}

fn check_parameters() {
    for bad in [0., -1., f64::NAN, f64::INFINITY] {
        for key in ["is", "nf", "nr", "ne", "nc", "ns"] {
            assert!(BjtModel::default().set(key, bad).is_err());
        }
        for (isat, vt) in [(IS, bad), (bad, VT)] {
            let mut d = DiodeModel {
                isat,
                vt,
                capacitance: DiodeCapacitance::new(CJO, VJ, M, 0.5, TT).unwrap(),
                ..Default::default()
            };
            assert!(bank(1, d).is_err());
            d.foundry = Some(FoundryDiodeModel::default());
            // Foundry IS=0 is legal for a pure capacitor or a sidewall-only path.
            if isat == 0. {
                let c = bank(1, d).unwrap();
                let s = diode_stamp(&c, 0.5);
                assert_eq!(s.f[0], 0.);
                assert!(s.q[0] > 0.);
            } else {
                assert!(bank(1, d).is_err());
            }
        }
    }

    // A positive parameter can vanish during geometry or thermal scaling.
    let tiny = f64::from_bits(1);
    let mut m = BjtModel::default();
    m.set("ikr", tiny).unwrap();
    assert!(Bjt::with_prime_nodes(BjtType::Npn, PINS, m, 300.15, 0.25, || unreachable!()).is_err());
    let d = DiodeModel {
        foundry: Some(FoundryDiodeModel {
            ns: Some(tiny),
            pj: 1.,
            jsw: IS,
            ..Default::default()
        }),
        ..Default::default()
    };
    assert!(bank(1, d).is_err());
}

fn check_limits() {
    let mut m = BjtModel::default();
    m.set("tf", 1e-15).unwrap();
    m.set("xtf", 1.).unwrap();
    m.set("vtf", f64::from_bits(1)).unwrap();
    assert!(Bjt::new(BjtType::Npn, PINS, m, 300.15).is_err());
    m.set("vtf", 0.75 / (1.44 * 720.)).unwrap();
    let bjt = Bjt::new(BjtType::Npn, PINS, m, 300.15).unwrap();
    let mut s = LocalStamp::default();
    bjt.evaluate(&point(&[-0.75, 0., -0.5, 0.]), &mut s);
    check_stamp(&s, &mut Vec::new());
    let vt = 300.15 * (1.380649e-23 / 1.602176634e-19);
    let half = 360_f64.exp();
    let q = 1e-15 * half * half * 1e-16 * (0.5_f64 / vt).exp_m1();
    assert!((s.q[1] / q - 1.).abs() < 5e-13);
    assert!((s.jq[8] / q - 720. / 0.75).abs() < 5e-10);

    // At very high injection I approaches sqrt(I_shockley * IK).
    let mut model = DiodeModel {
        vt: 0.03125,
        ..Default::default()
    };
    for (v, ik) in [(22., 1e-24), (22.5, f64::from_bits(1))] {
        model.foundry = Some(FoundryDiodeModel {
            ik,
            ..Default::default()
        });
        let high = diode_stamp(&bank(1, model).unwrap(), v);
        let i = model.isat.sqrt() * ik.sqrt() * (0.5 * v / model.vt).exp();
        assert!((high.f[0] / i - 1.).abs() < 5e-13);
        assert!((high.jf[0] / (i / (2. * model.vt)) - 1.).abs() < 5e-13);
    }
    model.isat = 0.;
    model.breakdown = Some((5., 1e-3));
    let direct = bank(1, model).unwrap();
    assert!(direct.dc_residual(0., &[f64::NAN, 0.]).is_err());

    let mut d = NonlinearDiode::new(Node(0), Node(1), black_box(1e-315), 0.03125);
    d.evaluate(&point(&[720. * d.vt, 0.]), &mut s);
    // exp(log(IS) + 720), rounding the log and sum to binary64 first.
    let scaled = 0.004920700922792479;
    assert_eq!(s.f[0].to_bits(), (scaled - d.isat).to_bits());
    assert_eq!(s.jf[0].to_bits(), (scaled / d.vt).to_bits());

    // IS / VT overflows, yet the reverse differential conductance is finite.
    d.isat = 1.;
    d.vt = 1e-310;
    d.evaluate(&point(&[-800. * d.vt, 0.]), &mut s);
    let expected = ((-400_f64).exp() / d.vt) * (-400_f64).exp();
    assert_eq!(s.f[0], -1.);
    assert!((s.jf[0] / expected - 1.).abs() < 2e-13);

    let c = diodes(1, false);
    for v in [f64::NAN, 1e6] {
        assert!(c.dc_residual(0., &[v, 0.]).is_err());
        assert!(c.charges(&[v, 0.]).is_err());
    }
}

fn same_words<T: PartialEq + std::fmt::Debug>(a: &[T], b: &[T]) {
    assert_eq!(a.len(), b.len());
    for (i, (x, y)) in a.iter().zip(b).enumerate() {
        assert_eq!(x, y, "stamp word {i}");
    }
}

#[test]
fn conserving_junctions_match_local_reference_and_workers() {
    check_parameters();
    check_limits();
    check_derivatives();
    let expected = words(1);
    for workers in [4, 8] {
        same_words(&words(workers), &expected);
    }
}

const CASES: [&str; 5] = [
    "BJT default",
    "BJT GP + charge",
    "BJT split PNP",
    "diode charge",
    "foundry diode",
];

fn measure() -> [u128; CASES.len()] {
    let devices = bjts();
    let inputs = biases();
    let neg: Vec<_> = inputs.iter().map(|x| x.map(|v| -v)).collect();
    let mut elapsed = [0; CASES.len()];
    let mut out = LocalStamp::default();
    for (case, d) in devices.iter().enumerate() {
        let xs = if case == 2 { &neg } else { &inputs };
        let n = d.nodes().len();
        let mut batch = || {
            for x in xs {
                d.evaluate(&point(black_box(&x[..n])), &mut out);
                black_box(&out);
            }
        };
        batch();
        let start = Instant::now();
        for _ in 0..REPEATS {
            batch();
        }
        elapsed[case] = start.elapsed().as_nanos();
    }
    // DiodeCharge is private. Amortize the public charges() call across a bank.
    for (case, foundry) in [false, true].into_iter().enumerate() {
        let c = diodes(COUNT, foundry);
        let batch = |i: usize| {
            black_box(c.charges(&[inputs[i % COUNT][1], 0.]).unwrap());
        };
        batch(0);
        let start = Instant::now();
        for i in 0..REPEATS {
            batch(i);
        }
        elapsed[3 + case] = start.elapsed().as_nanos();
    }
    elapsed
}

const REPEATS: usize = 2048;

fn sample(exe: &Path) -> Vec<u128> {
    let output = Command::new(exe)
        .args([
            "--ignored",
            "--exact",
            "paired_release_benchmark",
            "v0490_device_bjt_diode_turbo::paired_release_benchmark",
            "--nocapture",
        ])
        .env("BJT_DIODE_SAMPLE", "1")
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = String::from_utf8(output.stdout).unwrap();
    text.split_once("DEVICE_NS ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap()
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect()
}

#[test]
#[ignore = "paired release benchmark under flock -x /tmp/zams-bench.lock"]
fn paired_release_benchmark() {
    if std::env::var_os("BJT_DIODE_SAMPLE").is_some() {
        let times = measure();
        print!("DEVICE_NS");
        for t in times {
            print!(" {t}");
        }
        for word in words(1) {
            print!(" {word}");
        }
        println!();
        return;
    }
    let current = std::env::current_exe().unwrap();
    let base = std::env::var_os("BJT_DIODE_BASELINE")
        .map(PathBuf::from)
        .unwrap_or_else(|| {
            let target = std::env::var_os("CARGO_TARGET_DIR").unwrap_or_else(|| "target".into());
            PathBuf::from(target).join("release").join(format!(
                "v0490_device_bjt_diode_turbo_405dff43{}",
                std::env::consts::EXE_SUFFIX
            ))
        });
    assert!(
        base.is_file(),
        "Set BJT_DIODE_BASELINE to the test built on 405dff43"
    );
    let mut pairs = vec![];
    for i in 0..7 {
        let (before, after) = if i % 2 == 0 {
            (sample(&base), sample(&current))
        } else {
            let a = sample(&current);
            (sample(&base), a)
        };
        same_words(&before[CASES.len()..], &after[CASES.len()..]);
        pairs.push((before, after));
    }
    let count = (COUNT * REPEATS) as f64;
    println!(
        "405dff43 vs current, {count} evaluations per sample, {} matching stamp words",
        pairs[0].0.len() - CASES.len()
    );
    for (i, label) in CASES.iter().enumerate() {
        let ratio = |(b, a): &(Vec<u128>, Vec<u128>)| b[i] as f64 / a[i] as f64;
        pairs.sort_by(|x, y| ratio(x).total_cmp(&ratio(y)));
        let p = &pairs[pairs.len() / 2];
        println!(
            "{label} (median of 7 pairs): {:.3} -> {:.3} ns/device ({:.3}x)",
            p.0[i] as f64 / count,
            p.1[i] as f64 / count,
            ratio(p)
        );
    }
}
