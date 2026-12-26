//! Build this target with --release --no-run on 405dff43 and on the candidate.
//! Save the first executable before rebuilding. To compare both under one lock,
//! ```sh
//! LINEAR_BASELINE=/path/to/base flock -x /tmp/zams-bench.lock \
//!   /path/to/candidate v0490_linear_turbo:: --ignored --nocapture --test-threads=1
//! ```
//! Without LINEAR_BASELINE the ignored test prints standalone timings.
use std::{hint::black_box, path::Path, process::Command, time::Instant};
use zams_solve::{
    linear::{solve, Backend, Csc, LinearLu, Matrix},
    AnalyticWaveform, CircuitBuilder, Complex64 as Z, Source, GROUND,
};

#[derive(Default)]
struct Sample {
    bench: bool,
    times: Vec<(&'static str, u128)>,
    words: Vec<u64>,
}

impl Sample {
    // Repetition counts are per batch. Only the ignored test runs warmups.
    fn measure<T>(&mut self, label: &'static str, count: usize, mut run: impl FnMut() -> T) -> T {
        if self.bench {
            black_box(run());
        }
        let start = Instant::now();
        if self.bench {
            for _ in 1..count {
                black_box(run());
            }
        }
        let result = run();
        self.times.push((label, start.elapsed().as_nanos()));
        result
    }

    fn check(&mut self, a: &Matrix, x: &[f64], b: &[f64], transpose: bool) {
        assert_eq!(x.len(), a.dim());
        let mut ax = vec![0.; a.dim()];
        for i in 0..a.dim() {
            for &(j, v) in a.row(i) {
                if transpose {
                    ax[j] += v * x[i];
                } else {
                    ax[i] += v * x[j];
                }
            }
        }
        for (i, (y, rhs)) in ax.iter().zip(b).enumerate() {
            assert!((y - rhs).abs() < 1e-12, "row {i}: {y} vs {rhs}");
        }
        if !transpose {
            assert!(a.backward_error(x, b) < 1e-12);
        }
        self.words.extend(x.iter().map(|v| v.to_bits()));
    }

    // A dense RC mesh and a sparse ladder. Check KCL in original units,
    // independently of the sweep's internal complex factorization.
    fn ac(&mut self, workers: usize, dense: bool) {
        let n = if dense { 12 } else { 257 };
        let mut b = CircuitBuilder::new();
        let nodes: Vec<_> = (0..n).map(|_| b.private_node()).collect();
        let source = Z::new(0.125, -0.03125);
        b.named_current("drive", GROUND, nodes[0], Source::Dc(0.), source)
            .unwrap();
        for (i, &v) in nodes.iter().enumerate() {
            b.resistor(v, GROUND, 4.);
            b.capacitor(v, GROUND, 1e-9);
            for &u in &nodes[if dense { 0 } else { i.saturating_sub(1) }..i] {
                b.resistor(u, v, 2.);
            }
        }
        let circuit = b.build().unwrap();
        let hz: Vec<_> = (1..=16).map(|i| i as f64 * 1.25e6).collect();
        let label = if dense { "ac_dense" } else { "ac_sparse" };
        let points = self.measure(label, if dense { 48 } else { 8 }, || {
            circuit
                .map_ac_frequencies(&hz, None, workers, &Backend::Auto, |p| p)
                .unwrap()
        });
        assert_eq!(points.len(), hz.len());
        for (point, f) in points.into_iter().zip(hz) {
            assert_eq!(point.frequency_hz, f);
            let x = point.x;
            assert_eq!(x.len(), n);
            for (i, &v) in x.iter().enumerate() {
                let mut r = Z::new(0.25, std::f64::consts::TAU * f * 1e-9) * v;
                for (j, &u) in x.iter().enumerate() {
                    if i != j && (dense || i.abs_diff(j) == 1) {
                        r += (v - u) * 0.5;
                    }
                }
                if i == 0 {
                    r -= source;
                }
                assert!(r.abs() < 1e-12, "AC node {i} at {f} Hz: {r:?}");
                self.words.extend([v.re.to_bits(), v.im.to_bits()]);
            }
        }
    }

    // Exercise the fixed reduction tree in AMG-PCG and the complex block
    // preconditioner in HB's GMRES through their public circuit entry points.
    fn krylov(&mut self, workers: usize) {
        let mut b = CircuitBuilder::new();
        let nodes: Vec<_> = (0..4096).map(|_| b.private_node()).collect();
        for (i, &v) in nodes.iter().enumerate() {
            if i % 64 != 0 {
                b.resistor(nodes[i - 1], v, 1.);
            }
            if i >= 64 {
                b.resistor(nodes[i - 64], v, 2.);
            }
            b.resistor(v, GROUND, 4.);
            b.current(GROUND, v, Source::Dc((1 + i % 13) as f64 * 1e-5));
        }
        let c = b.build().unwrap();
        c.set_osdi_workers(workers);
        let seed = c.initial();
        let x = self.measure("dc_mesh", 3, || c.dc_op(0., &seed, &Backend::Auto).unwrap());
        assert_eq!(c.sparse_calls(), (0, 0));
        assert!(c
            .dc_residual(0., &x)
            .unwrap()
            .iter()
            .all(|v| v.abs() < 1e-12));
        self.words.extend(x.iter().map(|v| v.to_bits()));

        let mut b = CircuitBuilder::new();
        let input = b.node("input");
        let out = b.node("out");
        let f = 1048576.;
        let drive = AnalyticWaveform::parse("sin", &[0.35, 0.06, f], 1e-9, 1.).unwrap();
        let branch = b.voltage(input, GROUND, Source::Analytic(drive));
        b.resistor(input, out, 1000.);
        b.diode(out, GROUND, 1e-9, 0.035);
        b.capacitor(out, GROUND, 1e-12);
        let c = b.build().unwrap();
        c.set_osdi_workers(workers);
        let (orbit, steps) = self.measure("hb_gmres", 12, || {
            c.harmonic_balance_counted(f, 15).unwrap()
        });
        assert!(steps > 0);
        self.words.push(steps as u64);
        for row in orbit.harmonics {
            assert!((row[branch.0] + (row[input.0] - row[out.0]) * 1e-3).abs() < 1e-12);
            for v in row {
                assert!(v.is_finite());
                self.words.extend([v.re.to_bits(), v.im.to_bits()]);
            }
        }
    }
}

fn band(n: usize, width: usize) -> Matrix {
    let mut a = Matrix::new(n);
    for i in 0..n {
        // Rotate dense rows to require pivoting, and vary their binary scales.
        let row = if width == n { (i + 3) % n } else { i };
        let scale = (1 << (i % 5)) as f64 / 8.;
        for j in i.saturating_sub(width)..n.min(i + width + 1) {
            let v = if i == j {
                4.25
            } else {
                -1. / (13 + (i + 3 * j) % 17) as f64
            };
            a.add(row, j, v * scale);
        }
    }
    a
}

fn star(n: usize) -> Matrix {
    let mut a = Matrix::new(n);
    a.add(0, 0, 2.);
    for i in 1..n {
        a.add(i, i, 1.5 + (i % 13) as f64 / 17.);
        a.add(i, 0, -1. / 512.);
        a.add(0, i, -0.5 / n as f64);
    }
    a
}

fn sample(workers: usize, bench: bool) -> Sample {
    let mut s = Sample {
        bench,
        ..Sample::default()
    };
    let a = s.measure("stamp", 24, || band(8195, 2));
    let csc = s.measure("csc", 96, || Csc::from(&a));
    assert_eq!(csc.offsets[a.dim()], a.nnz());
    for j in 0..a.dim() {
        let range = csc.offsets[j]..csc.offsets[j + 1];
        assert!(csc.row_indices[range.clone()]
            .windows(2)
            .all(|p| p[0] < p[1]));
        for k in range {
            assert_eq!(
                csc.values[k].to_bits(),
                a.get(csc.row_indices[k], j).to_bits()
            );
        }
    }
    let rhs = |n: usize| {
        (0..n)
            .map(|i| ((i * 13) % 31) as f64 / 17. - 0.75)
            .collect::<Vec<_>>()
    };
    let v = rhs(a.dim());
    let b = s.measure("matvec", 400, || a.product(black_box(&v)));
    for (i, &y) in b.iter().enumerate() {
        let expected: f64 = a.row(i).iter().map(|&(j, a)| a * v[j]).sum();
        assert_eq!(y.to_bits(), expected.to_bits());
    }
    s.words.extend(b.iter().map(|v| v.to_bits()));

    let rail = star(8195);
    let schur = Backend::Schur {
        border: vec![0],
        num_workers: workers,
    };
    for (name, matrix, plan, factors, solves) in [
        ("dense", &band(32, 32), Backend::Auto, 800, 2000),
        ("sparse", &a, Backend::Sparse, 2, 32),
        ("star", &rail, Backend::Sparse, 48, 64),
        ("schur", &rail, schur, 40, 64),
    ] {
        let b = rhs(matrix.dim());
        let mut lu = s.measure(name, factors, || {
            LinearLu::factor(matrix, &plan, workers).unwrap()
        });
        assert!(!lu.metrics().sparse_fallback);
        let x = s.measure("forward", solves, || lu.solve(black_box(&b)).unwrap());
        s.check(matrix, &x, &b, false);
        let y = s.measure("transpose", solves, || {
            lu.solve_transpose(black_box(&b)).unwrap()
        });
        s.check(matrix, &y, &b, true);
        let z = lu.solve(&y).unwrap();
        s.check(matrix, &z, &y, false);
    }
    for dense in [true, false] {
        s.ac(workers, dense);
    }
    s.krylov(workers);
    s
}

fn compare(a: &[u64], b: &[u64], workers: usize) {
    assert_eq!(a.len(), b.len());
    for (i, (x, y)) in a.iter().zip(b).enumerate() {
        assert_eq!(x, y, "1T vs {workers}T at word {i}");
    }
}

#[test]
fn linear_residuals_and_worker_bits() {
    let reference = sample(1, false);
    for workers in [4, 8] {
        compare(&reference.words, &sample(workers, false).words, workers);
    }
}

#[test]
fn empty_singular_and_invalid_systems() {
    let empty = Matrix::new(0);
    assert_eq!(Csc::from(&empty).offsets, [0]);
    assert_eq!(empty.backward_error(&[], &[]), 0.);
    let mut singular = Matrix::new(2);
    for i in 0..2 {
        singular.add(i, i, 1.);
        singular.add(i, 1 - i, -1.);
    }
    for backend in [
        Backend::Auto,
        Backend::Sparse,
        Backend::Schur {
            border: vec![0],
            num_workers: 4,
        },
    ] {
        if !matches!(backend, Backend::Schur { .. }) {
            let mut lu = LinearLu::factor(&empty, &backend, 1).unwrap();
            assert!(lu.solve(&[]).unwrap().is_empty());
            assert!(lu.solve_transpose(&[]).unwrap().is_empty());
        } else {
            assert!(solve(&empty, &[], &backend).is_err());
        }
        assert!(solve(&singular, &[0., 0.], &backend).is_err());
        let a = band(3, 1);
        assert!(LinearLu::factor(&a, &backend, 0).is_err());
        let mut lu = LinearLu::factor(&a, &backend, 4).unwrap();
        for rhs in [
            &[1., 2.][..],
            &[0.; 4],
            &[0., f64::INFINITY, 0.],
            &[f64::NAN; 3],
        ] {
            assert!(solve(&a, rhs, &backend).is_err());
            assert!(lu.solve(rhs).is_err());
            assert!(lu.solve_transpose(rhs).is_err());
            assert!(a.backward_error(rhs, &[1.; 3]).is_infinite());
            assert!(a.backward_error(&[1.; 3], rhs).is_infinite());
        }
        assert!(lu.solve(&[1.; 3]).is_ok());
        for v in [f64::NAN, f64::NEG_INFINITY] {
            let mut bad = a.clone();
            bad.add(0, 1, v);
            assert!(LinearLu::factor(&bad, &backend, 4).is_err());
            assert!(solve(&bad, &[0.; 3], &backend).is_err());
        }
        let mut bad = a.clone();
        bad.add(0, 3, 1.);
        assert!(solve(&bad, &[1.; 3], &backend).is_err());
        assert!(bad.backward_error(&[0.; 3], &[1.; 3]).is_infinite());
    }
}

#[test]
fn csc_empty_columns_and_extreme_row_scales() {
    let mut a = Matrix::new(5);
    a.add(2, 3, 4.);
    a.add(2, 1, 2.);
    a.add(2, 3, -4.);
    a.add(0, 3, 3.);
    a.add(4, 1, -1.);
    let c = Csc::from(&a);
    assert_eq!(c.offsets, [0, 0, 2, 2, 4, 4]);
    assert_eq!(c.row_indices, [2, 4, 0, 2]);
    assert_eq!(c.values, [2., -1., 3., 0.]);
    assert_eq!(a.product(&[-0.; 5])[1].to_bits(), (-0.0_f64).to_bits());

    // Both endpoints require division, since their reciprocal is either
    // unrepresentable or subnormal. The solution and residual are exact.
    let d = [f64::from_bits(1), f64::MIN_POSITIVE, 1., 2_f64.powi(1023)];
    let mut diagonal = Matrix::new(d.len());
    for (i, &v) in d.iter().enumerate() {
        diagonal.add(i, i, v);
    }
    let b = [d[0], d[1], d[2], d[3] / 8.];
    for workers in [1, 4, 8] {
        let mut lu = LinearLu::factor(&diagonal, &Backend::Auto, workers).unwrap();
        assert_eq!(lu.solve(&b).unwrap(), [1., 1., 1., 0.125]);
        assert_eq!(lu.solve_transpose(&b).unwrap(), [1., 1., 1., 0.125]);
    }
}

#[test]
fn bordered_blocks_keep_their_global_indices() {
    let mut a = Matrix::new(2 + 64 * 8);
    a.add(0, 0, 3.);
    a.add(1, 1, 2.);
    a.add(0, 1, -0.5);
    for k in 0..64 {
        let first = 2 + 8 * k;
        a.add(first, k % 2, -0.125);
        a.add(k % 2, first, -0.25);
        for i in first..first + 8 {
            a.add(i, i, 3.);
            if i != first {
                a.add(i - 1, i, -0.25);
                a.add(i, i - 1, -0.375);
            }
        }
    }
    let b: Vec<_> = (0..a.dim()).map(|i| (i % 37) as f64 / 27.).collect();
    let mut reference = None;
    for workers in [1, 4, 8] {
        let plan = Backend::Schur {
            border: vec![1, 0],
            num_workers: workers,
        };
        let mut lu = LinearLu::factor(&a, &plan, workers).unwrap();
        assert!(!lu.metrics().sparse_fallback);
        let mut s = Sample::default();
        s.check(&a, &lu.solve(&b).unwrap(), &b, false);
        s.check(&a, &lu.solve_transpose(&b).unwrap(), &b, true);
        compare(
            reference.get_or_insert_with(|| s.words.clone()),
            &s.words,
            workers,
        );
    }
}

fn run(binary: &Path) -> (String, Vec<(String, u128)>) {
    let output = Command::new(binary)
        .args([
            "--ignored",
            "--exact",
            "paired_release",
            "v0490_linear_turbo::paired_release",
            "--nocapture",
            "--test-threads=1",
        ])
        .env_remove("LINEAR_BASELINE")
        .env("LINEAR_WORDS", "1")
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = String::from_utf8(output.stdout).unwrap();
    let words = text.split_once("bits ").unwrap().1.lines().next().unwrap();
    let times = text
        .lines()
        .filter_map(|line| {
            let (key, ns) = line.strip_prefix("batch ")?.split_once(' ')?;
            Some((key.to_owned(), ns.parse().unwrap()))
        })
        .collect();
    (words.to_owned(), times)
}

#[test]
#[ignore = "paired release timings under flock -x /tmp/zams-bench.lock"]
fn paired_release() {
    let Some(base) = std::env::var_os("LINEAR_BASELINE") else {
        let mut reference = Vec::new();
        for workers in [1, 4, 8] {
            let s = sample(workers, true);
            if workers == 1 {
                reference = s.words;
                if std::env::var_os("LINEAR_WORDS").is_some() {
                    println!("\nbits {reference:016x?}");
                }
            } else {
                compare(&reference, &s.words, workers);
            }
            let mut group = "";
            let mut total = 0;
            for (name, ns) in s.times {
                let suffix = match name {
                    "forward" | "transpose" => name,
                    _ => {
                        group = name;
                        "batch"
                    }
                };
                println!("\nbatch {workers}T/{group}/{suffix} {ns}");
                total += ns;
            }
            println!("batch {workers}T/total {total}");
        }
        return;
    };
    let current = std::env::current_exe().unwrap();
    let mut pairs = std::collections::BTreeMap::new();
    for round in 0..5 {
        let base = Path::new(&base);
        let (before, after) = if round % 2 == 0 {
            (run(base), run(&current))
        } else {
            let candidate = run(&current);
            (run(base), candidate)
        };
        assert!(before.0 == after.0, "release and candidate differ");
        assert!(!before.1.is_empty());
        assert_eq!(before.1.len(), after.1.len());
        for ((key, a), (other, b)) in before.1.into_iter().zip(after.1) {
            assert_eq!(key, other);
            pairs
                .entry(key)
                .or_insert_with(Vec::new)
                .push((a, b, a as f64 / b as f64));
        }
    }
    for (key, mut times) in pairs {
        times.sort_by(|a, b| a.2.total_cmp(&b.2));
        let (a, b, ratio) = times[times.len() / 2];
        println!("{key} median pair: {a} ns -> {b} ns, {ratio:.3}×");
    }
}
