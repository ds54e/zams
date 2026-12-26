//! Build this same test with --release --no-run on 405dff43 and save the executable.
//! Set LINEAR_BASELINE to that path or save as $CARGO_TARGET_DIR/release/v0490-linear-405dff43.
//! Run the candidate on the same host and toolchain with
//! flock -x /tmp/zams-bench.lock cargo test --offline --locked --release -p zams-solve \
//!     --test v0490_linear_complex_partition_turbo -- --ignored --nocapture
//! Times cover one 64-frequency factor/solve sweep, one automatic partition
//! with both solve directions, and one 64-frequency PSD sweep, respectively.
#![forbid(unsafe_code)]

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{Duration, Instant};
use zams_solve::linear::{
    complex_ldl::{ComplexLdlWorkspace, ComplexSymPlan},
    factor_trait::FactorError,
    noise_stream::{stream_accumulate, NoiseStreamError, NoiseStreamPlan, TAPE_BUDGET_BYTES},
    Backend, LinearLu, Matrix,
};
use zams_solve::Complex64 as Z;

const TOL: f64 = 1e-11;

// Upper CSC, with fill, unsorted paths, repeated entries and disconnected strips.
// Each frequency has the same pattern and a different imaginary stamp.
fn adjoints(workers: usize, n: usize, frequencies: usize) -> (Duration, Vec<Vec<Z>>) {
    let mut ptr = vec![0];
    let mut rows = Vec::new();
    let mut gc = Vec::new();
    for j in 0..n {
        for offset in [1, 0, 7, 3, 1] {
            if offset <= j % 59 && (offset < 2 || j % 5 == 0) {
                rows.push(j - offset);
                gc.push(if offset == 0 {
                    Z::new(4.0 + (j % 7) as f64 / 19., 0.21)
                } else {
                    Z::new(-0.19, -0.024 / offset as f64)
                });
            }
        }
        ptr.push(rows.len());
    }
    let plan = ComplexSymPlan::build_interior(n, &ptr, &rows).unwrap();
    let rhs: Vec<_> = (0..n)
        .map(|j| Z::new((j % 23) as f64 / 17., (j % 11) as f64 / 13. - 0.5))
        .collect();
    let stamps: Vec<Vec<_>> = (0..frequencies)
        .map(|f| {
            gc.iter()
                .map(|z| Z::new(z.re, z.im * (f + 1) as f64))
                .collect()
        })
        .collect();
    let mut xs = vec![rhs.clone(); frequencies];
    let per_worker = frequencies.div_ceil(workers);
    let start = Instant::now();
    std::thread::scope(|scope| {
        let plan = &plan;
        for (values, solutions) in stamps.chunks(per_worker).zip(xs.chunks_mut(per_worker)) {
            scope.spawn(move || {
                let mut ws = ComplexLdlWorkspace::new(plan);
                for (stamp, x) in values.iter().zip(solutions) {
                    plan.factor_into(stamp, &mut ws).unwrap();
                    plan.apply_into(&ws, x).unwrap();
                }
            });
        }
    });
    let elapsed = start.elapsed();
    for (x, values) in xs.iter().zip(&stamps) {
        let mut ax = vec![Z::default(); n];
        for j in 0..n {
            for p in ptr[j]..ptr[j + 1] {
                let i = rows[p];
                ax[i] += values[p] * x[j];
                if i != j {
                    ax[j] += values[p] * x[i];
                }
            }
        }
        for (a, &b) in ax.into_iter().zip(&rhs) {
            assert!((a - b).abs() < TOL);
        }
    }
    (elapsed, xs)
}

// Seven disconnected strips, each with seven full interiors and six separators.
// Include isolated nodes, one-way branches and declared structural zeros.
fn partition(workers: usize) -> (Duration, Vec<u64>) {
    const STRIP: usize = 7 * 2048 + 6;
    let small = 7 * STRIP;
    let large = small + 33;
    let n = large + 65 + 3;
    let mut a = Matrix::new(n);
    for i in 0..n {
        a.add(i, i, 4. + (i % 7) as f64 / 13.);
        if i < 7 * STRIP && !i.is_multiple_of(STRIP) {
            a.add(i, i - 1, -0.75);
            if i % 19 != 0 {
                a.add(i - 1, i, -0.5);
                if i % 31 == 0 {
                    a.add(i - 1, i, 0.5);
                }
            }
        }
    }
    // Both stars have at least 64 directed entries, but only the second
    // has 64 distinct neighbors. Even its cancelled slots count.
    for (hub, leaves) in [(small, 32), (large, 64)] {
        for i in hub + 1..=hub + leaves {
            a.add(hub, i, -0.125);
            a.add(i, hub, -0.125);
        }
    }
    a.add(large, large + 1, 0.125);
    a.add(large + 1, large, 0.125);
    let b: Vec<_> = (0..n).map(|i| (1 + i % 37) as f64 / 23.).collect();
    let start = Instant::now();
    let mut lu = LinearLu::factor(&a, &Backend::Auto, workers).unwrap();
    let x = lu.solve(&b).unwrap();
    let y = lu.solve_transpose(&b).unwrap();
    let elapsed = start.elapsed();
    assert_eq!(lu.metrics().gamma_dim, 7 * 6 + 65);
    assert!(!lu.metrics().sparse_fallback);
    assert_eq!((x.len(), y.len()), (n, n));
    let mut aty = vec![0.; n];
    for (i, &v) in y.iter().enumerate() {
        for &(j, entry) in a.row(i) {
            aty[j] += entry * v;
        }
    }
    for ((ax, at), rhs) in a.product(&x).into_iter().zip(aty).zip(b) {
        assert!((ax - rhs).abs() < TOL && (at - rhs).abs() < TOL);
    }
    (elapsed, x.into_iter().chain(y).map(f64::to_bits).collect())
}

fn noise(workers: usize, xs: &[Vec<Z>], repeats: usize) -> (Duration, Vec<u64>) {
    let n = xs[0].len();
    let plan = NoiseStreamPlan::build(xs.len(), n, TAPE_BUDGET_BYTES / (n / 3)).unwrap();
    let mut next = 0;
    for &(lo, hi) in plan.freq_chunks() {
        assert_eq!(lo, next);
        assert!(hi > lo);
        next = hi;
    }
    assert_eq!(next, xs.len());
    let density = |s: usize| 0.23 + (s % 17) as f64 / 19.;
    let transfer = |f: usize, s: usize| {
        let z = xs[f][s];
        z.re * z.re + z.im * z.im
    };
    let mut psd = Vec::new();
    let mut samples = Vec::with_capacity(repeats);
    for _ in 0..repeats {
        let mut next = 0;
        let start = Instant::now();
        psd = stream_accumulate(
            &plan,
            workers,
            |lo, hi| {
                assert_eq!(lo, next);
                next = hi;
                (lo..hi).map(density).collect()
            },
            transfer,
        )
        .unwrap();
        samples.push(start.elapsed());
        assert_eq!(next, n);
        std::hint::black_box(&psd);
    }
    samples.sort_unstable();
    let elapsed = samples[repeats / 2];
    assert_eq!(psd.len(), xs.len());
    for (f, &value) in psd.iter().enumerate() {
        let reference = (0..n).fold(0., |sum, s| sum + density(s) * transfer(f, s));
        assert_eq!(value.to_bits(), reference.to_bits());
    }
    (elapsed, psd.into_iter().map(f64::to_bits).collect())
}

fn run(workers: usize, bench: bool) -> ([Duration; 3], Vec<u64>) {
    let (n, count, repeats) = if bench { (4096, 64, 9) } else { (257, 16, 1) };
    let (ldl, xs) = adjoints(workers, n, count);
    let (schur, mut bits) = partition(workers);
    let (stream, psd) = noise(workers, &xs, repeats);
    bits.extend(
        xs.iter()
            .flatten()
            .flat_map(|z| [z.re.to_bits(), z.im.to_bits()]),
    );
    bits.extend(psd);
    ([ldl, schur, stream], bits)
}

fn check_pivots() {
    assert_eq!(
        ComplexSymPlan::build_interior(usize::MAX, &[], &[]).unwrap_err(),
        FactorError::DimMismatch
    );
    let empty = ComplexSymPlan::build_interior(0, &[0], &[]).unwrap();
    let mut ws = ComplexLdlWorkspace::new(&empty);
    empty.factor_into(&[], &mut ws).unwrap();
    empty.apply_into(&ws, &mut []).unwrap();
    empty.apply_multi(&ws, &mut []).unwrap();

    let plan = ComplexSymPlan::build_interior(1, &[0, 1], &[0]).unwrap();
    let mut ws = ComplexLdlWorkspace::new(&plan);
    let d = Z::new(0., 2.);
    for bad in [0., f64::NAN, f64::INFINITY, 1e-320] {
        plan.factor_into(&[d], &mut ws).unwrap();
        let mut x = [Z::new(2., -4.)];
        plan.apply_into(&ws, &mut x).unwrap();
        assert_eq!(x[0], Z::new(-2., -1.));
        assert!(plan.factor_into(&[Z::new(0., bad)], &mut ws).is_err());
        assert!(!ws.is_factored());
        assert_eq!(
            plan.apply_into(&ws, &mut x),
            Err(FactorError::SymbolicMismatch)
        );
    }

    let plan = ComplexSymPlan::build_interior(2, &[0, 2, 4], &[0, 1, 0, 1]).unwrap();
    let mut ws = ComplexLdlWorkspace::new(&plan);
    let one = Z::new(1., 0.);
    let j = Z::new(0., 1.);
    assert!(matches!(
        plan.factor_into(&[one, j, j, one * -1.], &mut ws),
        Err(FactorError::SingularPivot { col: 1, .. })
    ));
    assert!(matches!(
        plan.factor_into(&[one, Z::new(f64::NAN, 0.), j, one], &mut ws),
        Err(FactorError::NonFinite { col: 0 })
    ));
    plan.factor_into(&[one, j, j, one], &mut ws).unwrap();
    let other = ComplexSymPlan::build_interior(2, &[0, 1, 2], &[0, 1]).unwrap();
    assert_eq!(
        other.apply_into(&ws, &mut [one, j]),
        Err(FactorError::SymbolicMismatch)
    );
    let (mut a, mut b) = ([one, j], [j, one]);
    plan.apply_multi(&ws, &mut [&mut a, &mut b]).unwrap();
    assert_eq!(a, [one, Z::default()]);
    assert_eq!(b, [Z::default(), one]);
    assert!(matches!(
        plan.apply_into(&ws, &mut [Z::new(0., f64::INFINITY), one]),
        Err(FactorError::NonFinite { .. })
    ));
}

fn check_streaming() {
    assert_eq!(
        NoiseStreamPlan::build(usize::MAX, 1, 8).unwrap_err(),
        NoiseStreamError::PlanOverflow
    );
    let noise = NoiseStreamPlan::build(9, 2, TAPE_BUDGET_BYTES).unwrap();
    for workers in [1, 4, 8] {
        assert_eq!(
            stream_accumulate(&noise, workers, |_, _| vec![f64::MAX], |_, _| 1.),
            Err(NoiseStreamError::NonFiniteOrNegative {
                freq_idx: 0,
                source_idx: 1
            })
        );
        let completed = std::sync::atomic::AtomicUsize::new(0);
        use std::sync::atomic::Ordering::Relaxed;
        let psd = stream_accumulate(
            &noise,
            workers,
            |start, _| {
                assert_eq!(completed.load(Relaxed), start * noise.n_freqs());
                vec![1.]
            },
            |_, _| {
                completed.fetch_add(1, Relaxed);
                2.
            },
        )
        .unwrap();
        assert_eq!(psd, [4.; 9]);
    }
    let nested = NoiseStreamPlan::build(2, 1, 8).unwrap();
    let psd = stream_accumulate(
        &nested,
        2,
        |_, _| vec![0.5],
        |f, _| stream_accumulate(&nested, 2, |_, _| vec![2.], |k, _| (k + 1) as f64).unwrap()[f],
    )
    .unwrap();
    assert_eq!(psd, [1., 2.]);
}

#[test]
fn residuals_coverage_and_zero_ulp() {
    let (_, reference) = run(1, false);
    for workers in [4, 8] {
        let (_, bits) = run(workers, false);
        assert_eq!(bits.len(), reference.len());
        for (i, (&x, &y)) in bits.iter().zip(&reference).enumerate() {
            assert_eq!(x, y, "{workers}T word {i}");
        }
    }
    check_pivots();
    check_streaming();
}

// Capture all IEEE words on a separate pipe, outside the timed regions.
fn sample(binary: &Path, workers: usize) -> ([f64; 3], Vec<u8>) {
    let out = Command::new(binary)
        .args(["--ignored", "--exact", "paired_release", "--nocapture"])
        .env("LINEAR_SAMPLE", workers.to_string())
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let text = String::from_utf8(out.stdout).unwrap();
    let mut fields = text.split_once("LINEAR_NS ").unwrap().1.split_whitespace();
    let times = std::array::from_fn(|_| fields.next().unwrap().parse::<f64>().unwrap() / 1e6);
    assert!(!out.stderr.is_empty());
    (times, out.stderr)
}

#[test]
#[ignore = "paired release benchmark under flock -x /tmp/zams-bench.lock"]
fn paired_release() {
    if let Ok(workers) = std::env::var("LINEAR_SAMPLE") {
        let workers = workers.parse().unwrap();
        run(workers, false);
        // Take medians within each process to limit the effect of scheduling
        // pauses. The shorter noise kernel also takes nine samples per run.
        let samples = [(); 3].map(|_| run(workers, true));
        let [a, b, c] = std::array::from_fn(|i| {
            let mut times = samples.each_ref().map(|(times, _)| times[i]);
            times.sort_unstable();
            times[1].as_nanos()
        });
        let bits = &samples[0].1;
        assert!(samples.iter().all(|(_, other)| bits == other));
        println!("LINEAR_NS {a} {b} {c}");
        let bytes: Vec<_> = bits.iter().copied().flat_map(u64::to_le_bytes).collect();
        std::io::stderr().write_all(&bytes).unwrap();
        return;
    }
    let base = std::env::var_os("LINEAR_BASELINE")
        .map(PathBuf::from)
        .unwrap_or_else(|| {
            PathBuf::from(
                std::env::var_os("CARGO_TARGET_DIR")
                    .expect("set LINEAR_BASELINE to the 405dff43 test binary"),
            )
            .join("release")
            .join(format!(
                "v0490-linear-405dff43{}",
                std::env::consts::EXE_SUFFIX
            ))
        });
    assert!(
        base.is_file(),
        "set LINEAR_BASELINE to the 405dff43 test binary"
    );
    let base = base.as_path();
    let current = std::env::current_exe().unwrap();
    let mut reference = None;
    for workers in [1, 4, 8] {
        let mut pairs = Vec::new();
        for i in 0..7 {
            let ((before, old), (after, new)) = if i % 2 == 0 {
                (sample(base, workers), sample(&current, workers))
            } else {
                let candidate = sample(&current, workers);
                (sample(base, workers), candidate)
            };
            assert!(old == new, "release mismatch at {workers}T");
            assert!(
                new == *reference.get_or_insert(old),
                "worker mismatch at {workers}T"
            );
            pairs.push((before, after));
        }
        for (k, name) in ["complex_ldl", "partition", "noise_stream"]
            .iter()
            .enumerate()
        {
            let ratio = |(a, b): &([f64; 3], [f64; 3])| a[k] / b[k];
            pairs.sort_by(|x, y| ratio(x).total_cmp(&ratio(y)));
            let pair = &pairs[pairs.len() / 2];
            println!("{name} {workers}T median of 7 pairs, baseline {:.6} ms, optimized {:.6} ms, {:.3}×",
                pair.0[k], pair.1[k], ratio(pair));
        }
    }
}
