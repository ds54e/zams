//! Build this target in release mode on 405dff43 and save the test executable.
//! Then run the candidate on the same host with
//! `SPARSE_BASELINE=/path/to/saved/test flock -x /tmp/zams-bench.lock cargo test
//! --offline --locked --release -p zams-solve --test v0490_sparse_ordering_solveplan_turbo
//! -- --ignored --nocapture`. Without a baseline the benchmark reports standalone times.
#![forbid(unsafe_code)]

use std::{hint::black_box, process::Command, time::Instant};
use zams_solve::{
    linear::{
        factor_trait::FactorError,
        ldl_railless::{LdlWorkspace, Plan},
        Csc, Matrix,
    },
    sparse_lu::{CscPattern, GpLu, HelixLu, SparseLuBackend},
};

const SIZES: [usize; 3] = [5_000, 10_000, 25_000];

fn network(n: usize) -> (CscPattern, Vec<f64>) {
    let mut a = Matrix::new(n);
    for j in 0..n {
        a.add(j, j, 0.125 + (j % 7) as f64 / 80.);
        let mut connect = |i, g: f64| {
            a.add(j, j, g);
            a.add(i, i, g);
            a.add(i, j, -g);
            a.add(j, i, -g);
        };
        let g = 0.5 + (j % 13) as f64 / 17.;
        match n {
            5_000 if j > 0 => connect(j - 1, g),
            10_000 => {
                if j % 100 > 0 {
                    connect(j - 1, g);
                }
                if j >= 100 {
                    connect(j - 100, 1.25);
                }
            }
            25_000 => {
                // Five disconnected extracted nets with short, irregular cross-couplings.
                let local = j % 5000;
                if local > 0 {
                    connect(j - 1, g);
                }
                if local >= 11 && j % 3 != 0 {
                    connect(j - 11, 0.043);
                }
            }
            _ => {}
        }
    }
    let c = Csc::from(&a);
    (
        CscPattern {
            n,
            col_ptr: c.offsets,
            row_idx: c.row_indices,
        },
        c.values,
    )
}

fn check_residual(a: &CscPattern, values: &[f64], b: &[f64], x: &[f64]) {
    let mut r = b.to_vec();
    for (j, col) in a.col_ptr.windows(2).enumerate() {
        let range = col[0]..col[1];
        for (&i, &v) in a.row_idx[range.clone()].iter().zip(&values[range]) {
            r[i] -= v * x[j];
        }
    }
    let norm = |v: &[f64]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
    let relative = norm(&r) / norm(b);
    assert!(relative < 1e-11, "n={} relative residual {relative:e}", a.n);
}

// Factor an identity on the original structural slots. With no numeric swaps
// or updates the GP work vector exposes the BTF/AMD column permutation.
fn permutation(mut gp: GpLu, a: &CscPattern) -> Vec<u64> {
    let mut identity = vec![0.; a.row_idx.len()];
    for (j, col) in a.col_ptr.windows(2).enumerate() {
        let rows = &a.row_idx[col[0]..col[1]];
        identity[col[0] + rows.iter().position(|&i| i == j).unwrap()] = 1.;
    }
    gp.factor(&identity).unwrap();
    let mut x: Vec<_> = (0..a.n).map(|i| i as f64).collect();
    let mut work = vec![f64::NAN; a.n];
    gp.solve(&mut x, &mut work);
    let mut seen = vec![false; a.n];
    for (i, &v) in work.iter().enumerate() {
        assert_eq!(x[i], i as f64);
        assert_eq!(v, v as usize as f64);
        assert!(!std::mem::replace(&mut seen[v as usize], true));
    }
    work.into_iter().map(|i| i as u64).collect()
}

fn run(n: usize, workers: usize, repeats: usize) -> ([u128; 6], Vec<u64>) {
    let (a, v) = network(n);
    let start = Instant::now();
    let gp = GpLu::analyze(&a).unwrap();
    let ordering = start.elapsed().as_nanos();
    let mut bits = permutation(gp, &a);
    let start = Instant::now();
    let mut lu = HelixLu::analyze(&a, &v, workers).unwrap();
    let symbolic = start.elapsed().as_nanos();
    lu.factor(&v).unwrap();
    let start = Instant::now();
    let plan = Plan::build_interior(n, &a.col_ptr, &a.row_idx).unwrap();
    let build = start.elapsed().as_nanos();
    let mut ws = LdlWorkspace::new(&plan);
    let start = Instant::now();
    for _ in 0..repeats {
        plan.factor_into(black_box(&v), &mut ws).unwrap();
    }
    let factor = start.elapsed().as_nanos() / repeats as u128;
    let mut work = vec![0.; n];
    let mut x = vec![0.; n];
    let mut solve = [0; 2];
    let mut b: Vec<_> = (0..n).map(|i| (i % 79) as f64 / 31. - 1.).collect();
    for pass in 0..2 {
        let count = if pass == 0 { repeats } else { 1 };
        for (kind, time) in solve.iter_mut().enumerate() {
            let start = Instant::now();
            for _ in 0..count {
                x.copy_from_slice(&b);
                if kind == 0 {
                    lu.solve(&mut x, &mut work);
                } else {
                    plan.apply_into(&ws, &mut x).unwrap();
                }
                black_box(&x);
            }
            if pass == 0 {
                *time = start.elapsed().as_nanos() / count as u128;
            }
            check_residual(&a, &v, &b, &x);
            if kind == 1 && workers > 1 {
                // LDL is serial per numeric workspace. Share the immutable
                // plan across the requested number of concurrent workers.
                std::thread::scope(|scope| {
                    let check = || {
                        let mut local = LdlWorkspace::new(&plan);
                        plan.factor_into(&v, &mut local).unwrap();
                        let mut y = b.clone();
                        plan.apply_into(&local, &mut y).unwrap();
                        for (&u, &w) in x.iter().zip(&y) {
                            assert_eq!(u.to_bits(), w.to_bits());
                        }
                    };
                    for _ in 0..workers {
                        scope.spawn(check);
                    }
                });
            }
            bits.extend(x.iter().map(|x| x.to_bits()));
        }
        b.fill(0.);
        b[n / 2] = 1.;
        b[0] = -0.;
    }
    (
        [ordering, symbolic, solve[0], build, factor, solve[1]],
        bits,
    )
}

fn same_bits(reference: &[u64], actual: &[u64]) {
    assert_eq!(reference.len(), actual.len());
    for (i, (x, y)) in reference.iter().zip(actual).enumerate() {
        assert_eq!(x, y, "word {i}");
    }
}

#[test]
fn sparse_ordering_and_solves_zero_ulp() {
    for n in SIZES {
        let (_, expected) = run(n, 1, 1);
        for workers in [4, 8] {
            // A fresh caller also forces a fresh thread-local symbolic analysis.
            let (_, actual) = std::thread::spawn(move || run(n, workers, 1))
                .join()
                .unwrap();
            same_bits(&expected, &actual);
        }
    }
}

const PHASES: [&str; 6] = [
    "ordering (GP analysis)",
    "solve_plan (Helix analysis)",
    "solve_plan (solve)",
    "ldl_railless (build)",
    "ldl_railless (factor)",
    "ldl_railless (solve)",
];

#[test]
#[ignore = "paired release benchmark under flock -x /tmp/zams-bench.lock"]
fn paired_release() {
    if std::env::var_os("SPARSE_SAMPLE").is_some() {
        // Cycling through three distinct patterns evicts the two cached Helix plans.
        for n in SIZES {
            run(n, 1, 1);
        }
        for n in SIZES {
            let (times, bits) = run(n, 1, 16);
            println!("\nNS {times:?}");
            println!("BITS {bits:x?}");
        }
        return;
    }
    let Some(base) = std::env::var_os("SPARSE_BASELINE") else {
        for n in SIZES {
            for (name, ns) in PHASES.iter().zip(run(n, 1, 16).0) {
                println!("{n} {name} {:.6} ms", ns as f64 / 1e6);
            }
        }
        return;
    };
    let current = std::env::current_exe().unwrap();
    let sample = |path: &std::ffi::OsStr| {
        let out = Command::new(path)
            .args(["--ignored", "--exact", "paired_release", "--nocapture"])
            .env("SPARSE_SAMPLE", "1")
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8(out.stdout).unwrap()
    };
    let mut pairs = vec![Vec::new(); SIZES.len() * PHASES.len()];
    for pass in 0..5 {
        let (before, after) = if pass % 2 == 0 {
            (sample(&base), sample(current.as_os_str()))
        } else {
            let candidate = sample(current.as_os_str());
            (sample(&base), candidate)
        };
        let is_trace = |l: &&str| l.starts_with("BITS ");
        let mut reference = before.lines().filter(is_trace);
        let mut candidate = after.lines().filter(is_trace);
        for n in SIZES {
            assert!(
                reference.next().unwrap() == candidate.next().unwrap(),
                "{n} release bit mismatch"
            );
        }
        let ns = |s: &str| {
            let values: Vec<f64> = s
                .lines()
                .filter_map(|l| l.strip_prefix("NS ["))
                .flat_map(|l| l.trim_end_matches(']').split(", "))
                .map(|x| x.parse().unwrap())
                .collect();
            assert_eq!(values.len(), pairs.len());
            values
        };
        let timings = ns(&before).into_iter().zip(ns(&after));
        for (pair, (a, b)) in pairs.iter_mut().zip(timings) {
            pair.push((a / b, a, b));
        }
    }
    for (i, pair) in pairs.iter_mut().enumerate() {
        pair.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (ratio, a, b) = pair[pair.len() / 2];
        println!(
            "{} 1T {} {:.6} -> {:.6} ms ({ratio:.3}×)",
            SIZES[i / PHASES.len()],
            PHASES[i % PHASES.len()],
            a / 1e6,
            b / 1e6
        );
    }
}

#[test]
fn degenerate_patterns_and_failed_refactors() {
    for n in [0, 1] {
        let (a, v) = network(n);
        let mut lu = HelixLu::analyze(&a, &v, 4).unwrap();
        lu.factor(&v).unwrap();
        let mut x = vec![0.5; n];
        lu.solve(&mut x, &mut vec![0.; n]);
        assert_eq!(x, vec![4.; n]);
        let plan = Plan::build_interior(n, &a.col_ptr, &a.row_idx).unwrap();
        let mut ws = LdlWorkspace::new(&plan);
        plan.factor_into(&v, &mut ws).unwrap();
        let mut rhs = vec![0.5; n];
        plan.apply_into(&ws, &mut rhs).unwrap();
        assert_eq!(rhs, x);
    }
    let a = CscPattern {
        n: 1,
        col_ptr: vec![0, 2],
        row_idx: vec![0, 0],
    };
    assert!(HelixLu::analyze(&a, &[1., 2.], 1).is_err());
    let p = Plan::build_interior(1, &a.col_ptr, &a.row_idx).unwrap();
    let mut ws = LdlWorkspace::new(&p);
    for bad in [0., -1., f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
        p.factor_into(&[1., 2.], &mut ws).unwrap();
        assert!(p.factor_into(&[0., bad], &mut ws).is_err());
        assert_eq!(
            p.apply_into(&ws, &mut [1.]),
            Err(FactorError::SymbolicMismatch)
        );
    }
    p.factor_into(&[1., 2.], &mut ws).unwrap();
    let mut first = [6.];
    let invalid = Err(FactorError::NonFinite { col: 0 });
    assert_eq!(p.apply_into(&ws, &mut [f64::NAN]), invalid);
    assert_eq!(
        p.apply_multi(&ws, &mut [&mut first, &mut [f64::INFINITY]]),
        invalid
    );
    assert_eq!(first, [6.]);
    ws.rhs4_mut()[0] = [6., 3., -1., f64::NEG_INFINITY];
    assert_eq!(p.apply_multi4(&mut ws), invalid);
    assert_eq!(ws.rhs4_mut()[0][0], 6.);
    let (a, _) = network(1);
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(HelixLu::analyze(&a, &[bad], 1).is_err());
    }
    let mut lu = HelixLu::analyze(&a, &[0.], 1).unwrap();
    assert!(lu.factor(&[0.]).is_err());
}

#[test]
fn reordered_duplicate_edges_keep_stamp_order() {
    // Leaf-first AMD reverses the hub edges. The three off-diagonal
    // contributions to (0, 1) lose the -1 if it is added too early.
    let p = Plan::build_interior(4, &[0, 1, 5, 7, 9], &[0, 0, 1, 0, 0, 2, 0, 0, 3]).unwrap();
    let mut ws = LdlWorkspace::new(&p);
    let mut v = [3., 1e16, 2., -1e16, -1., 2., -1., -1., 2.];
    for _ in 0..2 {
        p.factor_into(&v, &mut ws).unwrap();
        let mut x = [0., 1., 1., 1.];
        p.apply_into(&ws, &mut x).unwrap();
        assert_eq!(x, [1.; 4]);
        v[0] = 1.5;
        assert!(matches!(
            p.factor_into(&v, &mut ws),
            Err(FactorError::SingularPivot { pivot: 0., .. })
        ));
        v[0] = 3.;
    }
}
