//! Build this test on 405dff43 with --release --no-run and save the executable.
//! Set LU_BASELINE to its path for paired measurements, then run
//! cargo test --release -p zams-solve --test v0490_sparse_lu_turbo -- --ignored --nocapture

use std::{hint::black_box, time::Instant};
use zams_solve::{
    linear::{Csc, Matrix},
    sparse_lu::{CscPattern, HelixLu, RefactorStatus},
    CircuitBuilder, Result, GROUND,
};

// Reuse the native BSIM4 suite's SkyWater TT bins. Stamp the cell once and
// replicate its terminal and private-node Jacobians along a resistive rail.
fn inverter() -> Result<(Matrix, Matrix)> {
    let mut b = CircuitBuilder::new();
    let [gate, drain, dd] = ["g", "d", "dd"].map(|s| b.node(s));
    for (label, model, source) in [
        ("const SKY_N:", "nmos", GROUND),
        ("const SKY_P:", "pmos", dd),
    ] {
        let card = include_str!("../src/osdi/bsim4_soa.rs")
            .split_once(label)
            .unwrap()
            .1
            .split('"')
            .nth(1)
            .unwrap()
            .split_whitespace()
            .map(|field| {
                let (name, value) = field.split_once('=').unwrap();
                (name.into(), value.parse().unwrap())
            })
            .collect::<Vec<_>>();
        b.add_osdi_instance(
            model,
            &card,
            &[],
            &[("l".into(), 160e-9), ("w".into(), 1.1e-6)],
            &[drain, gate, source, source],
            27.,
        )?;
    }
    b.capacitor(drain, GROUND, 4e-15);
    let cell = b.build()?;
    let mut x = cell.initial();
    x[gate.0] = 0.81;
    x[drain.0] = 1.02;
    x[dd.0] = 1.8;
    // D', S', B', SB, DB start at their external terminal biases.
    assert_eq!(x.len(), 13);
    for (private, rail) in x[3..].as_chunks_mut::<5>().0.iter_mut().zip([0., 1.8]) {
        private.fill(rail);
        private[0] = 1.02;
    }
    cell.transient_jacobians(0., &x)
}

struct Case {
    pattern: CscPattern,
    nominal: Vec<f64>,
    stamps: [Vec<f64>; 2],
}

fn ring(rows: usize, pivot: bool) -> Result<Case> {
    let (g, c) = inverter()?;

    let width = g.dim() - 1;
    let count = (rows - 2) / width;
    let n = 2 + count * width;
    let stamp = |alpha: f64| {
        let mut a = Matrix::new(n);
        // Series resistance in the voltage-source equation. Short it
        // after analysis to exercise numerical partial pivoting.
        a.add(0, 0, -2.);
        a.add(0, 1, 1.);
        a.add(1, 0, 1.);
        let mut supply = 1;
        for stage in 0..count {
            let base = 2 + stage * width;
            let gate = if stage == 0 { n - width } else { base - width };
            let node = |i: usize| if i == 0 { gate } else { base + i - 1 };
            for i in 0..g.dim() {
                for &(j, v) in g.row(i) {
                    a.add(node(i), node(j), v);
                }
                for &(j, v) in c.row(i) {
                    a.add(node(i), node(j), alpha * v);
                }
            }
            let dd = node(2);
            for (p, q) in [(dd, supply), (supply, dd)] {
                a.add(p, p, 4.);
                a.add(p, q, -4.);
            }
            supply = dd;
        }
        Csc::from(&a)
    };
    let a = stamp(5e11);
    let b = stamp(4e11);
    assert_eq!(a.row_indices, b.row_indices);
    assert_eq!(a.offsets, b.offsets);
    let nominal = a.values;
    let mut stamps = [nominal.clone(), b.values];
    if pivot {
        for v in &mut stamps {
            v[0] = 0.;
        }
    }
    Ok(Case {
        pattern: CscPattern {
            n,
            col_ptr: a.offsets,
            row_idx: a.row_indices,
        },
        nominal,
        stamps,
    })
}

fn inputs(n: usize) -> [Vec<f64>; 4] {
    std::array::from_fn(|r| {
        (0..n)
            .map(|i| ((i * 13 + r * 41) % 97) as f64 * 1e-7 - 4.8e-6)
            .collect()
    })
}

// On the release this extension supplies the original four scalar solves.
// The inherent method takes precedence on builds with batched substitution.
trait ScalarBatch {
    fn solve_many(&self, rhs: &mut [&mut [f64]; 4], work: &mut [[f64; 4]]);
}

impl ScalarBatch for HelixLu {
    fn solve_many(&self, rhs: &mut [&mut [f64]; 4], work: &mut [[f64; 4]]) {
        for b in rhs {
            self.solve(b, &mut work.as_flattened_mut()[..b.len()]);
        }
    }
}

fn batch(lu: &HelixLu, x: &mut [Vec<f64>; 4], work: &mut [[f64; 4]]) {
    lu.solve_many(&mut x.each_mut().map(Vec::as_mut_slice), work);
}

fn exact(actual: &[Vec<f64>; 4], reference: &[Vec<f64>; 4]) {
    for (i, (a, b)) in actual
        .iter()
        .flatten()
        .zip(reference.iter().flatten())
        .enumerate()
    {
        assert_eq!(a.to_bits(), b.to_bits(), "word {i}: {a} vs {b}");
    }
}

fn residual(a: &CscPattern, values: &[f64], b: &[f64], x: &[f64]) {
    let mut r = b.to_vec();
    for (j, &v) in x.iter().enumerate() {
        let slots = a.col_ptr[j]..a.col_ptr[j + 1];
        for (&i, &m) in a.row_idx[slots.clone()].iter().zip(&values[slots]) {
            r[i] -= m * v;
        }
    }
    for (i, v) in r.into_iter().enumerate() {
        assert!(v.abs() < 1e-12, "residual at row {i} = {v:e}");
    }
}

// A complete binary RC tree numbered from its leaves upward. At each
// depth AMD peels in index order. Unit diagonal at analysis gives unit
// scales. The independent two-row source block forces a known row swap.
fn tree(size: usize, pivot: bool) -> Case {
    let mut a = Matrix::new(size + 2);
    for i in 0..size + 2 {
        a.add(i, i, 1.);
    }
    for i in 0..size - 1 {
        let p = size.div_ceil(2) + i / 2;
        let g = -0.07 - (i % 13) as f64 * 0.003;
        a.add(i, p, g);
        a.add(p, i, g);
    }
    a.add(size, size + 1, 0.25);
    a.add(size + 1, size, 0.5);
    let initial = Csc::from(&a);
    if pivot {
        a.add(size, size, -1.);
    }
    let first = Csc::from(&a);
    for i in (0..size).step_by(23) {
        a.add(i, i, 0.031);
    }
    let second = Csc::from(&a);
    Case {
        pattern: CscPattern {
            n: size + 2,
            col_ptr: initial.offsets,
            row_idx: initial.row_indices,
        },
        nominal: initial.values,
        stamps: [first.values, second.values],
    }
}

fn reference_tree(values: &[f64], pattern: &CscPattern, mut x: Vec<f64>) -> Vec<f64> {
    let n = x.len() - 2;
    let mut d: Vec<_> = (0..n)
        .map(|j| {
            let first = pattern.col_ptr[j];
            let pos = pattern.row_idx[first..pattern.col_ptr[j + 1]]
                .binary_search(&j)
                .unwrap();
            values[first + pos]
        })
        .collect();
    let edge = |i: usize| values[pattern.col_ptr[i + 1] - 1];
    // One scalar Schur complement and RHS update per edge.
    for i in 0..n - 1 {
        let p = n.div_ceil(2) + i / 2;
        let l = edge(i) / d[i];
        d[p] -= l * edge(i);
        x[p] -= l * x[i];
    }
    x[n - 1] /= d[n - 1];
    for i in (0..n - 1).rev() {
        let p = n.div_ceil(2) + i / 2;
        x[i] = (x[i] - edge(i) * x[p]) / d[i];
    }
    if values[pattern.col_ptr[n]] == 0. {
        x.swap(n, n + 1);
        x[n + 1] /= 0.25;
        x[n] = (x[n] - x[n + 1]) / 0.5;
    } else {
        x[n + 1] = (x[n + 1] - 0.5 * x[n]) / (1. - 0.5 * 0.25);
        x[n] -= 0.25 * x[n + 1];
    }
    x
}

const CASES: [(usize, bool); 4] = [(2050, false), (8194, false), (20000, false), (8194, true)];

fn check(case: &Case, pivot: bool, is_tree: bool) -> Result<Vec<[Vec<f64>; 4]>> {
    let Case {
        pattern,
        nominal,
        stamps,
    } = case;
    let n = pattern.n;
    let dense = inputs(n);
    let mut sparse = dense.clone();
    if !is_tree {
        sparse[2].fill(0.);
        sparse[2][n / 2] = 1e-6;
        sparse[3].fill(-0.);
    }
    let mut work = vec![[0.; 4]; n];
    let mut baseline = Vec::new();
    for workers in [1, 4, 8] {
        let mut lu = HelixLu::analyze(pattern, nominal, workers)?;
        lu.factor(nominal)?;
        for (step, values) in [&stamps[0], &stamps[1], &stamps[1], &stamps[0]]
            .into_iter()
            .enumerate()
        {
            assert_eq!(lu.refactor(values)? == RefactorStatus::Repivoted, pivot);
            let b = if step < 2 { &dense } else { &sparse };
            let mut x = b.clone();
            batch(&lu, &mut x, &mut work);
            let mut single = b.clone();
            ScalarBatch::solve_many(
                &lu,
                &mut single.each_mut().map(Vec::as_mut_slice),
                &mut work,
            );
            exact(&x, &single);
            for (solution, rhs) in x.iter().zip(b) {
                residual(pattern, values, rhs, solution);
            }
            if is_tree {
                exact(
                    &x,
                    &b.clone().map(|rhs| reference_tree(values, pattern, rhs)),
                );
            } else if workers == 1 {
                let mut fresh = HelixLu::analyze(pattern, nominal, 1)?;
                fresh.factor(values)?;
                let mut reference = b.clone();
                for rhs in &mut reference {
                    fresh.solve(rhs, &mut work.as_flattened_mut()[..n]);
                }
                exact(&x, &reference);
            }
            if workers == 1 {
                baseline.push(x);
            } else {
                exact(&x, &baseline[step]);
            }
        }
    }
    Ok(baseline)
}

#[test]
fn sparse_lu_zero_ulp() -> Result<()> {
    for pivot in [false, true] {
        for size in [2047, 16383] {
            check(&tree(size, pivot), pivot, true)?;
        }
    }
    for (rows, pivot) in CASES {
        check(&ring(rows, pivot)?, pivot, false)?;
    }
    Ok(())
}

// All inputs and factors are built outside these loops. Start and finish
// with stamp 1, alternating on every measured refactor. Times include
// restoring the in-place RHS buffers and exclude the bit comparisons.
fn measure(case: &Case, pivot: bool) -> Result<[f64; 3]> {
    let Case {
        pattern,
        nominal,
        stamps,
    } = case;
    let n = pattern.n;
    let mut lu = HelixLu::analyze(pattern, nominal, 1)?;
    lu.factor(&stamps[0])?;
    assert_eq!(lu.refactor(&stamps[1])? == RefactorStatus::Repivoted, pivot);
    let b = inputs(n);
    let mut x = b.clone();
    let mut w = vec![[0.; 4]; n];
    let iters = 2 * (500_000 / n);
    batch(&lu, &mut x, &mut w);
    lu.solve(&mut x[0], &mut w.as_flattened_mut()[..n]);

    let start = Instant::now();
    for j in 0..iters {
        black_box(lu.refactor(&stamps[j % 2])?);
    }
    let factor = start.elapsed();
    let start = Instant::now();
    for _ in 0..iters * 4 {
        x[0].copy_from_slice(&b[0]);
        lu.solve(&mut x[0], &mut w.as_flattened_mut()[..n]);
        black_box(&x[0]);
    }
    let single = start.elapsed();
    let start = Instant::now();
    for _ in 0..iters {
        x.clone_from(&b);
        batch(&lu, &mut x, &mut w);
        black_box(&x);
    }
    let multi = start.elapsed();
    Ok([factor, single / 4, multi].map(|d| d.as_secs_f64() * 1000. / iters as f64))
}

fn sample(binary: &std::path::Path, compare: bool) -> (Vec<[f64; 3]>, Vec<String>) {
    let result = std::process::Command::new(binary)
        .args(["--ignored", "--exact", "paired_release", "--nocapture"])
        .env("LU_SAMPLE", if compare { "bits" } else { "time" })
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let mut times = Vec::new();
    let mut bits = Vec::new();
    for line in String::from_utf8(result.stdout).unwrap().lines() {
        if let Some(record) = line.strip_prefix("LU_MS ") {
            let mut fields = record.split_whitespace();
            times.push(std::array::from_fn(|_| {
                fields.next().unwrap().parse().unwrap()
            }));
        } else if line.starts_with("LU_BITS ") {
            bits.push(line.to_owned());
        }
    }
    assert_eq!(times.len(), CASES.len());
    if compare {
        assert_eq!(bits.len(), CASES.len());
    }
    (times, bits)
}

#[test]
#[ignore = "release paired benchmark"]
fn paired_release() -> Result<()> {
    let mode = std::env::var("LU_SAMPLE").ok();
    let Some(base) = std::env::var_os("LU_BASELINE").filter(|_| mode.is_none()) else {
        for (rows, pivot) in CASES {
            let case = ring(rows, pivot)?;
            let [r, s, m] = measure(&case, pivot)?;
            println!(
                "LU_MS {r} {s} {m} ({} rows, pivoted={pivot})",
                case.pattern.n
            );
            if mode.as_deref() == Some("bits") {
                let results = check(&case, pivot, false)?;
                let words: Vec<_> = results
                    .iter()
                    .flatten()
                    .flatten()
                    .map(|x| x.to_bits())
                    .collect();
                println!("LU_BITS {words:016x?}");
            }
        }
        return Ok(());
    };
    let current = std::env::current_exe().unwrap();
    let mut pairs = Vec::new();
    for round in 0..7 {
        let run = |p| sample(p, round == 0);
        let ((before, a), (after, b)) = if round % 2 == 0 {
            (run(base.as_ref()), run(&current))
        } else {
            let candidate = run(&current);
            (run(base.as_ref()), candidate)
        };
        assert!(a == b, "release and candidate solution bits differ");
        pairs.push((before, after));
    }
    // Report the actual pair at the median ratio for each operation.
    for (i, (rows, pivot)) in CASES.into_iter().enumerate() {
        let n = ring(rows, pivot)?.pattern.n;
        for (op, label) in ["refactor", "solve", "solve x4"].iter().enumerate() {
            pairs.sort_by(|(a, b), (c, d)| (a[i][op] / b[i][op]).total_cmp(&(c[i][op] / d[i][op])));
            let (before, after) = &pairs[pairs.len() / 2];
            let (a, b) = (before[i][op], after[i][op]);
            println!(
                "{n} rows pivoted={pivot} 1T {label} {a:.6} -> {b:.6} ms ({:.3}x)",
                a / b
            );
        }
    }
    Ok(())
}
