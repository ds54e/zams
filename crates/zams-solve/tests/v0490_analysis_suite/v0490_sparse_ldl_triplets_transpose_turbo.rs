//! Same-machine sparse kernel regression and paired release timings.
use std::hint::black_box;
use std::time::{Duration, Instant};
use zams_solve::linear::{Backend, LinearLu, Matrix};
use zams_solve::sparse_lu::{CscPattern, HelixLu};
use zams_solve::{CircuitBuilder, Config, Method, Result, Simulator, Source, GROUND};

type Stamp = (usize, usize, f64);

fn bits(values: &[f64]) -> Vec<u64> {
    values.iter().map(|x| x.to_bits()).collect()
}

fn check_transpose(a: &Matrix) -> Result<Matrix> {
    let at = a.transpose()?;
    let twice = at.transpose()?;
    assert_eq!(at.dim(), a.dim());
    assert_eq!(at.nnz(), a.nnz());
    for i in 0..a.dim() {
        let row = |m: &Matrix| {
            m.row(i)
                .iter()
                .map(|&(j, v)| (j, v.to_bits()))
                .collect::<Vec<_>>()
        };
        assert_eq!(row(a), row(&twice));
        for &(j, v) in a.row(i) {
            assert_eq!(at.get(j, i).to_bits(), v.to_bits());
        }
    }
    Ok(at)
}

fn check_triplets<const COMPENSATED: bool>(n: usize, entries: &[Stamp]) -> Result<()> {
    let (a, v) = CscPattern::try_from_triplets::<COMPENSATED>(n, entries)?;
    let mut sorted = entries.to_vec();
    sorted.sort_by_key(|&(i, j, _)| (j, i));
    let mut ptr = vec![0];
    let mut rows = Vec::new();
    let mut expected = Vec::new();
    for run in sorted.chunk_by(|x, y| x.0 == y.0 && x.1 == y.1) {
        let (i, j, mut sum) = run[0];
        ptr.resize(j + 1, rows.len());
        rows.push(i);
        let mut tail = 0.;
        for &(_, _, x) in &run[1..] {
            let next = sum + x;
            if COMPENSATED {
                let hi = next - sum;
                tail += (sum - (next - hi)) + (x - hi);
            }
            sum = next;
        }
        expected.push(if COMPENSATED { sum + tail } else { sum });
    }
    ptr.resize(n + 1, rows.len());
    assert_eq!(ptr, a.col_ptr);
    assert_eq!(rows, a.row_idx);
    assert_eq!(bits(&expected), bits(&v));
    Ok(())
}

#[test]
fn sparse_edge_cases() -> Result<()> {
    for n in [0, 1, 13] {
        check_triplets::<true>(n, &[])?;
        check_transpose(&Matrix::new(n))?;
    }
    let empty = Matrix::new(0);
    assert!(LinearLu::factor(&empty, &Backend::Auto, 1)?
        .solve_transpose(&[])?
        .is_empty());
    let mut a = Matrix::new(1);
    a.add(0, 0, 4.);
    let mut lu = LinearLu::factor(&a, &Backend::Sparse, 1)?;
    assert_eq!(lu.solve_transpose(&[2.])?, [0.5]);
    assert!(lu.solve_transpose(&[]).is_err());
    assert!(lu.solve_transpose(&[f64::NAN]).is_err());
    assert!(LinearLu::factor(&a, &Backend::Auto, 0).is_err());
    a.add(0, 0, -4.);
    assert_eq!(check_transpose(&a)?.nnz(), 1);
    assert!(LinearLu::factor(&a, &Backend::Auto, 1).is_err());
    // Weakly tied floating pairs can survive numeric factorization. A
    // failed rank check must never be cached as a pass, even for zero RHS.
    let mut island = Matrix::new(4);
    for (i, j, g) in [(0, 1, 3.), (2, 3, 3.), (0, 2, 2_f64.powi(-30))] {
        island.add(i, i, g);
        island.add(j, j, g);
        island.add(i, j, -g);
        island.add(j, i, -g);
    }
    for backend in [Backend::Auto, Backend::Sparse] {
        if let Ok(mut lu) = LinearLu::factor(&island, &backend, 1) {
            assert!(lu.solve_transpose(&[1., -1., 0., 0.]).is_err());
            assert!(lu.solve_transpose(&[0.; 4]).is_err());
        }
    }
    // Cancellation on the constrained row can trigger a forward retry
    // with sparse pivots. Compare to a fresh adjoint with the active backend.
    let mut mna = Matrix::new(2);
    mna.add(0, 0, 1.5);
    mna.add(0, 1, 1.67);
    mna.add(1, 0, 1.);
    let mut lu = LinearLu::factor(&mna, &Backend::Auto, 1)?;
    lu.solve_transpose(&[1., 2.])?;
    check_residual(&mna, &lu.solve(&[1., 0.])?, &[1., 0.]);
    let backend = if lu.metrics().sparse_fallback {
        Backend::Sparse
    } else {
        Backend::Auto
    };
    let expected = LinearLu::factor(&mna, &backend, 1)?.solve_transpose(&[1., 2.])?;
    assert_eq!(bits(&lu.solve_transpose(&[1., 2.])?), bits(&expected));

    for (j, v) in [(1, 1.), (usize::MAX, 1.), (0, f64::NAN), (0, f64::INFINITY)] {
        let mut bad = Matrix::new(1);
        bad.add(0, j, v);
        assert!(bad.transpose().is_err());
        assert!(LinearLu::factor(&bad, &Backend::Auto, 1).is_err());
        assert!(CscPattern::try_from_triplets::<false>(1, &[(0, j, v)]).is_err());
        assert!(CscPattern::try_from_triplets::<true>(1, &[(j, 0, v)]).is_err());
    }
    assert!(CscPattern::try_from_triplets::<false>(0, &[(0, 0, 1.)]).is_err());
    assert!(CscPattern::try_from_triplets::<true>(usize::MAX, &[]).is_err());
    assert!(CscPattern::try_from_triplets::<false>(1, &[(0, 0, f64::MAX); 2]).is_err());
    check_triplets::<true>(1, &[(0, 0, 1e20), (0, 0, 1.), (0, 0, -1e20)])?;
    for count in [0, 1, 32, 33, 128] {
        let mut entries = vec![
            (3, 5, 1e20),
            (1, 5, -0.),
            (3, 5, 1.),
            (3, 5, -1e20),
            (6, 3, 2.),
            (6, 3, -2.),
        ];
        entries.extend((0..count).rev().map(|i| (i % 31, 7, (i as f64 - 17.) / 7.)));
        check_triplets::<false>(41, &entries)?;
        check_triplets::<true>(41, &entries)?;
        entries.sort_by_key(|e| e.0);
        check_triplets::<true>(41, &entries)?;
    }
    Ok(())
}

// Ladder or coupled extraction strip. Scale one side of each edge to
// distinguish the adjoint from the forward action. Two shunts share a slot.
fn stamps(n: usize, width: usize) -> Vec<Stamp> {
    let mut entries = Vec::with_capacity(n * 10);
    for i in 0..n {
        entries.push((i, i, 0.25));
        entries.push((i, i, (1 + i % 23) as f64 / 51.));
        let mut connect = |j| {
            let g = 1. / (2 + (i + j) % 17) as f64;
            entries.extend([(i, i, g), (j, j, g), (i, j, -g), (j, i, -0.875 * g)]);
        };
        if i % width != 0 {
            connect(i - 1);
        }
        if i >= width {
            connect(i - width);
        }
    }
    entries
}

fn adjoint_matrix(n: usize, entries: &[Stamp]) -> Matrix {
    let mut a = Matrix::new(n);
    for &(i, j, v) in entries {
        a.add(i, j, v);
    }
    a
}

fn check_residual(a: &Matrix, x: &[f64], b: &[f64]) {
    assert_eq!(a.dim(), x.len());
    assert_eq!(x.len(), b.len());
    for (i, (ax, &rhs)) in a.product(x).into_iter().zip(b).enumerate() {
        assert!((ax - rhs).abs() < 1e-11, "row {i}, Ax={ax}, b={rhs}");
    }
}

// Use the public transient entry point so a fallback to LU cannot silently
// stand in for the private LDL kernel. The second step changes G + C/h.
fn rc(n: usize, width: usize, workers: usize) -> Result<Simulator> {
    let mut builder = CircuitBuilder::new();
    builder.reserve_rc(n, 2 * n, n);
    let nodes: Vec<_> = (0..n).map(|i| builder.node(&format!("v{i}"))).collect();
    for (i, &v) in nodes.iter().enumerate() {
        if i % width != 0 {
            builder.resistor(v, nodes[i - 1], 2. + (i % 7) as f64);
        }
        if i >= width {
            builder.resistor(v, nodes[i - width], 3. + (i % 5) as f64);
        }
        builder.capacitor(v, GROUND, (1 + i % 5) as f64 * 1e-10);
        if i % 11 == 0 {
            builder.current(GROUND, v, Source::Dc(1e-3));
        }
    }
    builder.voltage(GROUND, nodes[0], Source::Dc(-0.75));
    Simulator::new(
        builder.build()?,
        Config {
            backend: Backend::Sparse,
            method: Method::BackwardEuler,
            initial_step: 1e-9,
            max_step: 1e-9,
            adaptive: false,
            uic: true,
            osdi_workers: workers,
            spd_ldlt: true,
            ..Config::default()
        },
        vec![],
        true,
    )
}

fn advance(sim: &mut Simulator, end: f64) -> Result<Duration> {
    let h = end - sim.time;
    let initial_charge = sim.accepted_charge().to_vec();
    let before = sim.circuit.newton_timing();
    let hits = sim.circuit.ldlt_stats().0;
    let calls = sim.circuit.sparse_calls();
    sim.advance(end)?;
    let after = sim.circuit.newton_timing();
    let (now, retries, _) = sim.circuit.ldlt_stats();
    assert!(now > hits);
    assert_eq!(retries, 0);
    assert_eq!(calls, sim.circuit.sparse_calls());
    assert!(sim.circuit.ldlt_max_error() < 1e-11);
    // Independent backward Euler equation in original circuit coordinates.
    let flow = sim.circuit.dc_residual(sim.time, &sim.x)?;
    assert_eq!(initial_charge.len(), flow.len());
    assert_eq!(sim.accepted_charge().len(), flow.len());
    for (i, &f) in flow.iter().enumerate() {
        let r = f + (sim.accepted_charge()[i] - initial_charge[i]) / h;
        assert!(r.abs() < 1e-11, "LDL residual {r} in row {i}");
    }
    Ok((after.lu_factor_time - before.lu_factor_time)
        + (after.lu_solve_time - before.lu_solve_time))
}

fn parity(n: usize, width: usize) -> Result<Vec<u64>> {
    let entries = stamps(n, width);
    check_triplets::<false>(n, &entries)?;
    check_triplets::<true>(n, &entries)?;
    let (pattern, values) = CscPattern::try_from_triplets::<false>(n, &entries)?;
    let a = adjoint_matrix(n, &entries);
    let at = check_transpose(&a)?;
    let rhs: Vec<_> = (0..n).map(|i| (i % 43) as f64 / 43. - 0.5).collect();
    let mut reference = None;
    for workers in [1, 4, 8] {
        let mut sim = rc(n, width, workers)?;
        let mut actual = Vec::new();
        for end in [1e-9, 1.75e-9] {
            advance(&mut sim, end)?;
            actual.extend(bits(&sim.x));
        }
        let mut forward = HelixLu::analyze(&pattern, &values, workers)?;
        forward.factor(&values)?;
        let mut solution = rhs.clone();
        forward.solve(&mut solution, &mut vec![0.; n]);
        check_residual(&a, &solution, &rhs);
        actual.extend(bits(&solution));
        let mut lu = LinearLu::factor(&a, &Backend::Sparse, workers)?;
        for b in [&rhs, &sim.x[..n]] {
            check_residual(&a, &lu.solve(b)?, b);
            let x = lu.solve_transpose(b)?;
            check_residual(&at, &x, b);
            let fresh = LinearLu::factor(&a, &Backend::Sparse, workers)?.solve_transpose(b)?;
            assert_eq!(bits(&fresh), bits(&x));
            actual.extend(bits(&x));
        }
        assert_eq!(&actual, reference.get_or_insert_with(|| actual.clone()));
    }
    Ok(reference.unwrap())
}

#[test]
fn sparse_rc_and_pex_zero_ulp() -> Result<()> {
    for width in [1, 8] {
        parity(10_000, width)?;
    }
    Ok(())
}

const KERNELS: [&str; 5] = [
    "LDL plan + factor + solve",
    "LDL refactor + solve",
    "COO to CSC",
    "CSR transpose",
    "transpose solve",
];

fn timed<T>(mut f: impl FnMut() -> Result<T>) -> Result<(T, Duration)> {
    let mut result = f()?;
    let mut times = Vec::new();
    for _ in 0..9 {
        let start = Instant::now();
        let value = black_box(f()?);
        times.push(start.elapsed());
        result = value;
    }
    times.sort_unstable();
    Ok((result, times[4]))
}

fn sample(n: usize, width: usize) -> Result<([Duration; 5], Vec<u64>)> {
    let mut sim = rc(n, width, 1)?;
    let cold = advance(&mut sim, 1e-9)?;
    let mut output = bits(&sim.x);
    let warm = advance(&mut sim, 1.75e-9)?;
    output.extend(bits(&sim.x));
    let entries = stamps(n, width);
    let ((csc, values), triplets) =
        timed(|| CscPattern::try_from_triplets::<false>(n, black_box(&entries)))?;
    output.extend(csc.col_ptr.iter().chain(&csc.row_idx).map(|&i| i as u64));
    output.extend(bits(&values));
    let a = adjoint_matrix(n, &entries);
    let (at, transpose) = timed(|| black_box(&a).transpose())?;
    let mut lu = LinearLu::factor(&a, &Backend::Sparse, 1)?;
    let rhs = &sim.x[..n];
    let (x, adjoint) = timed(|| lu.solve_transpose(black_box(rhs)))?;
    check_residual(&at, &x, rhs);
    output.extend(bits(&x));
    Ok(([cold, warm, triplets, transpose, adjoint], output))
}

fn emit_samples(verify: bool) -> Result<()> {
    use std::io::Write;
    for (n, width) in [(10_000, 8), (50_000, 1)] {
        let (times, mut words) = sample(n, width)?;
        let nanos = times.map(|t| t.as_nanos().to_string());
        println!("\ntimings {}", nanos.join(" "));
        if verify {
            words.extend(parity(n, width)?);
            let mut out = std::io::BufWriter::new(std::io::stdout().lock());
            write!(out, "bits ").unwrap();
            for w in words {
                write!(out, "{w:016x}").unwrap();
            }
            writeln!(out).unwrap();
        }
    }
    Ok(())
}

fn measure(exe: &std::path::Path, verify: bool) -> (Vec<u128>, Vec<String>) {
    let child = std::process::Command::new(exe)
        .args([
            "--ignored",
            "--exact",
            "paired_release_benchmark",
            "v0490_sparse_ldl_triplets_transpose_turbo::paired_release_benchmark",
            "--nocapture",
        ])
        .env("SPARSE_SAMPLE", if verify { "verify" } else { "time" })
        .output()
        .unwrap_or_else(|e| panic!("cannot run {} ({e})", exe.display()));
    assert!(
        child.status.success(),
        "{}",
        String::from_utf8_lossy(&child.stderr)
    );
    let stdout = String::from_utf8(child.stdout).unwrap();
    let times: Vec<_> = stdout
        .lines()
        .filter_map(|line| line.strip_prefix("timings "))
        .flat_map(str::split_whitespace)
        .map(|s| s.parse().unwrap())
        .collect();
    let words: Vec<_> = stdout
        .lines()
        .filter_map(|line| line.strip_prefix("bits "))
        .map(String::from)
        .collect();
    assert_eq!(times.len(), 2 * KERNELS.len());
    assert_eq!(words.len(), if verify { 2 } else { 0 });
    (times, words)
}

// To prepare the reference, copy this test and just the try_from_triplets
// wrapper into a clean 405dff43 checkout. Its matrix conversion is the
// existing CSR-to-CSC map and scatter. Add this adapter to linear/transpose.rs
//
// impl Matrix {
//     pub fn transpose(&self) -> Result<Self> {
//         let map = crate::sparse_lu::CscPattern::from_matrix(self)?;
//         let mut values = vec![0.; map.csr_to_csc.len()];
//         for ((_, v), slot) in self.rows().flatten().zip(&map.csr_to_csc) {
//             values[*slot] = *v;
//         }
//         Ok(Self::from_transposed_csc(map.pattern, values, true))
//     }
// }
//
// Build the standalone reference with cargo test --offline --locked --release -p zams-solve
// --test v0490_sparse_ldl_triplets_transpose_turbo --no-run. Save the
// resulting executable before rebuilding and set SPARSE_BASELINE to its
// path. Run five alternating pairs with full bit comparison on the first.
// flock -x /tmp/zams-bench.lock cargo test --offline --locked --release \
//   -p zams-solve --test v0490_analysis_suite -- v0490_sparse_ldl_triplets_transpose_turbo:: --ignored --nocapture
#[test]
#[ignore = "paired release benchmark with the 405dff43 executable"]
fn paired_release_benchmark() -> Result<()> {
    if let Ok(mode) = std::env::var("SPARSE_SAMPLE") {
        return emit_samples(mode == "verify");
    }
    let base = std::env::var_os("SPARSE_BASELINE")
        .map(std::path::PathBuf::from)
        .unwrap_or_else(|| {
            std::path::PathBuf::from(
                std::env::var_os("CARGO_TARGET_DIR")
                    .expect("set SPARSE_BASELINE to the release test executable"),
            )
            .join("release/v0490-sparse-405dff43")
        });
    let candidate = std::env::current_exe().unwrap();
    let mut samples = [Vec::new(), Vec::new()];
    let mut reference = None;
    for round in 0..5 {
        for side in [round % 2, 1 - round % 2] {
            let (times, words) = measure([&base, &candidate][side], round == 0);
            if round == 0 {
                if let Some(expected) = &reference {
                    assert!(
                        expected == &words,
                        "differences from the 405dff43 output bits"
                    );
                } else {
                    reference = Some(words);
                }
            }
            samples[side].push(times);
        }
    }
    for (case, name) in ["10000-node strip", "50000-node ladder"].iter().enumerate() {
        for (index, label) in KERNELS.iter().enumerate() {
            let [old, new] = samples.each_ref().map(|runs| {
                let mut times: Vec<_> = runs
                    .iter()
                    .map(|t| t[case * KERNELS.len() + index])
                    .collect();
                times.sort_unstable();
                times[times.len() / 2] as f64 / 1e6
            });
            println!(
                "{name} {label}  {old:.6} ms -> {new:.6} ms  {:.3}×",
                old / new
            );
        }
    }
    Ok(())
}
