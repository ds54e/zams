//! Build this same target in release mode at 405dff43 and on the candidate.
//! Save the former executable as $base. Run alternating pairs with
//! `MODAL_BASELINE="$base" flock -x /tmp/zams-bench.lock
//! cargo test --offline --locked --release -p zams-solve
//! --test v0490_analysis_suite -- v0490_modal_condense_turbo:: --ignored --nocapture`.
//! MODAL_DUMP_BITS=1 also emits the regular test's full trace for a local diff.
use std::hint::black_box;
use std::process::Command;
use std::time::{Duration, Instant};
use zams_solve::{linear::Matrix, PassiveSchur, Result};

fn branch(a: &mut Matrix, i: usize, j: usize, value: f64) {
    a.add(i, i, value);
    a.add(j, j, value);
    a.add(i, j, -value);
    a.add(j, i, -value);
}

// Grounded strips with lateral coupling and one contact per strip.
// A full block Krylov basis lets us check arbitrary histories against KCL.
fn mesh(ports: usize, depth: usize) -> (Matrix, Matrix) {
    let n = ports * (depth + 1);
    let mut g = Matrix::new(n);
    let mut c = Matrix::new(n);
    for i in ports..n {
        branch(&mut g, i, i - ports, 1. + (i % 5) as f64 / 8.);
        c.add(i, i, 0.25 + (i % 7) as f64 / 32.);
        if !i.is_multiple_of(ports) {
            branch(&mut g, i, i - 1, 0.25);
            branch(&mut c, i, i - 1, 0.0625);
        }
    }
    (g, c)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-10, "{a:e} vs {b:e}");
}

fn trajectory(seed: usize, workers: usize, retry: bool) -> Result<Vec<u64>> {
    const B: usize = 4;
    const ORDER: usize = 6;
    let (g, c) = mesh(B, ORDER);
    let model = PassiveSchur::modal_rc(&g, &c, B, 0.25, 0.25..=16., ORDER)?;
    assert_eq!(model.mode_count(), B * ORDER);
    let mut full = PassiveSchur::new(g.clone(), c.clone(), B, workers)?;
    let mut x = vec![0.; g.dim()];
    let mut words = Vec::new();
    for (i, k) in [0.25, 1., 1., 16., 0.75, 4., 1., 0.375]
        .into_iter()
        .enumerate()
    {
        let xb = std::array::from_fn::<_, B, _>(|j| ((seed + i * 3 + j) % 11) as f64 / 5. - 1.);
        let rhs: Vec<_> = c.product(&x).iter().map(|q| k * q).collect();
        let (bb, bi) = rhs.split_at(B);
        if retry {
            // Discard a trial with different history at this same coefficient.
            let trial = model.step(k, 1e-6)?;
            let other = vec![0.125; bi.len()];
            trial.reduce_rhs(bb, &other)?;
            trial.expand(&xb, &other)?;
            assert!(model.step(k, 0.).is_err());
        }
        let step = model.step(k, 1e-6)?;
        let br = step.reduce_rhs(bb, bi)?;
        let xi = step.expand(&xb, bi)?;
        x[..B].copy_from_slice(&xb);
        x[B..].copy_from_slice(&xi);
        let port = step.admittance.product(&xb);
        let gx = g.product(&x);
        let cx = c.product(&x);
        for j in 0..x.len() {
            close(
                gx[j] + k * cx[j] - rhs[j],
                if j < B { port[j] - br[j] } else { 0. },
            );
        }
        words.push(step.theta.to_bits());
        let h = full.h_red(k)?;
        for j in 0..B {
            for l in 0..B {
                let v = step.admittance.get(j, l);
                close(v, h.get(j, l));
                words.push(v.to_bits());
            }
        }
        let exact = step.with_exact_history()?;
        for (projected, recovered, reference) in [
            (
                br,
                exact.reduce_rhs(bb, bi)?,
                full.reduce_passive_rhs(k, bb, bi)?,
            ),
            (
                xi,
                exact.expand(&xb, bi)?,
                full.expand_passive_endpoint(k, &xb, bi)?,
            ),
        ] {
            for ((p, e), r) in projected.iter().zip(recovered).zip(reference) {
                close(*p, r);
                close(e, r);
                words.extend([p.to_bits(), e.to_bits()]);
            }
        }
    }
    Ok(words)
}

// The Ritz API is serial. Distribute independent input trajectories and
// also exercise the exact Schur reference with each solver worker budget.
fn traces(workers: usize, retry: bool) -> Result<Vec<u64>> {
    std::thread::scope(|scope| {
        let jobs: Vec<_> = (0..workers)
            .map(|w| {
                scope.spawn(move || -> Result<Vec<u64>> {
                    let mut words = Vec::new();
                    for seed in w * 8 / workers..(w + 1) * 8 / workers {
                        words.extend(trajectory(seed, workers, retry)?);
                    }
                    Ok(words)
                })
            })
            .collect();
        let mut words = Vec::new();
        for job in jobs {
            words.extend(job.join().unwrap()?);
        }
        Ok(words)
    })
}

// Seven identical poles exercise a four-column block and its scalar tail.
// At k0 = 1, M = V = I, X = -I/2, Y = I/4, S0 = 5I/4 and C_inf = 0.
// Evaluate the original scalar operations locally, including the two gains.
fn repeated_poles() -> Result<()> {
    const B: usize = 7;
    let mut g = Matrix::new(2 * B);
    let mut c = Matrix::new(2 * B);
    for j in 0..B {
        g.add(j, j, 1.);
        branch(&mut g, j, B + j, 0.5);
        c.add(B + j, B + j, 0.5);
    }
    let model = PassiveSchur::modal_rc(&g, &c, B, 1., 1. ..=1., 1)?;
    assert_eq!(model.mode_count(), B);
    let xb = [0.1, 0.9, -1.5, 0.25, -0.5, 0.3, -0.2];
    let bi = [0.5, -0.75, 0.8, 0.1, 0.5, -0.3, 0.7];
    for k in [1., 1.1, 2., 2_f64.next_up(), 13.25] {
        let step = model.step(k, 1e-6)?;
        assert_eq!(step.admittance.nnz(), B);
        let br = step.reduce_rhs(&[0.125; B], &bi)?;
        let xi = step.expand(&xb, &bi)?;
        let d = k - 1.;
        let den = 1. + d * 0.5;
        let gain = if d > 1. {
            1. / (d.recip() + 0.5)
        } else {
            d / den
        };
        for j in 0..B {
            let h = 1.25 + (gain * 0.5) * 0.25;
            let b = (0.125 - (-0.5 * bi[j])) + (-gain * bi[j]) * 0.25;
            let x = (bi[j] + (-d * xb[j]) * 0.25) / den + (-xb[j]) * -0.5;
            assert_eq!(step.admittance.get(j, j).to_bits(), h.to_bits());
            assert_eq!(br[j].to_bits(), b.to_bits());
            assert_eq!(xi[j].to_bits(), x.to_bits());
        }
    }
    Ok(())
}

#[test]
fn modal_histories_and_retries_are_bit_exact() -> Result<()> {
    repeated_poles()?;
    let reference = traces(1, false)?;
    for workers in [1, 4, 8] {
        let actual = traces(workers, true)?;
        assert_eq!(reference.len(), actual.len());
        for (i, (&a, b)) in reference.iter().zip(actual).enumerate() {
            assert_eq!(a, b, "{workers} workers at word {i}");
        }
    }
    if std::env::var_os("MODAL_DUMP_BITS").is_some() {
        println!("trace {reference:016x?}");
    }

    let mut g = Matrix::new(2);
    branch(&mut g, 0, 1, 1.);
    let mut c = Matrix::new(2);
    let open = PassiveSchur::modal_rc(&g, &c, 1, 1., 1. ..=16., 1)?;
    assert_eq!(open.mode_count(), 0);
    let step = open.step(16., 0.)?;
    assert_eq!(step.admittance.nnz(), 0);
    assert_eq!(step.expand(&[-0.5], &[0.])?, [-0.5]);
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(step.expand(&[bad], &[0.]).is_err());
        assert!(step.reduce_rhs(&[bad], &[0.]).is_err());
    }

    let high = 2_f64.powi(40);
    c.add(1, 1, high.recip());
    g.add(0, 0, 1.);
    let stiff = PassiveSchur::modal_rc(&g, &c, 1, 1., 1. ..=high, 4)?;
    assert_eq!(stiff.mode_count(), 1);
    for k in [1., 2., high] {
        let step = stiff.step(k, 1e-6)?;
        let inv = 1. / (1. + k / high);
        close(step.admittance.get(0, 0), 2. - inv);
        close(step.reduce_rhs(&[0.], &[0.5])?[0], 0.5 * inv);
        close(step.expand(&[1.], &[0.5])?[0], 1.5 * inv);
    }
    // A weak second pivot relative to the preceding unit pivot must fail closed.
    let mut weak = Matrix::new(3);
    branch(&mut weak, 0, 1, 1.);
    branch(&mut weak, 0, 2, 1e-20);
    assert!(PassiveSchur::modal_rc(&weak, &Matrix::new(3), 1, 1., 1. ..=2., 2).is_err());
    Ok(())
}

const STEPS: usize = 4096;

fn measure() -> Result<([u128; 4], Vec<u64>)> {
    const B: usize = 8;
    const ORDER: usize = 12;
    let (g, c) = mesh(B, ORDER);
    let start = Instant::now();
    let model = PassiveSchur::modal_rc(&g, &c, B, 0.25, 0.25..=16., ORDER)?;
    let build = start.elapsed();
    assert_eq!(model.mode_count(), B * ORDER);
    let mut x = [0.; B * (ORDER + 1)];
    let mut words = Vec::new();
    let mut stamp = Duration::ZERO;
    let mut reduce = Duration::ZERO;
    let mut expand = Duration::ZERO;
    for i in 0..STEPS {
        let k = 0.25 + (i * 193 % STEPS) as f64 * (15.75 / STEPS as f64);
        let xb = std::array::from_fn::<_, B, _>(|j| (i + j) as f64 / STEPS as f64);
        // Backward Euler history from the accepted endpoint. Time only
        // the modal work, excluding the external integrator and trace.
        let mut rhs = c.product(&x);
        for q in &mut rhs {
            *q *= k;
        }
        let (bb, bi) = rhs.split_at(B);
        let start = Instant::now();
        let step = model.step(black_box(k), 1e-6)?;
        stamp += start.elapsed();
        let start = Instant::now();
        let br = step.reduce_rhs(bb, bi)?;
        reduce += start.elapsed();
        let start = Instant::now();
        let xi = step.expand(&xb, bi)?;
        expand += start.elapsed();
        x[..B].copy_from_slice(&xb);
        x[B..].copy_from_slice(&xi);
        black_box((&step.admittance, &br));
        if i % 127 == 0 || i + 1 == STEPS {
            words.push(step.theta.to_bits());
            for j in 0..B {
                words.extend((0..B).map(|l| step.admittance.get(j, l).to_bits()));
            }
            words.extend(br.iter().chain(&xi).map(|v| v.to_bits()));
        }
    }
    Ok(([build, stamp, reduce, expand].map(|d| d.as_nanos()), words))
}

fn sample(binary: &std::path::Path) -> ([u128; 4], String) {
    let output = Command::new(binary)
        .args(["--ignored", "--exact", "paired_release", "--nocapture"])
        .arg("v0490_modal_condense_turbo::paired_release")
        .env_remove("MODAL_BASELINE")
        .env("MODAL_DUMP_BITS", "1")
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = String::from_utf8(output.stdout).unwrap();
    let mut fields = text.split_once("sample_ns ").unwrap().1.split_whitespace();
    let ns = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
    (
        ns,
        text.split_once("trace ")
            .unwrap()
            .1
            .lines()
            .next()
            .unwrap()
            .to_owned(),
    )
}

#[test]
#[ignore = "paired release timings under flock -x /tmp/zams-bench.lock"]
fn paired_release() -> Result<()> {
    let Some(base) = std::env::var_os("MODAL_BASELINE") else {
        let ([b, s, r, e], words) = measure()?;
        println!("sample_ns {b} {s} {r} {e}");
        if std::env::var_os("MODAL_DUMP_BITS").is_some() {
            println!("trace {words:016x?}");
        }
        return Ok(());
    };
    let current = std::env::current_exe().unwrap();
    let mut pairs = Vec::new();
    for i in 0..7 {
        let mut paths = [std::path::Path::new(&base), &current];
        if i % 2 == 1 {
            paths.reverse();
        }
        let [(a, x), (b, y)] = paths.map(sample);
        assert!(x == y, "modal trace mismatch at pair {i}");
        pairs.push(if i % 2 == 0 { (a, b) } else { (b, a) });
    }
    let phases = |[b, s, r, e]: [u128; 4]| [b, s + r + e, s, r, e];
    println!("8 ports, 96 modes, {STEPS} fresh coefficients, median ratio of 7 pairs");
    for (j, label) in ["build", "steps", "stamp", "reduce", "expand"]
        .iter()
        .enumerate()
    {
        let mut times: Vec<_> = pairs
            .iter()
            .map(|&(a, b)| {
                let (before, after) = (phases(a)[j] as f64 / 1e6, phases(b)[j] as f64 / 1e6);
                (before / after, before, after)
            })
            .collect();
        times.sort_by(|x, y| x.0.total_cmp(&y.0));
        let (ratio, before, after) = times[times.len() / 2];
        println!("{label} {before:.6} ms -> {after:.6} ms ({ratio:.3}x)");
    }
    Ok(())
}
