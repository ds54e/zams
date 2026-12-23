// SPDX-License-Identifier: Apache-2.0
#![forbid(unsafe_code)]

use std::time::Instant;
use zams_solve::linear::{Backend, LinearLu, Matrix, SparseFactor};
use zams_solve::{PassiveSchur, Result};

fn residual(a: &Matrix, x: &[f64], b: &[f64], transpose: bool) -> f64 {
    let mut ax = vec![0.; b.len()];
    for i in 0..b.len() {
        for &(j, v) in a.row(i) {
            if transpose {
                ax[j] += v * x[i];
            } else {
                ax[i] += v * x[j];
            }
        }
    }
    let norm = b.iter().map(|v| v.abs()).fold(0., f64::max);
    ax.iter()
        .zip(b)
        .map(|(v, w)| (v - w).abs())
        .fold(0., f64::max)
        / norm
}

fn bits(x: &[f64]) -> Vec<u64> {
    x.iter().map(|v| v.to_bits()).collect()
}

#[test]
fn asymmetric_borders_and_packed_passive_interiors() -> Result<()> {
    // A scalar, a rook-pivoted pair and a permuted sparse BTF interior.
    let mut a = Matrix::new(10);
    for i in 0..10 {
        a.add(i, i, 2. + i as f64);
        if i >= 2 {
            a.add(i, i % 2, -0.75);
            a.add(1 - i % 2, i, 0.125);
        }
    }
    for (i, j, v) in [
        (0, 1, 1.),
        (3, 4, 12.),
        (4, 3, -1.),
        (5, 6, 9.),
        (6, 5, -2.),
        (7, 6, 0.5),
        (7, 8, 1.),
        (8, 9, 1.),
        (9, 7, 0.5),
    ] {
        a.add(i, j, v);
    }
    let b: Vec<_> = (0..10).map(|i| (i as f64 - 4.) / 7.).collect();
    let mut sparse = SparseFactor::analyze(&a)?;
    sparse.factor(&a)?;
    let mut x = b.clone();
    sparse.solve_transpose(&mut x, &mut [0.; 10]);
    assert!(residual(&a, &x, &b, true) <= 1e-12);
    let mut reference = None;
    for workers in [1, 8, 20] {
        let mut passive = PassiveSchur::new(a.clone(), Matrix::new(10), 2, workers)?;
        let x = passive.solve_transpose(0., &b)?;
        assert!(residual(&a, &x, &b, true) <= 1e-12);
        assert_eq!(bits(&x), bits(&passive.solve_transpose(0., &b)?));
        let backend = Backend::Schur {
            border: vec![1, 0],
            num_workers: workers,
        };
        let mut lu = LinearLu::factor(&a, &backend, workers)?;
        assert!(!lu.metrics().sparse_fallback);
        let y = lu.solve_transpose(&b)?;
        assert!(residual(&a, &y, &b, true) <= 1e-12);
        let pair = (bits(&x), bits(&y));
        assert_eq!(&pair, reference.get_or_insert_with(|| pair.clone()));
    }
    Ok(())
}

// Repeated SRAM strips share two supply rails. The shunts include the
// backward Euler companion G + kC. One-way terms model controlled currents.
fn bank(n: usize, k: f64) -> Matrix {
    let mut a = Matrix::new(n);
    for rail in 0..2 {
        a.add(rail, rail, n as f64 / 256.);
    }
    for i in 2..n {
        let column = (i - 2) % 256;
        a.add(i, i, 3. + k * (1. + (i % 5) as f64 / 16.));
        if column == 0 || column == 255 {
            let rail = column % 2;
            a.add(i, rail, -0.5);
            a.add(rail, i, -0.25);
        }
        if column != 0 {
            a.add(i, i - 1, -1.);
            a.add(i - 1, i, -1.);
        }
        if column >= 8 && column.is_multiple_of(8) {
            a.add(i, i - 8, 0.125);
        }
    }
    a
}

// A single biconnected PDN with eight tracks, no hub or disjoint banks.
// A complete BFS level is needed to cut every mesh path.
fn grid(n: usize, k: f64) -> Matrix {
    let mut a = Matrix::new(n);
    for i in 0..n {
        a.add(i, i, 0.5 + k);
        for stride in [1, 8] {
            if i >= stride && (stride == 8 || !i.is_multiple_of(8)) {
                let j = i - stride;
                a.add(i, i, 1.);
                a.add(j, j, 1.);
                a.add(i, j, -1.);
                a.add(j, i, -1.);
            }
        }
    }
    a
}

fn run(n: usize, workers: usize, backend: &Backend, mesh: bool) -> Result<Vec<u64>> {
    let mut b: Vec<_> = (0..n).map(|i| ((i % 37) as f64 - 17.) / 19.).collect();
    let mut result = Vec::new();
    let mut elapsed = std::time::Duration::ZERO;
    let mut maximum = 0_f64;
    let mut gamma = 0;
    for k in [0., 0.75] {
        let a = if mesh { grid(n, k) } else { bank(n, k) };
        let start = Instant::now();
        let mut lu = LinearLu::factor(&a, backend, workers)?;
        let x = lu.solve(&b)?;
        let y = lu.solve_transpose(&b)?;
        elapsed += start.elapsed();
        gamma = lu.metrics().gamma_dim;
        if *backend == Backend::Auto {
            if mesh {
                assert!((3..=1024).contains(&gamma));
            } else {
                assert_eq!(gamma, 2);
            }
            assert!(!lu.metrics().sparse_fallback);
        }
        assert!(residual(&a, &x, &b, false) <= 1e-12);
        maximum = maximum.max(residual(&a, &y, &b, true));
        assert!(maximum <= 1e-12, "{maximum:e}");
        result.extend(bits(&x));
        result.extend(bits(&y));
        for (r, v) in b.iter_mut().zip(x) {
            *r += 0.75 * v;
        }
    }
    let rss = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    let peak = rss
        .lines()
        .find(|line| line.starts_with("VmHWM"))
        .unwrap_or("RSS unavailable");
    eprintln!("mesh={mesh} n={n} workers={workers} backend={backend:?} gamma={gamma} wall={elapsed:?} residual={maximum:e} {peak}");
    Ok(result)
}

#[test]
fn large_dc_and_companion_stamps_are_bit_identical() -> Result<()> {
    for (n, mesh) in [
        (100_000, false),
        (200_000, false),
        (100_000, true),
        (200_000, true),
    ] {
        let expected = run(n, 1, &Backend::Auto, mesh)?;
        for workers in 2..=20 {
            if (mesh || n > 100_000) && ![8, 16, 20].contains(&workers) {
                continue;
            }
            assert!(expected == run(n, workers, &Backend::Auto, mesh)?);
        }
    }
    Ok(())
}

#[test]
#[ignore = "500k capacity and determinism qualification"]
fn capacity() -> Result<()> {
    for mesh in [false, true] {
        let expected = run(500_000, 1, &Backend::Auto, mesh)?;
        for workers in [8, 16, 20] {
            assert!(expected == run(500_000, workers, &Backend::Auto, mesh)?);
        }
    }
    Ok(())
}

#[test]
#[ignore = "run one process per timing and peak RSS measurement"]
fn benchmark() -> Result<()> {
    let n = std::env::var("BENCH_N").unwrap().parse().unwrap();
    let workers = std::env::var("BENCH_WORKERS").unwrap().parse().unwrap();
    let backend = if std::env::var_os("BENCH_BASELINE").is_some() {
        Backend::Sparse
    } else {
        Backend::Auto
    };
    run(
        n,
        workers,
        &backend,
        std::env::var_os("BENCH_MESH").is_some(),
    )?;
    Ok(())
}

#[test]
fn parallel_passive_transpose_reuses_the_correct_coefficient() -> Result<()> {
    let n = 4098;
    let mut g = Matrix::new(n);
    let mut c = Matrix::new(n);
    let b: Vec<_> = (0..n).map(|i| (i % 7) as f64 - 3.).collect();
    for i in 0..n {
        g.add(i, i, if i < 2 { 2048. } else { 1.5 });
        c.add(i, i, 0.5);
        if i >= 2 {
            g.add(i, i % 2, -0.25);
            c.add(1 - i % 2, i, 0.125);
        }
    }
    let mut serial = PassiveSchur::new(g.clone(), c.clone(), 2, 1)?;
    let mut parallel = PassiveSchur::new(g.clone(), c.clone(), 2, 8)?;
    for k in [0.25, 0., 1., 0.25] {
        let mut a = g.clone();
        for i in 0..n {
            for &(j, v) in c.row(i) {
                a.add(i, j, k * v);
            }
        }
        let x = serial.solve_transpose(k, &b)?;
        assert!(residual(&a, &x, &b, true) <= 1e-12);
        assert_eq!(bits(&x), bits(&parallel.solve_transpose(k, &b)?));
    }
    assert_eq!(parallel.stats().cache_hits, 1);
    Ok(())
}

#[test]
fn partitioned_transient_keeps_both_step_factors() -> Result<()> {
    use zams_solve::{CircuitBuilder, Config, Method, Simulator, Source, GROUND};
    let mut builder = CircuitBuilder::new();
    let rail = builder.private_node();
    builder.current(GROUND, rail, Source::Dc(1e-3));
    let mut prev = rail;
    for i in 1..100_000 {
        let node = builder.private_node();
        builder.resistor(node, if i % 128 == 1 { rail } else { prev }, 100.);
        builder.resistor(node, GROUND, 1e3);
        builder.capacitor(node, GROUND, 1e-12);
        prev = node;
    }
    let h = 2_f64.powi(-42);
    let cfg = Config {
        backend: Backend::Auto,
        method: Method::BackwardEuler,
        osdi_workers: 8,
        adaptive: true,
        initial_step: h,
        max_step: h,
        ..Config::default()
    };
    let mut sim = Simulator::new(builder.build()?, cfg, vec![], false)?;
    for step in 1..=3 {
        assert_eq!(sim.step(3. * h)?.0.end, step as f64 * h);
        assert_eq!(sim.stats.last_linear.gamma_dim, 1);
        assert_eq!(sim.circuit.linear_lu_hits(), 2 * (step - 1));
    }
    // A clipped step changes both G+kC stamps and retires the old factors.
    assert_eq!(sim.step(3.25 * h)?.0.end, 3.25 * h);
    assert_eq!(sim.stats.rejected, 0);
    assert_eq!(sim.circuit.linear_lu_hits(), 4);
    Ok(())
}

#[test]
fn ideal_supply_current_stays_on_the_active_border() -> Result<()> {
    let n = 100_000;
    let mut a = Matrix::new(n);
    a.add(0, 0, 100.);
    a.add(0, 1, 1.);
    a.add(1, 0, 1.);
    a.add(1, 1, 1.);
    a.add(1, 1, -1.); // MNA branch with a declared zero slot
    for i in 2..n {
        a.add(i, i, 2.);
        if (i - 2).is_multiple_of(256) {
            a.add(i, 0, -0.5);
            a.add(0, i, -0.125);
        } else {
            a.add(i, i - 1, -0.25);
            a.add(i - 1, i, -0.5);
        }
    }
    let b: Vec<_> = (0..n).map(|i| (i % 9) as f64 - 4.).collect();
    let mut reference = None;
    for workers in [1, 8] {
        let mut lu = LinearLu::factor(&a, &Backend::Auto, workers)?;
        assert_eq!(lu.metrics().gamma_dim, 2);
        let x = lu.solve_transpose(&b)?;
        assert!(residual(&a, &x, &b, true) <= 1e-12);
        assert!(bits(&x) == *reference.get_or_insert_with(|| bits(&x)));
    }
    Ok(())
}

#[test]
fn weak_reference_rejects_floating_chain_in_both_directions() -> Result<()> {
    let mut a = Matrix::new(5);
    let g = [1536.0, 384.0, 0.75, 0.01171875];
    for (i, g) in g.into_iter().enumerate() {
        a.add(i, i, g);
        a.add(i + 1, i + 1, g);
        a.add(i, i + 1, -g);
        a.add(i + 1, i, -g);
    }
    let b = [0.0, 1.0, 0.0, -1.0, 0.0];
    let mut lu = LinearLu::factor(&a, &Backend::Auto, 1)?;
    for err in [
        lu.solve(&b).expect_err("solve accepted a floating chain"),
        lu.solve_transpose(&b)
            .expect_err("solve_transpose accepted a floating chain"),
    ] {
        assert!(err.to_string().contains("singular matrix"), "{err}");
    }
    Ok(())
}

#[test]
fn consistent_rhs_does_not_hide_floating_chain() {
    for n in [5, 40, 100_000] {
        let mut a = Matrix::new(n);
        for i in 1..n {
            let g = 0.1 + (i % 7) as f64 * 0.013;
            a.add(i, i, g);
            a.add(i - 1, i - 1, g);
            a.add(i, i - 1, -g);
            a.add(i - 1, i, -g);
        }
        let mut b = vec![0.; n];
        b[1] = 1.;
        b[3] = -1.;
        for backend in [Backend::Auto, Backend::Sparse] {
            for transpose in [true, false] {
                let err = LinearLu::factor(&a, &backend, 1)
                    .and_then(|mut lu| {
                        if transpose {
                            lu.solve_transpose(&b)
                        } else {
                            lu.solve(&b)
                        }
                    })
                    .unwrap_err();
                assert!(
                    err.to_string().contains("singular matrix"),
                    "{n} {backend:?} {transpose} {err}"
                );
            }
        }
    }
}

#[test]
#[ignore = "large multi-layer storage regression"]
fn mesh_storage() -> Result<()> {
    for (nx, ny, nz) in [(500, 500, 1), (200, 200, 3), (100, 100, 10)] {
        let n = nx * ny * nz;
        let mut a = Matrix::new(n);
        for i in 0..n {
            a.add(i, i, 0.01);
            for (stride, length) in [(1, nx), (nx, ny), (nx * ny, nz)] {
                if (i / stride) % length + 1 < length {
                    let j = i + stride;
                    a.add(i, i, 1.);
                    a.add(j, j, 1.);
                    a.add(i, j, -1.);
                    a.add(j, i, -1.);
                }
            }
        }
        let b: Vec<_> = (0..n).map(|i| (i % 7) as f64 - 3.).collect();
        for backend in [Backend::Auto, Backend::Sparse] {
            let start = Instant::now();
            let (x, m) = zams_solve::linear::solve(&a, &b, &backend)?;
            println!(
                "{nx}x{ny}x{nz} {backend:?} {:?} nnz={} gamma={}",
                start.elapsed(),
                m.factor_nnz,
                m.gamma_dim
            );
            assert!(residual(&a, &x, &b, false) < 1e-12);
        }
    }
    Ok(())
}

fn transient_builder(n: usize, load: &str) -> zams_solve::CircuitBuilder {
    use zams_solve::{CircuitBuilder, Mos1, MosType, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let rail = b.private_node();
    b.current(GROUND, rail, Source::Pwl(vec![(0., 1.), (1e-9, 1.5)]));
    b.resistor(rail, GROUND, 1.);
    let mut prev = rail;
    for i in 1..n {
        let x = b.private_node();
        b.resistor(x, if i % 128 == 1 { rail } else { prev }, 100.);
        b.resistor(x, GROUND, 1e4);
        b.capacitor(x, GROUND, 1e-14);
        if i % 16 == 0 {
            match load {
                "linear" => (),
                "diode" => {
                    b.diode(x, GROUND, 1e-14, 0.02585);
                }
                "mos" => {
                    b.mos1(Mos1::new(MosType::Nmos, x, prev, GROUND, GROUND));
                }
                _ => panic!("unknown load"),
            }
        }
        prev = x;
    }
    b
}

#[test]
fn nonlinear_transient_refactors_the_dc_partition() -> Result<()> {
    use zams_solve::{Config, Method, Simulator};
    let cfg = Config {
        method: Method::BackwardEuler,
        osdi_workers: 8,
        adaptive: false,
        initial_step: 1e-12,
        max_step: 1e-12,
        ..Config::default()
    };
    let mut sim = Simulator::new(
        transient_builder(100_000, "diode").build()?,
        cfg,
        vec![],
        true,
    )?;
    let (fresh, updates) = sim.circuit.sparse_calls();
    for _ in 0..3 {
        sim.step(1e-9)?;
        assert_eq!(sim.stats.last_linear.gamma_dim, 1);
        assert!(!sim.stats.last_linear.sparse_fallback);
    }
    let (after, refactors) = sim.circuit.sparse_calls();
    assert_eq!(fresh, 1);
    assert_eq!(after, fresh);
    assert!(refactors >= updates + 3);
    Ok(())
}

#[test]
#[ignore = "200k transient timing or bitwise comparison"]
fn transient_strips() -> Result<()> {
    use zams_solve::{Config, Method, Simulator};
    let load = std::env::var("BENCH_LOAD").unwrap_or_else(|_| "diode".into());
    let workers = std::env::var("BENCH_WORKERS")
        .ok()
        .map(|s| s.parse::<usize>().unwrap());
    let baseline = std::env::var_os("BENCH_BASELINE").is_some();
    let mut reference = Vec::new();
    for w in workers.map_or(1..=20, |w| w..=w) {
        let b = transient_builder(200_000, &load);
        let cfg = Config {
            backend: if baseline {
                Backend::Sparse
            } else {
                Backend::Auto
            },
            method: Method::BackwardEuler,
            osdi_workers: w,
            adaptive: false,
            initial_step: 1e-12,
            max_step: 1e-12,
            ..Config::default()
        };
        let t = Instant::now();
        let mut s = Simulator::new(b.build()?, cfg, vec![], true)?;
        let dc = t.elapsed();
        let t = Instant::now();
        for step in 0..20 {
            s.step(1e-9)?;
            if workers.is_none() {
                if w == 1 {
                    reference.push(bits(&s.x));
                } else {
                    assert!(reference[step] == bits(&s.x), "{w}T step {step}");
                }
            }
        }
        let elapsed = t.elapsed();
        let timing = s.circuit.newton_timing();
        let status = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
        let rss = status
            .lines()
            .find(|line| line.starts_with("VmHWM"))
            .unwrap_or("");
        println!("{load} w={w} baseline={baseline} dc={dc:?} steps={elapsed:?} gamma={} hash={:016x} hits={} calls={:?} factor={:?} refactor={:?} solve={:?} {rss}",s.stats.last_linear.gamma_dim,s.trajectory_hash,s.circuit.linear_lu_hits(),s.circuit.sparse_calls(),timing.lu_factor_time,timing.lu_refactor_time,timing.lu_solve_time);
        assert_eq!(s.stats.accepted, 20);
        assert_eq!(s.stats.last_linear.gamma_dim, usize::from(!baseline));
    }
    Ok(())
}
