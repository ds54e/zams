//! Cold operating points on multilayer power grids. Include all source
//! current rows in the comparisons and in the terminal residual check.
use std::time::{Duration, Instant};
use zams_solve::{
    linear::Backend, Circuit, CircuitBuilder, Mos1, MosType, Node, Result, Source, GROUND,
};

fn grid(nx: usize, ny: usize, nz: usize, mos: bool) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let vdd = b.node("vdd");
    b.named_voltage("vsupply", vdd, GROUND, Source::Dc(1.), Default::default())?;
    let plane = nx * ny;
    let nodes: Vec<_> = (0..plane * nz).map(|_| b.private_node()).collect();
    for (i, &v) in nodes.iter().enumerate() {
        let (x, y, z) = (i % nx, i / nx % ny, i / plane);
        let (rx, ry) = if z % 2 == 0 { (1., 4.) } else { (4., 1.) };
        if x > 0 {
            b.resistor(v, nodes[i - 1], rx);
        }
        if y > 0 {
            b.resistor(v, nodes[i - nx], ry);
        }
        if z > 0 {
            b.resistor(v, nodes[i - plane], 8. + (i % 3) as f64);
        }
        b.capacitor(v, GROUND, 2e-15);
        if x % 8 == 0 && y % 8 == 0 {
            b.resistor(vdd, v, 1.);
        }
        if i % 7 == 0 {
            b.current(v, GROUND, Source::Dc((1 + i % 13) as f64 * 2e-6));
        }
        if mos && i % 16 == 3 {
            b.mos1(Mos1::new(MosType::Nmos, v, v, GROUND, GROUND));
        }
    }
    b.build()
}

fn cold(c: &Circuit, workers: usize, backend: Backend) -> Result<(Vec<f64>, Duration)> {
    c.set_osdi_workers(workers);
    let seed = c.initial();
    let start = Instant::now();
    let x = c.dc_op(0., &seed, &backend)?;
    let elapsed = start.elapsed();
    let r = c.dc_residual(0., &x)?;
    let peak = r.iter().fold(0_f64, |s, v| s.max(v.abs()));
    eprintln!(
        "{backend:?} {workers}T rows={} cold={elapsed:?} KCL={peak:e} Newton={} LU={:?} factor={:?}",
        x.len(),
        c.dc_stats().iterations,
        c.sparse_calls(),
        c.newton_timing().lu_factor_time
    );
    assert!(r.iter().all(|v| v.abs() < 1e-12), "KCL {peak:e}");
    Ok((x, elapsed))
}

fn same_bits(actual: &[f64], expected: &[f64]) {
    assert_eq!(actual.len(), expected.len());
    for (i, (v, w)) in actual.iter().zip(expected).enumerate() {
        assert_eq!(v.to_bits(), w.to_bits(), "row {i} {v} vs {w}");
    }
}

fn compare_grid(c: &Circuit, x: &[f64], reference: &[f64]) {
    assert_eq!(x.len(), reference.len());
    let branch = c.branch("vsupply").unwrap().0;
    let mut worst = 0_f64;
    for (i, (v, w)) in x.iter().zip(reference).enumerate() {
        if i == branch {
            continue;
        }
        assert!((v - w).abs() < 1e-10, "row {i} {v} vs {w}");
        worst = worst.max((v - w).abs());
    }
    let current = (x[branch] - reference[branch]).abs();
    eprintln!("maximum voltage difference {worst:e} V, supply current difference {current:e} A");
    if c.traits().nl_static {
        assert!(current < 1e-10);
    } else {
        // The source supplies all independent sinks. Sum in integer uA
        // since even tiny per-row LU errors accumulate in the rail current.
        let load = (0..x.len() - 2)
            .step_by(7)
            .map(|i| 2 * (1 + i % 13))
            .sum::<usize>();
        let expected = -(load as f64) * 1e-6;
        eprintln!(
            "supply current {} A, expected {expected} A, LU {} A",
            x[branch], reference[branch]
        );
        assert!((x[branch] - expected).abs() < 1e-12);
    }
}

#[test]
fn cold_mos_grid_matches_sparse_lu_and_worker_bits() -> Result<()> {
    // 1,024 separate nonlinear loads exceed the direct Schur border limit,
    // so the Sparse reference factors the complete MNA Jacobian.
    let build = || grid(512, 8, 4, true);
    let direct = build()?;
    let (reference, _) = cold(&direct, 1, Backend::Sparse)?;
    assert!(direct.sparse_calls().0 > 0);
    let mut first = None;
    for workers in [1, 4, 8, 20, 32, 64, 256] {
        let c = build()?;
        let (x, _) = cold(&c, workers, Backend::Auto)?;
        assert!(c.dc_stats().iterations > 1);
        // Both the old mesh path and full sparse Newton record LU calls.
        assert_eq!(c.sparse_calls(), (0, 0), "{workers}T fell back to LU");
        compare_grid(&c, &x, &reference);
        same_bits(&x, first.get_or_insert_with(|| x.clone()));
    }
    Ok(())
}

fn strip(width: usize) -> (CircuitBuilder, Vec<Node>) {
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..4096).map(|_| b.private_node()).collect();
    for (i, &v) in nodes.iter().enumerate() {
        if i % width != 0 {
            b.resistor(v, nodes[i - 1], 1.);
        }
        if i >= width {
            b.resistor(v, nodes[i - width], 1.);
        }
    }
    (b, nodes)
}

fn check_direct(c: &Circuit) -> Result<Vec<f64>> {
    let (x, _) = cold(c, 1, Backend::Auto)?;
    // Linear DC records factor time even for uncached, single-use LU.
    assert!(!c.newton_timing().lu_factor_time.is_zero());
    let (reference, _) = cold(&c.worker_clone()?, 1, Backend::Sparse)?;
    same_bits(&x, &reference);
    Ok(x)
}

#[test]
fn indefinite_mesh_falls_back_to_sparse_lu() -> Result<()> {
    let (mut b, nodes) = strip(16);
    for &v in nodes.iter().skip(1).step_by(32) {
        b.resistor(v, GROUND, 2.);
    }
    // A negative shunt makes the first diagonal negative. The remaining
    // grounded principal block is SPD, so the complete matrix is invertible.
    let v = nodes[0];
    b.vccs(v, GROUND, v, GROUND, -8.);
    b.current(GROUND, v, Source::Dc(0.01));
    let x = check_direct(&b.build()?)?;
    assert!(x[v.0] < 0.);
    Ok(())
}

#[test]
fn uncertifiable_spd_correction_restarts_from_the_direct_seed() -> Result<()> {
    let (mut b, nodes) = strip(2);
    b.resistor(nodes[0], GROUND, 1.);
    for &v in &nodes {
        b.current(GROUND, v, Source::Dc(1e-6));
    }
    // SPD, but at the far end 1 uA through unit conductances cannot
    // be represented to 1e-18 A by differences of voltages above 2 V.
    let x = check_direct(&b.build()?)?;
    assert!(x[nodes.last().unwrap().0] > 2.);
    Ok(())
}

#[test]
fn floating_mesh_with_zero_rhs_still_reports_no_dc_path() -> Result<()> {
    let (b, _) = strip(16);
    let c = b.build()?;
    let err = c.dc_op(0., &c.initial(), &Backend::Auto).unwrap_err();
    assert!(err.to_string().contains("no DC path to ground"), "{err}");
    Ok(())
}

#[test]
fn threshold_counts_only_free_voltage_rows() -> Result<()> {
    check_direct(&grid(105, 13, 3, false)?)?; // 4,095 plus two source rows.
    let c = grid(128, 8, 4, false)?;
    let (x, _) = cold(&c, 1, Backend::Auto)?;
    assert!(c.newton_timing().lu_factor_time.is_zero());
    let (reference, _) = cold(&c.worker_clone()?, 1, Backend::Sparse)?;
    compare_grid(&c, &x, &reference);
    // A noninitial guess still takes the existing warm-start route.
    let warm = c.dc_op(0., &x, &Backend::Auto)?;
    same_bits(&warm, &reference);
    assert!(!c.newton_timing().lu_factor_time.is_zero());
    Ok(())
}

// Fresh circuits and one worker on each side. Time only dc_op, including
// all setup and internal certification, excluding the independent checks.
fn power_grid_speedup(nx: usize, ny: usize, nz: usize) -> Result<()> {
    let build = || grid(nx, ny, nz, false);
    let c = build()?;
    let (x, amg) = cold(&c, 1, Backend::Auto)?;
    assert!(c.newton_timing().lu_factor_time.is_zero());
    let direct = build()?;
    let (reference, lu) = cold(&direct, 1, Backend::Sparse)?;
    assert!(!direct.newton_timing().lu_factor_time.is_zero());
    compare_grid(&c, &x, &reference);
    let speedup = lu.as_secs_f64() / amg.as_secs_f64();
    eprintln!("{nx}x{ny}x{nz} cold DC 1T speedup {speedup:.2}x");
    let nodes_k = nx * ny * nz / 1000;
    if std::env::var_os("CI").is_none() {
        eprintln!("[TIMING_ENFORCED] cold_{nodes_k}k_power_grid_speedup");
        assert!(speedup > 1.);
    } else {
        eprintln!("[TIMING_CI_REPORT] cold_{nodes_k}k_power_grid_speedup");
    }
    Ok(())
}

#[test]
#[ignore = "release 50k-node grid with large sparse LU factor"]
fn cold_50k_power_grid_speedup() -> Result<()> {
    power_grid_speedup(50, 100, 10)
}

#[test]
#[ignore = "release 100k-node grid with large sparse LU factor and long runtime"]
fn cold_100k_power_grid_speedup() -> Result<()> {
    power_grid_speedup(50, 50, 40)
}
