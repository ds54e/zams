//! Cold DC on a multilayer supply grid with distributed two-stage CMOS loads.
use std::time::{Duration, Instant};
use zams_solve::{linear::Backend, Circuit, CircuitBuilder, Node, Result, Source, GROUND};

#[derive(Clone, Copy)]
enum Load {
    Resistive,
    Capacitive,
    RemoteGate,
}

fn grid(nx: usize, ny: usize, nz: usize, cells: usize, load: Load) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    b.set_native_bsim4(true);
    let vdd = b.node("vdd");
    let input = b.node("in");
    b.named_voltage("vdd", vdd, GROUND, Source::Dc(1.2), Default::default())?;
    b.named_voltage("vin", GROUND, input, Source::Dc(-1.2), Default::default())?;
    let plane = nx * ny;
    let nodes: Vec<_> = (0..plane * nz).map(|_| b.private_node()).collect();
    for (i, &v) in nodes.iter().enumerate() {
        let (x, y, z) = (i % nx, i / nx % ny, i / plane);
        let (rx, ry) = if z % 2 == 0 { (1.3, 3.2) } else { (3.2, 1.3) };
        for (coord, stride, r) in [(x, 1, rx), (y, nx, ry), (z, plane, 4.7)] {
            if coord > 0 {
                b.resistor(v, nodes[i - stride], r);
            }
        }
        b.capacitor(v, GROUND, 2e-15);
        if x > 0 && y > 0 {
            b.capacitor(v, nodes[i - nx - 1], 0.3e-15);
        }
        if x % 8 == 0 && y % 8 == 0 {
            b.resistor(vdd, v, 2.);
        }
        if i % 11 == 0 {
            b.current(v, GROUND, Source::Dc((1 + i % 7) as f64 * 1e-6));
        }
    }

    // Both stages draw power from the *local* mesh voltage. The free gate
    // and the drain/source access nodes give a nonsymmetric MNA tangent.
    for i in 0..cells {
        let index = (2 * i + 1) * nodes.len() / (2 * cells);
        let tap = nodes[index];
        let mut gate = match load {
            Load::RemoteGate => nodes[(index + 1) % nodes.len()],
            _ if i % 2 == 0 => input,
            _ => GROUND,
        };
        for stage in 0..2 {
            let out = if i == 0 && stage == 1 {
                b.node("out")
            } else {
                b.private_node()
            };
            for (model, vt, source) in [("nmos", 0.45, GROUND), ("pmos", -0.45, tap)] {
                b.add_osdi_instance(
                    model,
                    &[
                        ("level".into(), 54.),
                        ("vth0".into(), vt),
                        ("k1".into(), 0.53),
                        ("k2".into(), -0.0186),
                        ("rsh".into(), 2.),
                    ],
                    &[],
                    &[
                        ("w".into(), 1.1e-6),
                        ("l".into(), 160e-9),
                        ("nrd".into(), 1.),
                        ("nrs".into(), 1.),
                    ],
                    &[out, gate, source, source],
                    27.,
                )?;
            }
            if !matches!(load, Load::Capacitive) {
                b.resistor(out, GROUND, 12e3);
            }
            b.capacitor(out, gate, 4e-15);
            gate = out;
        }
    }
    let c = b.build()?;
    assert!(!c.traits().osdi && c.traits().nl_static);
    assert_eq!(c.initial().len(), nodes.len() + 10 * cells + 4);
    Ok(c)
}

fn cold(c: &Circuit, workers: usize, backend: Backend) -> Result<(Vec<f64>, Duration)> {
    c.set_osdi_workers(workers);
    let start = Instant::now();
    let x = c.dc(0., &backend)?;
    let time = start.elapsed();
    let r = c.dc_residual(0., &x)?;
    let peak = r.iter().fold(0_f64, |m, v| m.max(v.abs()));
    eprintln!(
        "{backend:?} {workers}T rows={} cold={time:?} KCL={peak:e} Newton={} LU={:?}",
        x.len(),
        c.dc_stats().iterations,
        c.sparse_calls()
    );
    assert!(r.iter().all(|v| v.abs() < 1e-12), "KCL {peak:e}");
    assert!(x[c.branch("vdd").unwrap().0] < -1e-4);
    assert!(x[c.node("out").unwrap().0] > 0.8);
    if backend == Backend::Sparse {
        assert!(c.sparse_calls().0 > 0, "missing direct LU reference");
    }
    Ok((x, time))
}

fn accelerated(c: &Circuit, workers: usize) -> Result<(Vec<f64>, Duration)> {
    let result = cold(c, workers, Backend::Auto)?;
    assert_eq!(c.sparse_calls(), (0, 0), "{workers}T fell back to LU");
    assert!(c.dc_stats().iterations > 1);
    Ok(result)
}

fn compare(c: &Circuit, x: &[f64], reference: &[f64]) {
    let currents = [c.branch("vdd").unwrap(), c.branch("vin").unwrap()];
    assert_eq!(x.len(), reference.len());
    let mut dv = 0_f64;
    for (i, (a, b)) in x.iter().zip(reference).enumerate() {
        let error = (a - b).abs();
        if currents.contains(&Node(i)) {
            assert!(error < 1e-10, "source {i}: {a} vs {b}");
        } else {
            assert!(error < 1e-9, "voltage {i}: {a} vs {b}");
            dv = dv.max(error);
        }
    }
    eprintln!("max |ΔV| = {dv:e} V");
}

fn same_bits(actual: &[f64], expected: &[f64]) {
    assert_eq!(actual.len(), expected.len());
    for (i, (a, b)) in actual.iter().zip(expected).enumerate() {
        assert_eq!(a.to_bits(), b.to_bits(), "row {i}: {a} vs {b}");
    }
}

#[test]
fn native_bsim4_grid_matches_lu_and_worker_bits() -> Result<()> {
    let build = || grid(32, 24, 6, 16, Load::Resistive);
    let (reference, _) = cold(&build()?, 1, Backend::Sparse)?;
    let c = build()?;
    let (one, _) = accelerated(&c, 1)?;
    compare(&c, &one, &reference);
    for workers in [4, 8, 32] {
        let (x, _) = accelerated(&build()?, workers)?;
        same_bits(&x, &one);
    }
    Ok(())
}

#[test]
fn cutoff_outputs_release_the_temporary_shunts() -> Result<()> {
    // At zero supply the local inverter outputs have no resistive load.
    // The longer strip may need the direct Schur fallback. In both
    // layouts check the unshifted physical equations at the endpoint.
    for (nx, ny, nz) in [(32, 16, 8), (128, 8, 4)] {
        let build = || grid(nx, ny, nz, 8, Load::Capacitive);
        let c = build()?;
        let (x, _) = cold(&c, 1, Backend::Auto)?;
        if nx == 32 {
            assert_eq!(c.sparse_calls(), (0, 0));
        }
        let (reference, _) = cold(&build()?, 1, Backend::Sparse)?;
        compare(&c, &x, &reference);
    }
    Ok(())
}

#[test]
fn small_and_nonsymmetric_grids_retain_direct_bits() -> Result<()> {
    // In the larger case the gate and supply see distinct taps. The
    // resulting grid coupling is directional and the >512-row device
    // boundary also excludes the direct passive-interior Schur path.
    for build in [
        || grid(16, 8, 3, 4, Load::Resistive),
        || grid(128, 8, 4, 48, Load::RemoteGate),
    ] {
        let c = build()?;
        let (x, _) = cold(&c, 1, Backend::Auto)?;
        assert!(c.sparse_calls().0 > 0);
        let (reference, _) = cold(&build()?, 1, Backend::Sparse)?;
        same_bits(&x, &reference);
    }
    Ok(())
}

#[test]
#[ignore = "paired release benchmark with a large 3D sparse LU factor"]
fn native_bsim4_35k_cold_dc_speedup() -> Result<()> {
    // Time only dc on fresh circuits, including setup and certification.
    let build = || grid(44, 50, 16, 40, Load::Resistive);
    let c = build()?;
    let (x, amg) = accelerated(&c, 1)?;
    let (reference, lu) = cold(&build()?, 1, Backend::Sparse)?;
    compare(&c, &x, &reference);
    let speedup = lu.as_secs_f64() / amg.as_secs_f64();
    eprintln!("35.6k native BSIM4 cold DC 1T LU={lu:?} Auto={amg:?} speedup={speedup:.2}x");
    Ok(())
}

#[test]
#[ignore = "release 100k-node active grid and worker determinism"]
fn native_bsim4_100k_cold_dc() -> Result<()> {
    let build = || grid(50, 50, 40, 120, Load::Resistive);
    let (one, _) = accelerated(&build()?, 1)?;
    for workers in [4, 8] {
        let (x, _) = accelerated(&build()?, workers)?;
        same_bits(&x, &one);
    }
    Ok(())
}
