//! Build this target in release mode against 405dff43, save the executable,
//! then run the candidate with AMG_PCG_BASELINE pointing to that executable.
//! Use --ignored --nocapture --test-threads=1 for the paired timings.
//! Set AMG_PCG_DUMP to distinct files on the two ordinary runs to compare
//! every solution, residual and disk image byte on the same host.
use std::time::{Duration, Instant};
use zams_solve::{
    fnv1a,
    linear::Backend,
    profiling::{Stage, StageTimings},
    Circuit, CircuitBuilder, Config, CurrentProbe, Method, Result, Simulator, Source, FNV_OFFSET,
    GROUND,
};

const GRIDS: [(usize, usize, usize); 2] = [(100, 100, 1), (80, 50, 10)];
const CONTEXT: &[u8] = b"\0cut\xff\0";

// The RC case stamps C/h as a grounded conductance. The multilayer PDN
// has only periodic taps, alternating metal directions and unequal vias.
fn grid((nx, ny, nz): (usize, usize, usize)) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..nx * ny * nz).map(|_| b.private_node()).collect();
    for (i, &v) in nodes.iter().enumerate() {
        let (x, y, z) = (i % nx, i / nx % ny, i / (nx * ny));
        let (rx, ry) = if z % 2 == 0 { (1., 4.) } else { (4., 1.) };
        if x > 0 {
            b.resistor(v, nodes[i - 1], rx);
        }
        if y > 0 {
            b.resistor(v, nodes[i - nx], ry);
        }
        if z > 0 {
            b.resistor(v, nodes[i - nx * ny], 8. + (i % 3) as f64);
        }
        if x % 8 == 0 && y % 8 == 0 {
            b.resistor(v, GROUND, 1.);
        }
        if nz == 1 {
            b.resistor(v, GROUND, 64.);
        }
        b.current(GROUND, v, Source::Dc(load(i)));
    }
    b.build()
}

fn load(i: usize) -> f64 {
    (1 + i * 31 % 97) as f64 * 1e-6
}

fn solve(c: &Circuit, workers: usize) -> Result<(Vec<u8>, [Duration; 2])> {
    c.set_osdi_workers(workers);
    let seed = c.initial();
    let mut profile = StageTimings::default();
    let x = profile.measure(|| c.dc_op(0., &seed, &Backend::Auto))?;
    assert_eq!(c.sparse_calls(), (0, 0));
    assert!(c.newton_timing().lu_factor_time.is_zero(), "LU fallback");
    let r = c.dc_residual(0., &x)?;
    let norm2 = r.iter().map(|v| v * v).sum::<f64>();
    let scale = (0..x.len()).map(|i| load(i).powi(2)).sum::<f64>();
    assert!((norm2 / scale).sqrt() < 1e-11);
    assert!(r.iter().all(|v| v.abs() < 1e-11));
    let bytes = x.into_iter().chain(r).flat_map(f64::to_le_bytes).collect();
    Ok((
        bytes,
        [
            profile.elapsed(Stage::Factor),
            profile.elapsed(Stage::Solve),
        ],
    ))
}

fn transient(workers: usize, n: usize) -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let mut prev = GROUND;
    let mut probes = Vec::new();
    for i in 0..n {
        let v = b.private_node();
        b.resistor(v, prev, 1.);
        b.capacitor(v, GROUND, 1e-9);
        b.ic(v, if i % 2 == 0 { -0. } else { 1. });
        probes.push(CurrentProbe::new(v, prev, 1.));
        prev = v;
    }
    let config = Config {
        method: Method::Gear2,
        adaptive: false,
        initial_step: 1e-12,
        max_step: 1e-12,
        osdi_workers: workers,
        ..Config::default()
    };
    let mut sim = Simulator::new(b.build()?, config, vec![], false)?;
    sim.current_probes.extend(probes);
    for _ in 0..3 {
        sim.step(1e-9)?;
    }
    Ok(sim)
}

fn save(sim: &Simulator) -> Result<Vec<u8>> {
    let mut bytes = Vec::new();
    sim.save_analog_with_context(&mut bytes, CONTEXT)?;
    Ok(bytes)
}

fn checkpoint(workers: usize, dump: &mut Vec<u8>) -> Result<Vec<u8>> {
    let mut sim = transient(workers, 32)?;
    let cp = sim.checkpoint(CONTEXT)?;
    let bytes = save(&sim)?;
    sim.step(1e-9)?;
    let next = save(&sim)?;
    sim.resume(&cp)?;
    assert_eq!(save(&sim)?, bytes);
    sim.step(1e-9)?;
    assert_eq!(save(&sim)?, next);
    assert_eq!(sim.restart_analog_with_context(&bytes[..])?, CONTEXT);
    assert_eq!(save(&sim)?, bytes);
    sim.step(1e-9)?;
    assert_eq!(save(&sim)?, next);

    for cut in [0, 7, 8, 24, 57, bytes.len() / 2, bytes.len() - 1] {
        assert!(sim.restart_analog(&bytes[..cut]).is_err());
    }
    let mut corrupt = bytes.clone();
    corrupt[65] ^= 1;
    assert!(sim.restart_analog(&corrupt[..]).is_err());
    // Recompute the checksum so impossible array/context counts and a
    // non-finite state reach the decoder.
    let end = bytes.len() - 8;
    for (offset, value) in [
        (57, u64::MAX),
        (65, f64::NAN.to_bits()),
        (end - 8 - CONTEXT.len(), u64::MAX),
    ] {
        corrupt.copy_from_slice(&bytes);
        corrupt[offset..offset + 8].copy_from_slice(&value.to_le_bytes());
        let hash = fnv1a(FNV_OFFSET, &corrupt[..end]);
        corrupt[end..].copy_from_slice(&hash.to_le_bytes());
        assert!(sim.restart_analog(&corrupt[..]).is_err());
    }
    assert!(sim.checkpoint(&vec![0; 100 * 1024]).is_err());
    assert_eq!(save(&sim)?, next);

    // Excess Vec capacity must neither exhaust the portable budget nor
    // let subsequent edits leak into the saved probes.
    sim.current_probes.reserve(4096);
    let compact = sim.checkpoint(CONTEXT)?;
    assert!(compact.size_bytes() < 100 * 1024);
    sim.current_probes.clear();
    sim.resume(&compact)?;
    assert_eq!(save(&sim)?, next);

    // The image binds the worker count. Check it and the derived checksum
    // separately, then compare every other byte across workers.
    let mut state = Vec::new();
    for image in [bytes, next] {
        dump.extend_from_slice(&image);
        let (body, checksum) = image.split_last_chunk::<8>().unwrap();
        assert_eq!(&body[24..32], &(workers as u64).to_le_bytes());
        assert_eq!(*checksum, fnv1a(FNV_OFFSET, body).to_le_bytes());
        state.extend_from_slice(&body[..24]);
        state.extend_from_slice(&body[32..]);
    }
    Ok(state)
}

#[test]
fn worker_bits_residual_and_checkpoint_replay() -> Result<()> {
    let mut dump = Vec::new();
    let mut reference: Option<Vec<u8>> = None;
    for workers in [1, 4, 8] {
        let mut bits = checkpoint(workers, &mut dump)?;
        for shape in GRIDS {
            let (solution, _) = solve(&grid(shape)?, workers)?;
            dump.extend_from_slice(&solution);
            bits.extend(solution);
        }
        if let Some(expected) = &reference {
            assert_eq!(bits.len(), expected.len());
            if let Some(i) = bits.iter().zip(expected).position(|(a, b)| a != b) {
                panic!(
                    "1T vs {workers}T at byte {i}, {} vs {}",
                    expected[i], bits[i]
                );
            }
        } else {
            reference = Some(bits);
        }
    }
    if let Some(path) = std::env::var_os("AMG_PCG_DUMP") {
        std::fs::write(path, dump).unwrap();
    }
    Ok(())
}

#[test]
#[ignore = "paired release benchmark on an idle host"]
fn paired_release_benchmark() -> Result<()> {
    let baseline = std::env::var_os("AMG_PCG_BASELINE").map(|exe| {
        let result = std::process::Command::new(exe)
            .args(["--ignored", "--nocapture", "--test-threads=1"])
            .env_remove("AMG_PCG_BASELINE")
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        String::from_utf8(result.stderr).unwrap()
    });
    let report = |name: &str, mut samples: Vec<Duration>| {
        samples.sort_unstable();
        let ms = samples[samples.len() / 2].as_secs_f64() * 1e3;
        eprintln!("{name} {ms:.6} ms");
        if let Some(log) = &baseline {
            let old: f64 = log
                .lines()
                .find_map(|s| s.strip_prefix(&format!("{name} ")))
                .unwrap()
                .split_whitespace()
                .next()
                .unwrap()
                .parse()
                .unwrap();
            eprintln!("{name} {old:.6} -> {ms:.6} ms ({:.3}x)", old / ms);
        }
    };
    for shape in GRIDS {
        let c = grid(shape)?;
        let reference = solve(&c, 1)?.0;
        let mut samples = [Vec::new(), Vec::new(), Vec::new()];
        for _ in 0..11 {
            let (bits, [setup, solve]) = solve(&c, 1)?;
            assert!(bits == reference);
            for (dst, t) in samples.iter_mut().zip([setup, solve, setup + solve]) {
                dst.push(t);
            }
        }
        for (part, times) in ["setup", "solve", "total"].into_iter().zip(samples) {
            report(&format!("{}-{part}", shape.0 * shape.1 * shape.2), times);
        }
    }
    for n in [8, 512] {
        let mut sim = transient(1, n)?;
        let mut bytes = save(&sim)?;
        let reference = bytes.clone();
        let mut wire = Vec::new();
        let mut portable = Vec::new();
        for _ in 0..11 {
            let start = Instant::now();
            for _ in 0..128 {
                bytes.clear();
                sim.save_analog_with_context(&mut bytes, CONTEXT)?;
                assert_eq!(sim.restart_analog_with_context(&bytes[..])?, CONTEXT);
            }
            wire.push(start.elapsed());
            assert_eq!(bytes, reference);
            let start = Instant::now();
            for _ in 0..1024 {
                let cp = sim.checkpoint(CONTEXT)?;
                sim.resume(&cp)?;
            }
            portable.push(start.elapsed());
            assert_eq!(save(&sim)?, reference);
        }
        report(&format!("wire-{n}x128"), wire);
        report(&format!("portable-{n}x1024"), portable);
    }
    Ok(())
}
