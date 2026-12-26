//! Build this same target on 405dff43 and save the release test executable.
//! Set CONDENSE_BASELINE to that executable when running the candidate with
//! --ignored --nocapture. Each pair compares the complete local output bytes.
use std::{
    f64::consts::TAU,
    hint::black_box,
    io::Write,
    path::Path,
    process::Command,
    time::{Duration, Instant},
};
use zams_solve::{
    linear::{Backend, Matrix},
    passive::touchstone64::parse_touchstone,
    CircuitBuilder, Complex64 as C, Config, Method, PassiveSchur, Result, Simulator, Source,
    GROUND,
};

const HIGH: f64 = 2e9;
const H: f64 = 1. / (1_u64 << 30) as f64;

fn words(out: &mut Vec<u8>, values: impl IntoIterator<Item = f64>) {
    out.extend(values.into_iter().flat_map(f64::to_le_bytes));
}

// Each spur disappears at level one. Its attachment remains on the ring
// until level two. The inductor's KVL and both terminals must stay together.
fn transient(n: usize, workers: usize, condense: bool) -> Result<(Vec<f64>, Duration)> {
    let mut b = CircuitBuilder::new();
    let ring: Vec<_> = (0..n).map(|_| b.private_node()).collect();
    for (i, &v) in ring.iter().enumerate() {
        let spur = b.private_node();
        b.resistor(v, ring[(i + 1) % n], 4.);
        b.resistor(v, spur, 2.);
        b.resistor(spur, GROUND, 8.);
        b.capacitor(spur, GROUND, H);
        if i % 31 == 0 {
            b.current(GROUND, v, Source::Pwl(vec![(0., 0.), (8. * H, 0.02)]));
        }
    }
    let branch = b.inductor(ring[0], ring[3], 4. * H);
    b.diode(ring[0], GROUND, 1e-14, 0.026);
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            method: Method::BackwardEuler,
            initial_step: H,
            max_step: H,
            adaptive: false,
            osdi_workers: workers,
            backend: Backend::Sparse,
            condense,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    let mut trace = Vec::with_capacity(6 * sim.x.len());
    let start = Instant::now();
    for k in 1..=6 {
        let prev = sim.x[branch.0];
        sim.step(k as f64 * H)?;
        assert_eq!(sim.time, k as f64 * H);
        let voltage = sim.voltage(ring[0]) - sim.voltage(ring[3]);
        assert!((voltage - 4. * (sim.x[branch.0] - prev)).abs() < 1e-10);
        trace.extend_from_slice(&sim.x);
    }
    let elapsed = start.elapsed();
    assert!(sim.x[branch.0].abs() > 1e-5);
    if condense {
        let stats = sim.circuit.newton_timing();
        assert!(stats.condensed_rows > n);
        assert_eq!(stats.condense_fallbacks, 0);
    }
    Ok((trace, elapsed))
}

fn ladder(ports: usize, depth: usize) -> (Matrix, Matrix) {
    let n = ports * (depth + 1);
    let (mut g, mut c) = (Matrix::new(n), Matrix::new(n));
    let branch = |g: &mut Matrix, i, j, weight: f64| {
        g.add(i, i, weight);
        g.add(j, j, weight);
        g.add(i, j, -weight);
        g.add(j, i, -weight);
    };
    for i in 0..ports {
        if i > 0 {
            branch(&mut g, i - 1, i, 1. / 256.);
        }
        for k in 1..=depth {
            let j = i + k * ports;
            branch(&mut g, j - ports, j, 1. / 64.);
            c.add(j, j, (8 + j % 7) as f64 * 1e-13);
        }
        g.add(i + depth * ports, i + depth * ports, 1. / 64.);
    }
    (g, c)
}

fn check_rom(ports: usize, depth: usize, workers: usize, out: &mut Vec<u8>) -> Result<()> {
    let (g, c) = ladder(ports, depth);
    let rom = PassiveSchur::export_rc(&g, &c, ports, HIGH, 1e-7, depth, workers)?;
    assert_eq!(rom.order(), ports * depth);
    let grid = [
        -0., 1., 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 3e8, 5e8, 7e8, 1e9, 1.5e9, 1.8e9, HIGH,
    ];
    let text = rom.touchstone(&grid, None, workers)?;
    let parsed = parse_touchstone(&text, Some(ports)).unwrap();
    assert_eq!(parsed.samples().len(), grid.len());
    words(out, [rom.relative_bound()]);
    out.extend(rom.spice("ladder")?.bytes());
    out.extend(text.bytes());
    let one = C::new(1., 0.);
    for (k, point) in rom.sweep(&grid, None, workers)?.iter().enumerate() {
        let single = rom.evaluate(grid[k], Some(50.))?;
        let read = &parsed.samples()[k];
        assert_eq!(point.frequency_hz.to_bits(), grid[k].to_bits());
        assert_eq!(read.freq_hz.to_bits(), grid[k].to_bits());
        assert_eq!(point.sigma_max.to_bits(), single.sigma_max.to_bits());
        assert!(point.sigma_max <= 1. + 1e-12);
        let bits = |z: &C| [z.re.to_bits(), z.im.to_bits()];
        assert!(point.y.iter().map(bits).eq(single.y.iter().map(bits)));
        assert!(point.s.iter().map(bits).eq(single.s.iter().map(bits)));
        assert!(point.s.iter().map(bits).eq(read.s.iter().map(bits)));
        // Backward series/parallel recurrence, independent of the ROM.
        for i in 0..ports {
            let mut y = one * (1. / 64.);
            for d in (1..=depth).rev() {
                let j = i + d * ports;
                y += C::new(0., TAU * grid[k] * c.get(j, j));
                y = y / (one + y * 64.);
            }
            for j in 0..ports {
                let wire = g.get(i, j) - f64::from(i == j) / 64.;
                let expected = y * f64::from(i == j) + one * wire;
                assert!((point.y[i * ports + j] - expected).abs() < 1e-10);
                // (I + Z0 Y) S = I - Z0 Y, including all cross terms.
                let mut residual =
                    point.s[i * ports + j] + expected * 50. - one * f64::from(i == j);
                for l in 0..ports {
                    residual += point.y[i * ports + l] * point.s[l * ports + j] * 50.;
                }
                assert!(residual.abs() < 1e-10);
            }
        }
        words(out, [point.frequency_hz, point.sigma_max]);
        words(
            out,
            point.y.iter().chain(&point.s).flat_map(|z| [z.re, z.im]),
        );
    }
    Ok(())
}

fn regression(workers: usize, direct: &[f64]) -> Result<Vec<u8>> {
    let (trace, _) = transient(643, workers, true)?;
    assert_eq!(trace.len(), direct.len());
    assert!(trace.iter().zip(direct).all(|(a, b)| (a - b).abs() < 1e-10));
    let mut out = Vec::new();
    words(&mut out, trace);
    for (p, d) in [(1, 1), (2, 3), (5, 4)] {
        check_rom(p, d, workers, &mut out)?;
    }
    let export =
        |g: &Matrix, c: &Matrix, p| PassiveSchur::export_rc(g, c, p, HIGH, 1e-7, 2, workers);
    let empty = Matrix::new(0);
    assert!(export(&empty, &empty, 0).is_err());
    let (g, c) = ladder(1, 2);
    assert!(export(&g, &c, 0).is_err());
    let rom = export(&g, &Matrix::new(3), 1)?;
    assert_eq!(rom.order(), 0);
    assert!((rom.evaluate(HIGH, None)?.y[0].re - 1. / 192.).abs() < 1e-10);
    out.extend(rom.touchstone(&[-0., 1., HIGH], None, workers)?.bytes());
    assert!(rom.sweep(&[], None, workers).is_err());
    assert!(rom.sweep(&[0., 0.], None, workers).is_err());
    assert!(rom.sweep(&[0.], None, 0).is_err());
    for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut bad = g.clone();
        bad.add(1, 1, v);
        assert!(export(&bad, &c, 1).is_err());
        assert!(export(&g, &bad, 1).is_err());
        assert!(rom.sweep(&[0., v, HIGH], None, workers).is_err());
        assert!(rom.touchstone(&[0.], Some(v), workers).is_err());
    }
    // A floating resistor pair, a shunt lost to row roundoff and
    // a very weak but resolved reference. Only the last is invertible.
    let weak = 2_f64.powi(-30);
    for shunt in [0., f64::EPSILON, weak] {
        let mut bad = Matrix::new(3);
        bad.add(0, 0, 1.);
        bad.add(1, 1, 1. + shunt);
        bad.add(2, 2, 1.);
        bad.add(1, 2, -1.);
        bad.add(2, 1, -1.);
        let result = export(&bad, &Matrix::new(3), 1);
        if shunt == weak {
            let dc = result?.evaluate(0., None)?;
            assert!((dc.y[0].re - 1.).abs() < 1e-10);
            words(&mut out, [dc.y[0].re, dc.y[0].im, dc.s[0].re, dc.s[0].im]);
        } else {
            assert!(result.is_err());
        }
    }
    Ok(out)
}

fn compare(actual: &[u8], expected: &[u8], workers: usize) {
    assert_eq!(actual.len(), expected.len());
    if let Some(i) = actual.iter().zip(expected).position(|(a, b)| a != b) {
        panic!(
            "{workers}T byte {i} differs, {} vs {}",
            actual[i], expected[i]
        );
    }
}

#[test]
fn second_and_rom_zero_ulp() -> Result<()> {
    let (direct, _) = transient(643, 1, false)?;
    let reference = regression(1, &direct)?;
    for workers in [4, 8] {
        compare(&regression(workers, &direct)?, &reference, workers);
    }
    Ok(())
}

const PHASES: [&str; 3] = ["RLC transient", "RC export + SPICE", "Touchstone"];

fn measure(workers: usize) -> Result<([Duration; 3], Vec<u8>)> {
    let mut bytes = vec![];
    let (trace, rlc) = transient(4099, workers, true)?;
    words(&mut bytes, trace);
    let (g, c) = ladder(4, 8);
    let make = || PassiveSchur::export_rc(&g, &c, 4, HIGH, 1e-6, 8, workers);
    let rom = make()?;
    let spice = rom.spice("ladder")?;
    let start = Instant::now();
    for _ in 0..10 {
        assert_eq!(black_box(make()?.spice("ladder")?), spice);
    }
    let export = start.elapsed();
    bytes.extend(spice.bytes());
    let grid: Vec<_> = (0..=256).map(|k| HIGH * k as f64 / 256.).collect();
    let start = Instant::now();
    let text = rom.touchstone(&grid, Some(75.), workers)?;
    let touchstone = start.elapsed();
    bytes.extend(text.bytes());
    for point in rom.sweep(&grid, Some(75.), workers)? {
        words(&mut bytes, [point.frequency_hz, point.sigma_max]);
        words(
            &mut bytes,
            point.y.iter().chain(&point.s).flat_map(|z| [z.re, z.im]),
        );
    }
    // Also cross-check the portable regression fixture outside the timers.
    bytes.extend(regression(workers, &transient(643, 1, false)?.0)?);
    Ok(([rlc, export, touchstone], bytes))
}

fn sample(binary: &Path, workers: usize, reference: &[u8]) -> [u64; 3] {
    let result = Command::new(binary)
        .args(["--ignored", "--exact", "paired_release", "--nocapture"])
        .env("CONDENSE_SAMPLE", workers.to_string())
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let data = &result.stdout;
    let marker = b"sample-ns ";
    let pos = data
        .windows(marker.len())
        .position(|s| s == marker)
        .unwrap()
        + marker.len();
    let line = data[pos..].split(|&b| b == b'\n').next().unwrap();
    let mut fields = std::str::from_utf8(line).unwrap().split_whitespace();
    let times = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
    let rest = &data[pos + line.len() + 1..];
    let len = fields.next().unwrap().parse::<usize>().unwrap();
    compare(&rest[..len], reference, workers);
    times
}

#[test]
#[ignore = "paired release benchmark"]
fn paired_release() -> Result<()> {
    if let Ok(workers) = std::env::var("CONDENSE_SAMPLE") {
        let (times, bytes) = measure(workers.parse().unwrap())?;
        let [a, b, c] = times.map(|t| t.as_nanos());
        println!("sample-ns {a} {b} {c} {}", bytes.len());
        std::io::stdout().write_all(&bytes).unwrap();
        return Ok(());
    }
    let current = std::env::current_exe().unwrap();
    let baseline = std::env::var_os("CONDENSE_BASELINE");
    let (serial, reference) = measure(1)?;
    for workers in [1, 4, 8] {
        let Some(base) = &baseline else {
            let times = if workers == 1 {
                serial
            } else {
                let (times, bytes) = measure(workers)?;
                compare(&bytes, &reference, workers);
                times
            };
            println!("{workers}T {PHASES:?} {times:?}");
            continue;
        };
        let mut pairs = Vec::new();
        for i in 0..7 {
            let run = |path| sample(path, workers, &reference);
            let base = Path::new(base);
            pairs.push(if i % 2 == 0 {
                (run(base), run(&current))
            } else {
                let after = run(&current);
                (run(base), after)
            });
        }
        for (j, label) in PHASES.iter().enumerate() {
            pairs.sort_by(|(a, b), (x, y)| {
                (a[j] as u128 * y[j] as u128).cmp(&(x[j] as u128 * b[j] as u128))
            });
            let (before, after) = pairs[pairs.len() / 2];
            let (a, b) = (before[j] as f64, after[j] as f64);
            println!(
                "{workers}T {label} {:.6} ms -> {:.6} ms ({:.3}x)",
                a / 1e6,
                b / 1e6,
                a / b
            );
        }
    }
    Ok(())
}
