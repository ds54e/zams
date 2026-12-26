//! Build this test with --release --no-run on 405dff43 and save the executable.
//! Set RLGC_BASELINE to that executable and run the same module on the candidate.
//! flock -x /tmp/zams-bench.lock cargo test --offline --locked --release -p zams-solve \
//!     --test v0490_analysis_suite -- v0490_passive_rlgc_turbo:: --ignored --nocapture

use std::{f64::consts::TAU, path::Path, process::Command, time::Instant};
use zams_solve::{
    linear::Backend,
    passive::{PassiveModel, RlgcLine, RlgcModel},
    CircuitBuilder, Complex64 as C, Result, GROUND,
};

const Z0: f64 = 50.;

fn line(m: usize) -> RlgcLine {
    // At four conductors the common eigenvectors are the Walsh signs. At
    // three, taking the principal submatrices breaks simultaneous diagonality.
    let matrix = |d: f64, x: f64, y: f64| {
        (0..m * m)
            .map(|k| [d, x, y, x / 3.][(k / m) ^ (k % m)])
            .collect()
    };
    RlgcLine {
        length: 0.4,
        r: matrix(12., 2., 1.),
        l: matrix(250e-9, 40e-9, 15e-9),
        g: matrix(0.003, -0.0002, -0.0001),
        c: matrix(105e-12, -12e-12, -4e-12),
        rs: Some(matrix(2e-5, 1e-6, 8e-7)),
        gd: Some(matrix(2e-14, -1e-15, -3e-16)),
    }
}

fn sign(mode: usize, i: usize) -> f64 {
    if (mode & i).count_ones().is_multiple_of(2) {
        1.
    } else {
        -1.
    }
}

// Independent modal solution from gamma and characteristic admittance.
// Integrate the dielectric correction using the two corner angles directly.
fn reference(line: &RlgcLine, m: usize, f: f64) -> Vec<C> {
    let mut s = vec![C::default(); 4 * m * m];
    for mode in 0..m {
        let eigen = |a: &[f64]| (0..m).map(|i| sign(mode, i) * a[i]).sum::<f64>();
        let skin = eigen(line.rs.as_ref().unwrap()) * f.sqrt();
        let dc = eigen(line.gd.as_ref().unwrap()) / std::f64::consts::PI.powi(2);
        let w = TAU * f;
        let z = C::new(eigen(&line.r) + skin, w * eigen(&line.l) + skin);
        let y = C::new(
            eigen(&line.g) + w * dc * ((f / 1e3).atan() - (f / 1e12).atan()),
            w * (eigen(&line.c) + dc * (f.hypot(1e12) / f.hypot(1e3)).ln()),
        );
        let p = z * y;
        let a = ((p.abs() + p.re.abs()) * 0.5).sqrt();
        let b = p.im / (2. * a);
        let gamma = if p.re >= 0. {
            C::new(a, b)
        } else {
            C::new(b, a)
        };
        let yc = gamma / z;
        let one = C::new(1., 0.);
        let rho = (one - yc * Z0) / (one + yc * Z0);
        let (sin, cos) = (-gamma.im * line.length).sin_cos();
        let e = C::new(cos, sin) * (-gamma.re * line.length).exp();
        let den = one - rho * rho * e * e;
        let r = rho * (one - e * e) / den;
        let t = e * (one - rho * rho) / den;
        for (k, value) in s.iter_mut().enumerate() {
            let (i, j) = (k / (2 * m), k % (2 * m));
            let wave = if i / m == j / m { r } else { t };
            *value += wave * (sign(mode, i ^ j) / m as f64);
        }
    }
    s
}

fn bits(z: C) -> [u64; 2] {
    [z.re.to_bits(), z.im.to_bits()]
}

fn sweep(workers: usize, hz: &[f64]) -> Result<Vec<u64>> {
    let cable = line(4);
    let model = PassiveModel::from_rlgc_frequency(&cable, Z0, None)?;
    let mut builder = CircuitBuilder::new();
    let ports: Vec<_> = (0..8)
        .map(|_| (builder.private_node(), GROUND, Z0))
        .collect();
    builder.passive_nport(&ports, model.into())?;
    for (p, n, z) in ports {
        builder.rf_port(p, n, z, 0.)?;
    }
    let points = builder
        .build()?
        .port_sweep_with_workers(hz, workers, &Backend::Auto)?;
    assert_eq!(points.len(), hz.len());
    let mut words = Vec::new();
    for (point, &f) in points.iter().zip(hz) {
        assert_eq!(point.frequency_hz, f);
        for (&actual, expected) in point.s.iter().flatten().zip(reference(&cable, 4, f)) {
            assert!((actual - expected).abs() < 1e-10, "{workers}T at {f} Hz");
        }
        for matrix in [
            Some(&point.s),
            point.y.as_ref(),
            point.z.as_ref(),
            Some(&point.c_b),
            point.c_y.as_ref(),
        ] {
            words.push(u64::from(matrix.is_some()));
            if let Some(matrix) = matrix {
                words.extend(matrix.iter().flatten().copied().flat_map(bits));
            }
        }
    }
    Ok(words)
}

// Only time solver calls. The benchmark warms each case before taking the
// median of three sweeps. The regression test needs just one evaluation.
fn measure<T>(times: &mut Vec<u128>, solve: impl Fn() -> Result<T>) -> Result<T> {
    let result = solve()?;
    if std::env::var_os("RLGC_SAMPLE").is_some() {
        let mut samples = [0; 3];
        for ns in &mut samples {
            let start = Instant::now();
            let value = solve()?;
            *ns = start.elapsed().as_nanos();
            std::hint::black_box(value);
        }
        samples.sort_unstable();
        times.push(samples[1]);
    }
    Ok(result)
}

// Keep every output word for same-machine comparisons across builds.
fn run() -> Result<(Vec<u64>, Vec<u128>)> {
    let hz: Vec<_> = (0..=256).map(|k| f64::from(k) * 50e6).collect();
    let mut times = Vec::new();
    let mut words = Vec::new();
    for m in 1..=4 {
        let cable = line(m);
        let model = PassiveModel::from_rlgc_frequency(&cable, Z0, None)?;
        let direct = measure(&mut times, || {
            hz.iter()
                .map(|&f| cable.scattering(f, Z0))
                .collect::<Result<Vec<_>>>()
        })?;
        let compiled = measure(&mut times, || {
            hz.iter()
                .map(|&f| model.frequency_scattering(f))
                .collect::<Result<Vec<_>>>()
        })?;
        for ((a, b), &f) in direct.into_iter().zip(compiled).zip(&hz) {
            assert_eq!(a.len(), 4 * m * m);
            assert!(a.iter().copied().map(bits).eq(b.into_iter().map(bits)));
            if m != 3 {
                for (&actual, expected) in a.iter().zip(reference(&cable, m, f)) {
                    assert!(
                        (actual - expected).abs() < 1e-10,
                        "{m} conductors at {f} Hz"
                    );
                }
            }
            words.extend(a.into_iter().flat_map(bits));
        }
    }
    let grid: Vec<_> = (0..=200)
        .map(|i| (f64::from(i) / 200.).powi(2) * 300e6)
        .collect();
    let pair = line(2);
    let RlgcModel::Modal(modal) =
        measure(&mut times, || PassiveModel::from_rlgc(&pair, Z0, &grid, 10))?
    else {
        panic!("expected a modal line")
    };
    assert_eq!(modal.modes().len(), 2);
    for (turns, mode) in modal.modes() {
        let RlgcModel::Fitted { model, .. } = mode else {
            panic!("expected a rational fit")
        };
        assert!(model.pole_count() > 0);
        assert_eq!(model.passivity_scale(), 1.);
        words.push(model.pole_count() as u64);
        words.extend(turns.iter().chain(model.delays()).map(|x| x.to_bits()));
        for f in grid
            .iter()
            .copied()
            .chain(grid.windows(2).map(|p| p[0] + (p[1] - p[0]) * 0.5))
        {
            let fitted = model.scattering(f);
            // The rational approximation has a separate, documented fit
            // tolerance. The distributed solution above is checked to 1e-10.
            for (&a, b) in fitted.iter().zip(model.frequency_scattering(f)?) {
                assert!((a - b).abs() <= 2e-3);
            }
            words.extend(fitted.into_iter().flat_map(bits));
        }
    }
    let serial = sweep(1, &hz[1..])?;
    for workers in [4, 8] {
        let parallel = sweep(workers, &hz[1..])?;
        assert_eq!(serial.len(), parallel.len());
        for (i, (&a, b)) in serial.iter().zip(parallel).enumerate() {
            assert_eq!(a, b, "1T vs {workers}T at word {i}");
        }
    }
    words.extend(serial);
    Ok((words, times))
}

#[test]
fn coupled_sweeps_and_modal_fit() -> Result<()> {
    run()?;
    Ok(())
}

#[test]
fn invalid_coefficients_and_dc_limits() -> Result<()> {
    let reject = |cable: RlgcLine| {
        assert!(cable.scattering(0., Z0).is_err());
        assert!(PassiveModel::from_rlgc_frequency(&cable, Z0, None).is_err());
        assert!(PassiveModel::from_rlgc(&cable, Z0, &[0., 1e6], 10).is_err());
        assert!(cable.transient_model(None).is_err());
    };
    for bad in [0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        reject(RlgcLine {
            length: bad,
            ..line(2)
        });
        // A zero R or G diagonal is invalid here because its row has
        // nonzero mutual loss. Entirely lossless rows are valid below.
        for index in 0..4 {
            let mut cable = line(2);
            let matrix = [&mut cable.r, &mut cable.l, &mut cable.g, &mut cable.c];
            matrix[index][3] = bad;
            reject(cable);
        }
    }
    let mut cable = RlgcLine::single(1., 0., 250e-9, 0., 100e-12);
    for f in [0., 1., 25e6, 100e6, 1e9] {
        let s = cable.scattering(f, Z0)?;
        let (sin, cos) = (-TAU * f * 5e-9).sin_cos();
        assert!(s[0].abs() < 1e-10 && (s[1] - C::new(cos, sin)).abs() < 1e-10);
    }
    cable.r[0] = 50.;
    let dc = cable.scattering(0., Z0)?;
    assert!((dc[0] - C::new(1. / 3., 0.)).abs() < 1e-14);
    assert!((dc[1] - C::new(2. / 3., 0.)).abs() < 1e-14);
    // The GD conversion overflows, but dielectric current is zero at DC.
    cable.gd = Some(vec![f64::MAX]);
    let model = PassiveModel::from_rlgc_frequency(&cable, Z0, None)?;
    assert!(dc
        .into_iter()
        .map(bits)
        .eq(model.frequency_scattering(-0.)?.into_iter().map(bits)));
    for bad in [1., f64::NAN, f64::INFINITY] {
        assert!(model.frequency_scattering(bad).is_err());
    }
    Ok(())
}

#[test]
fn lossless_and_mixed_dc_blocks() -> Result<()> {
    let mut cable = line(4);
    cable.length = 1.;
    cable.r.fill(0.);
    cable.g.fill(0.);
    cable.rs = None;
    cable.gd = None;
    for f in [0., 1e6, 1e9, 15e9] {
        let s = cable.scattering(f, Z0)?;
        for i in 0..8 {
            for j in 0..8 {
                let gram = s
                    .as_chunks::<8>()
                    .0
                    .iter()
                    .fold(C::default(), |sum, row| sum + row[i].conj() * row[j]);
                assert!((gram - C::new(f64::from(i == j), 0.)).abs() < 1e-10);
            }
        }
        if f > 0. {
            let negative = cable.scattering(-f, Z0)?;
            assert!(s
                .into_iter()
                .map(|z| bits(z.conj()))
                .eq(negative.into_iter().map(bits)));
        }
    }
    // Only conductors 0 and 2 have series loss, with a lossless odd mode.
    // Conductor 1 is shunted, and conductor 3 is an ideal through.
    for i in [0, 2, 8, 10] {
        cable.r[i] = Z0;
    }
    cable.g[5] = 1. / Z0;
    let s = cable.scattering(0., Z0)?;
    for (i, row) in s.as_chunks::<8>().0.iter().enumerate() {
        for (j, &z) in row.iter().enumerate() {
            let (a, b) = (i % 4, j % 4);
            let (r, t) = match (a, b) {
                (0 | 2, 0 | 2) => (0.25, f64::from(a == b) - 0.25),
                (1, 1) => (-1. / 3., 2. / 3.),
                (3, 3) => (0., 1.),
                _ => (0., 0.),
            };
            assert!((z - C::new(if i / 4 == j / 4 { r } else { t }, 0.)).abs() < 1e-14);
        }
    }
    cable.r[2] = Z0.next_up();
    cable.r[8] = Z0.next_up();
    assert!(cable.scattering(0., Z0).is_err());
    Ok(())
}

fn sample(binary: &Path) -> (Vec<u128>, String) {
    let result = Command::new(binary)
        .args(["--ignored", "--exact", "paired_release", "--nocapture"])
        .arg("v0490_passive_rlgc_turbo::paired_release")
        .env("RLGC_SAMPLE", "1")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let text = String::from_utf8(result.stdout).unwrap();
    let mut lines = text.split_once("RLGC_NS ").unwrap().1.lines();
    let times = lines
        .next()
        .unwrap()
        .split_whitespace()
        .map(|v| v.parse().unwrap())
        .collect();
    (times, lines.next().unwrap().to_owned())
}

#[test]
#[ignore = "paired release benchmark"]
fn paired_release() -> Result<()> {
    if std::env::var_os("RLGC_SAMPLE").is_some() {
        let (words, times) = run()?;
        print!("RLGC_NS");
        for ns in times {
            print!(" {ns}");
        }
        println!("\n{words:016x?}");
        return Ok(());
    }
    let current = std::env::current_exe().unwrap();
    let Some(base) = std::env::var_os("RLGC_BASELINE") else {
        println!(
            "Standalone ns (direct/model for 1..4 conductors, modal fit) {:?}",
            sample(&current).0
        );
        return Ok(());
    };
    let mut pairs = vec![Vec::new(); 9];
    for i in 0..7 {
        let (a, b) = if i % 2 == 0 {
            (sample(Path::new(&base)), sample(&current))
        } else {
            let b = sample(&current);
            (sample(Path::new(&base)), b)
        };
        assert!(a.1 == b.1, "RLGC baseline output differs in pair {i}");
        for ((before, after), series) in a.0.into_iter().zip(b.0).zip(&mut pairs) {
            series.push((before, after, before as f64 / after as f64));
        }
    }
    for (k, series) in pairs.iter_mut().enumerate() {
        series.sort_by(|a, b| a.2.total_cmp(&b.2));
        let (before, after, ratio) = series[3];
        let label = if k == 8 {
            "2-conductor modal fit 201 points".to_string()
        } else {
            format!(
                "{}-conductor {} 257 points",
                k / 2 + 1,
                ["direct", "model"][k % 2]
            )
        };
        println!(
            "{label} median of 7 pairs {:.6} ms -> {:.6} ms ({ratio:.3}×)",
            before as f64 / 1e6,
            after as f64 / 1e6
        );
    }
    Ok(())
}
