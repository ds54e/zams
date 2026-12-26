//! Build this target in release mode on 405dff43 and save the test executable.
//! Pass its path as PSTB_BASELINE when running the candidate with
//! `v0490_shooting_noise_pstb_turbo:: --ignored --nocapture --test-threads=1`.
//! Both executables inherit the locks and CPU affinity of the driver.
//! Without a baseline, print standalone timings.
use std::{path::Path, process::Command, time::Instant};
use zams_solve::{
    floquet::{ForcedOrbit, NoiseReadout, NoiseSource, NoiseSpectrum, PstbReport, Shooting},
    fnv1a, parse_netlist, Config, Method, Node, PowerLaw, Result, Simulator, FNV_OFFSET, GROUND,
};

const F0: f64 = 1_048_576.;
const AVG: NoiseReadout = NoiseReadout::TimeAverage;
const LOOP: &str = "Vprobe p n 0
    Rp p 0 2k
    Rn n 0 1k
    Cp p n 27p
    Cn n 0 68p
    Gpn p 0 n 0 750u
    Gnp n 0 p 0 -125u
    R1 n tap 330
    C1 tap 0 18p
    R2 tap out 470
    C2 out 0 22p
    Iin 0 p 0";

fn shoot(deck: &str, steps: usize, workers: usize) -> Result<(ForcedOrbit, Node)> {
    let c = parse_netlist(deck)?;
    let out = c.probe_node("out").unwrap();
    // Clip the last interval so the quadrature weights are nonuniform.
    let h = F0.recip() / (steps as f64 + 0.25);
    let sim = Simulator::new(
        c,
        Config {
            method: Method::TrBdf2,
            initial_step: h,
            max_step: h,
            adaptive: false,
            osdi_workers: workers,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let orbit = ForcedOrbit::shoot(
        &sim,
        Shooting {
            period: F0.recip(),
            atol: 1e-11,
            rtol: 1e-8,
            max_newton: 12,
        },
    )?;
    Ok((orbit, out))
}

fn pumped(steps: usize, workers: usize) -> Result<(ForcedOrbit, Node)> {
    shoot(
        &format!(
            "{LOOP}\nVlo lo 0 sin(0.35 0.06 {F0})\nDmix lo p dm\n.model dm d(is=1p kf=1e-14 af=1)"
        ),
        steps,
        workers,
    )
}

// Physical references from 405dff43 allow for host libm differences in hypot
// when computing Floquet multipliers. Same-host comparisons stay bit-exact.
#[track_caller]
fn assert_ppm(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-6 * expected.abs(),
        "expected {expected:e} within 1 ppm, got {actual:e}"
    );
}

fn report(bits: &mut Vec<u64>, grid: &[f64], r: PstbReport, [re, im, radius]: [f64; 3]) {
    assert_eq!(grid.len(), r.points.len());
    assert!(r.complete);
    assert_ppm(r.multipliers[0].abs(), radius);
    bits.extend([
        r.complete as u64,
        r.products as u64,
        r.factor_nnz as u64,
        r.max_omega_h.to_bits(),
    ]);
    for (&hz, p) in grid.iter().zip(r.points) {
        assert_eq!(hz.to_bits(), p.frequency_hz.to_bits());
        assert!(p.return_ratio.is_finite());
        if hz == F0 / 8. {
            assert_ppm(p.return_ratio.re, re);
            assert_ppm(p.return_ratio.im, im);
        }
        bits.extend([hz, p.return_ratio.re, p.return_ratio.im].map(f64::to_bits));
    }
    for z in r.multipliers {
        bits.extend([z.re, z.im].map(f64::to_bits));
    }
    bits.extend(r.residuals.into_iter().map(f64::to_bits));
}

// Periodic intensity modulation exercises the exact RC harmonic adjoint.
fn modulated(orbit: &ForcedOrbit, out: Node, hz: f64) -> Result<f64> {
    orbit.pnoise(hz, out, AVG, |t, _| {
        let a = 1. + t * F0;
        Ok(vec![NoiseSource::between(
            out,
            GROUND,
            NoiseSpectrum::Flicker(PowerLaw {
                pwr: a * a,
                exp: 1.,
            }),
        )])
    })
}

fn digest(bits: &[u64]) -> u64 {
    bits.iter()
        .fold(FNV_OFFSET, |h, x| fnv1a(h, &x.to_le_bytes()))
}

fn regression(workers: usize) -> Result<Vec<u64>> {
    let mut bits = Vec::new();
    let grid = [0.125, 3.5, 0.125, 1.25, 16.75, 4.875, 0.25, 1.5, 2.25].map(|x| x * F0);
    let mut sweep = grid.to_vec();
    sweep.extend([-0., 0., F0, 3. * F0]);
    // Check the spectral radius, plus the Tian ratio and both PSDs at F0/8.
    for ((orbit, out), pstb, device_psd, modulated_psd) in [
        (
            shoot(LOOP, 48, workers)?,
            [0.410643485, -0.0661468687, 1.11204631e-7],
            1.87329313e-17,
            27.7469813,
        ),
        (
            pumped(48, workers)?,
            [0.391515672, -0.0614031526, 6.92382149e-8],
            1.85179560e-17,
            27.1662405,
        ),
    ] {
        for frequencies in [&sweep[..], &[], &[0., -0.]] {
            let r = orbit.pstb_with_workers(frequencies, "Vprobe", workers)?;
            if frequencies.iter().all(|&f| f == 0.) {
                assert_eq!(r.max_omega_h, 0.);
            }
            report(&mut bits, frequencies, r, pstb);
        }
        let noise = orbit.model_noise_sweep(&grid, (out, GROUND), AVG, true)?;
        assert_eq!(noise.len(), grid.len());
        for (&hz, psd) in grid.iter().zip(noise) {
            assert!(psd > 0. && psd.is_finite());
            assert_eq!(psd.to_bits(), orbit.pnoise_devices(hz, out, AVG)?.to_bits());
            let harmonic = modulated(&orbit, out, hz)?;
            if hz == F0 / 8. {
                assert_ppm(psd, device_psd);
                assert_ppm(harmonic, modulated_psd);
            }
            bits.push(psd.to_bits());
            bits.push(harmonic.to_bits());
        }
        for f in [0., -0.] {
            assert!(modulated(&orbit, out, f).is_err());
            bits.push(orbit.model_noise(f, (out, GROUND), AVG, false)?.to_bits());
        }
        assert!(modulated(&orbit, out, F0).is_err());
        assert_eq!(orbit.pnoise(0., out, AVG, |_, _| Ok(vec![]))?, 0.);
        for bad in [
            -1.,
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            25. * F0,
            f64::MAX,
        ] {
            assert!(orbit
                .pstb_with_workers(&[0., bad], "vprobe", workers)
                .is_err());
            assert!(orbit.pnoise_devices(bad, out, AVG).is_err());
        }
        for name in ["", "missing", "Iin"] {
            assert!(orbit.pstb_with_workers(&[], name, workers).is_err());
        }
        for bad in [0, 21] {
            assert!(orbit.pstb_with_workers(&[], "vprobe", bad).is_err());
        }
        for probe in [GROUND, Node(usize::MAX - 1)] {
            assert!(orbit.pnoise_devices(grid[0], probe, AVG).is_err());
        }
        assert!(orbit
            .pnoise(grid[0], out, AVG, |_, _| Ok(vec![NoiseSource::between(
                out,
                GROUND,
                NoiseSpectrum::White(f64::NAN)
            )]))
            .is_err());
    }
    // Finite voltage and current experiments can still have a singular
    // Tian denominator. Several chunks fail at different frequencies.
    let singular = "Rp out 0 1\nGn n 0 n 0 -1\nGcross out 0 n 0 1\nVprobe out n 0";
    let (orbit, _) = shoot(singular, 16, workers)?;
    let bad = [3., 1., 0., 2., 4.];
    let err = orbit
        .pstb_with_workers(&bad, "vprobe", workers)
        .unwrap_err();
    assert!(
        err.to_string()
            .contains("undefined PSTB return ratio at 3 Hz"),
        "{err}"
    );
    let (orbit, _) = shoot(
        &format!("{LOOP}\nVrail ref 0 0\nVbias other n 0.1"),
        16,
        workers,
    )?;
    for invalid in ["Vrail", "Vbias"] {
        assert!(orbit.pstb_with_workers(&[0.], invalid, workers).is_err());
    }
    Ok(bits)
}

// More than one tile of mixed sources. Move well outside the first cached
// window and back, then exercise the separate sampled projection.
fn mixed_harmonics(workers: usize) -> Result<Vec<u64>> {
    let (orbit, out) = shoot(LOOP, 128, workers)?;
    let mut bits = Vec::new();
    for (hz, mode, expected) in [
        (0.125, AVG, 405.931755),
        (38.5, AVG, 0.0670468571),
        (0.25, NoiseReadout::Sampled, 704.383586),
        (0.125, AVG, 405.931755),
    ] {
        let psd = orbit.pnoise(hz * F0, out, mode, |t, _| {
            let a = 1. + t * F0;
            let mut sources = vec![NoiseSource::between(
                out,
                GROUND,
                NoiseSpectrum::White(1e-8),
            )];
            for i in 1..=8 {
                sources.push(NoiseSource::between(
                    out,
                    GROUND,
                    NoiseSpectrum::PowerLaw(PowerLaw {
                        pwr: a / i as f64,
                        exp: 0.75 + i as f64 / 32.,
                    }),
                ));
            }
            sources.push(NoiseSource {
                rows: Vec::new(),
                spectrum: NoiseSpectrum::DrainGate(zams_osdi::DrainGate {
                    drain: out.0 as u32,
                    gate: out.0 as u32,
                    source: zams_osdi::abi::GROUND,
                    drain_amplitude: 1e-4 * a,
                    gate_amplitude: 3e-4 / a,
                    tau: a * 1e-8,
                }),
            });
            Ok(sources)
        })?;
        assert!(psd > 0. && psd.is_finite());
        assert_ppm(psd, expected);
        bits.push(psd.to_bits());
    }
    assert_eq!(bits[0], bits[3]);
    assert!(modulated(&orbit, out, 17. * F0).is_err());
    Ok(bits)
}

#[test]
fn pstb_and_shooting_noise_zero_ulp() -> Result<()> {
    let baseline = regression(1)?;
    let mixed = mixed_harmonics(1)?;
    // Compare every word, including signed zeros and both quadratures of every root.
    for workers in [4, 8] {
        assert_eq!(baseline, regression(workers)?, "{workers}T");
        assert_eq!(mixed, mixed_harmonics(workers)?, "{workers}T mixed");
    }
    // Sampled white noise only visits the initial strobe in the feedthrough
    // check. A non-finite density or an invalid silent row there must fail.
    let (orbit, out) = shoot(LOOP, 16, 4)?;
    let strobe = orbit.samples().next().unwrap().0;
    for (node, psd) in [(out, f64::NAN), (Node(usize::MAX - 1), 0.)] {
        let result = orbit.pnoise(0., out, NoiseReadout::Sampled, |t, _| {
            let (row, value) = if t == strobe { (node, psd) } else { (out, 0.) };
            Ok(vec![NoiseSource::between(
                row,
                GROUND,
                NoiseSpectrum::White(value),
            )])
        });
        assert!(result.is_err());
    }
    Ok(())
}

const CASES: [&str; 4] = [
    "linear PSTB",
    "pumped PSTB",
    "harmonic PNoise",
    "pumped PNoise",
];

fn measure(workers: usize) -> Result<([u128; 4], Vec<u64>)> {
    let (linear, out) = shoot(LOOP, 128, workers)?;
    let (pump, tap) = pumped(128, workers)?;
    let long: Vec<_> = (0..8192).map(|k| k as f64 * F0 / 256.).collect();
    let grid: Vec<_> = (0..48).map(|k| (k as f64 + 0.5) * F0 / 4.).collect();
    let mut bits = Vec::new();
    let mut times = [0; 4];
    for (i, (orbit, frequencies, pstb)) in [
        (&linear, &long, [0.410643485, -0.0661468687, 1.18401667e-7]),
        (&pump, &grid, [0.391515932, -0.0614023380, 7.41661928e-8]),
    ]
    .into_iter()
    .enumerate()
    {
        let start = Instant::now();
        let r = orbit.pstb_with_workers(frequencies, "vprobe", workers)?;
        times[i] = start.elapsed().as_nanos();
        report(&mut bits, frequencies, r, pstb);
    }
    let harmonic_start = bits.len();
    let start = Instant::now();
    for &hz in &grid {
        bits.push(modulated(&linear, out, hz)?.to_bits());
    }
    times[2] = start.elapsed().as_nanos();
    let start = Instant::now();
    let noise = pump.model_noise_sweep(&grid, (tap, GROUND), AVG, true)?;
    times[3] = start.elapsed().as_nanos();
    assert_eq!(noise.len(), grid.len());
    assert_ppm(f64::from_bits(bits[harmonic_start]), 27.7473551);
    assert_ppm(noise[0], 1.85178938e-17);
    bits.extend(noise.into_iter().map(f64::to_bits));
    Ok((times, bits))
}

fn sample(binary: &Path, workers: usize) -> ([u128; 4], String) {
    let result = Command::new(binary)
        .args([
            "--ignored",
            "--exact",
            "paired_release",
            "v0490_shooting_noise_pstb_turbo::paired_release",
            "--nocapture",
            "--test-threads=1",
        ])
        .env("PSTB_SAMPLE", workers.to_string())
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let text = String::from_utf8(result.stdout).unwrap();
    let mut fields = text.split_once("PSTB_NS ").unwrap().1.split_whitespace();
    let times = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
    (
        times,
        text.split_once("PSTB_BITS ")
            .unwrap()
            .1
            .lines()
            .next()
            .unwrap()
            .to_owned(),
    )
}

#[test]
#[ignore = "paired release timings"]
fn paired_release() -> Result<()> {
    if let Ok(workers) = std::env::var("PSTB_SAMPLE") {
        let (ns, bits) = measure(workers.parse().unwrap())?;
        println!("PSTB_NS {} {} {} {}", ns[0], ns[1], ns[2], ns[3]);
        println!("PSTB_BITS {bits:016x?}");
        return Ok(());
    }
    let current = std::env::current_exe().unwrap();
    let mut reference = None;
    let mut standalone = None;
    for workers in [1, 4, 8] {
        let Some(base) = std::env::var_os("PSTB_BASELINE") else {
            let (times, bits) = measure(workers)?;
            println!("{workers}T {CASES:?} {times:?} ns {:016x}", digest(&bits));
            if let Some(serial) = &standalone {
                assert!(serial == &bits, "{workers}T mismatch");
            } else {
                standalone = Some(bits);
            }
            continue;
        };
        let mut pairs = Vec::new();
        for i in 0..5 {
            let run = |path| sample(path, workers);
            let ((before, a), (after, b)) = if i % 2 == 0 {
                (run(Path::new(&base)), run(&current))
            } else {
                let candidate = run(&current);
                (run(Path::new(&base)), candidate)
            };
            assert!(
                a == b && reference.get_or_insert(a) == &b,
                "{workers}T mismatch"
            );
            pairs.push((before, after));
        }
        for (i, name) in CASES.iter().enumerate() {
            let speedup = |(a, b): &([u128; 4], [u128; 4])| a[i] as f64 / b[i] as f64;
            pairs.sort_by(|x, y| speedup(x).total_cmp(&speedup(y)));
            let (a, b) = pairs[2];
            println!(
                "{name} {workers}T median pair of 5: {} ns -> {} ns, {:.3}x",
                a[i],
                b[i],
                speedup(&pairs[2])
            );
        }
    }
    Ok(())
}
