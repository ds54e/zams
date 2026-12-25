//! Exercise the public HB solvers, including independent grid and stability checks.
//! Build this same test on 8f8bfa2fa9c6 and save its release test executable outside
//! the build tree. Set HB_BASELINE to that executable, then run
//! cargo test --release -p zams-solve --test v0460_hb_turbo -- --ignored --nocapture
//! for alternating baseline/candidate measurements. Without HB_BASELINE the ignored
//! test prints standalone measurements for the current build.

use std::{process::Command, time::Instant};
use zams_solve::{
    fnv1a, AnalyticWaveform, Bjt, BjtModel, BjtType, Circuit, CircuitBuilder, Complex64, Node,
    QpLattice, Result, Source, FNV_OFFSET, GROUND,
};

const F1: f64 = 1e9;
const F2: f64 = 1.05e9;

// Emitter-degenerated differential pair derived from the native RFIC study.
// Drive a 50 ohm Norton port and take the differential output after five
// sections of collector interconnect on each side.
fn amplifier(dbm: f64, two_tone: bool, workers: usize) -> Result<(Circuit, Node, Node)> {
    let mut b = CircuitBuilder::new();
    let [rail, reference, input, tail] = ["rail", "ref", "in", "tail"].map(|s| b.node(s));
    b.voltage(rail, GROUND, Source::Dc(1.8));
    b.voltage(reference, GROUND, Source::Dc(0.95));
    b.current(tail, GROUND, Source::Dc(4e-3));
    b.resistor(input, reference, 50.);
    let peak = 2. * (0.1 * 10_f64.powf(dbm / 10.)).sqrt() / 50.;
    for hz in [F1, F2].into_iter().take(if two_tone { 2 } else { 1 }) {
        let tone = AnalyticWaveform::parse("sin", &[0., peak, hz], 1e-12, 1.)?;
        b.current(reference, input, Source::Analytic(tone));
    }
    let mut model = BjtModel::default();
    for (key, value) in [
        ("is", 1e-16),
        ("bf", 130.),
        ("vaf", 60.),
        ("cje", 65e-15),
        ("cjc", 25e-15),
        ("tf", 2e-12),
        ("rb", 6.),
        ("rc", 2.),
    ] {
        model.set(key, value)?;
    }
    let mut outputs = [GROUND; 2];
    for (base, output) in [input, reference].into_iter().zip(&mut outputs) {
        let collector = b.private_node();
        let emitter = b.private_node();
        let device = Bjt::with_prime_nodes(
            BjtType::Npn,
            [collector, base, emitter, GROUND],
            model,
            300.15,
            1.,
            || b.private_node(),
        )?;
        b.bjt(device);
        b.resistor(emitter, tail, 3.);
        b.resistor(rail, collector, 130.);
        *output = collector;
        for _ in 0..5 {
            let next = b.private_node();
            b.resistor(*output, next, 0.3);
            b.capacitor(next, GROUND, 30e-15);
            *output = next;
        }
    }
    let [p, n] = outputs;
    b.resistor(p, n, 50.);
    let circuit = b.build()?;
    circuit.set_osdi_workers(workers);
    Ok((circuit, p, n))
}

fn words(bands: &[Vec<Complex64>]) -> Vec<u64> {
    bands
        .iter()
        .flatten()
        .flat_map(|z| [z.re.to_bits(), z.im.to_bits()])
        .collect()
}

fn digest(data: &[u64]) -> u64 {
    data.iter()
        .fold(FNV_OFFSET, |hash, x| fnv1a(hash, &x.to_le_bytes()))
}

fn regression(workers: usize) -> Result<(Vec<u64>, [u64; 3])> {
    let mut spectra = Vec::new();
    let mut gain = |dbm, k| -> Result<f64> {
        let (c, p, n) = amplifier(dbm, false, workers)?;
        let (hb, steps) = c.harmonic_balance_counted(F1, k)?;
        assert_eq!(hb.harmonics.len(), k + 1);
        assert!(steps > 1);
        spectra.extend(words(&hb.harmonics));
        let v = hb.harmonics[1][p.0] - hb.harmonics[1][n.0];
        // Positive-frequency coefficient = Vpeak / 2. Pout in mW into 50 ohm.
        Ok(10. * (40. * v.abs().powi(2)).log10() - dbm)
    };
    // Interpolate the first 1 dB crossing of gain against available input dBm.
    let target = gain(-50., 15)? - 1.;
    let (lo, hi) = (-25., -20.);
    let (g_lo, g_hi) = (gain(lo, 31)?, gain(hi, 31)?);
    assert!(g_lo > target && g_hi < target);
    let p1db = lo + (hi - lo) * (target - g_lo) / (g_hi - g_lo);

    let (c, p, n) = amplifier(-45., true, workers)?;
    let qp = c.harmonic_balance_qp(F1, F2, QpLattice::Diamond { order: 7 })?;
    spectra.extend(words(&qp.harmonics));
    spectra.push(qp.truncation_defect.to_bits());
    let v = |a, b| (qp.coefficient(a, b, p).unwrap() - qp.coefficient(a, b, n).unwrap()).abs();
    let lower = 20. * (v(2, -1) / v(1, 0)).log10();
    let upper = 20. * (v(-1, 2) / v(0, 1)).log10();
    assert!(lower.is_finite() && upper.is_finite());
    Ok((spectra, [p1db, lower, upper].map(f64::to_bits)))
}

#[test]
fn pa_compression_and_two_tone_im3_zero_ulp() -> Result<()> {
    let (reference, metrics) = regression(1)?;
    // 8f8bfa2fa9c6, release, x86-64 glibc. Device exponentials and
    // logarithms can differ on other libm implementations. Always compare
    // every real and imaginary word across worker counts on every target.
    #[cfg(all(target_os = "linux", target_env = "gnu", target_arch = "x86_64"))]
    {
        assert_eq!(digest(&reference), 0x1435_0291_d59c_5e2b);
        assert_eq!(
            metrics,
            [
                0xc036_9552_46b6_5839, // input P1dB
                0xc050_1c69_2eea_4385, // lower IM3
                0xc050_1ca9_9184_454f, // upper IM3
            ]
        );
    }
    for workers in [4, 8] {
        let (actual, values) = regression(workers)?;
        assert_eq!(values, metrics);
        assert_eq!(actual.len(), reference.len());
        for (i, (a, b)) in actual.iter().zip(&reference).enumerate() {
            assert_eq!(a, b, "{workers}T word {i}");
        }
    }
    Ok(())
}

// Measure only the public solver call. Construct a fresh circuit even for warmup,
// since a second solve of an identical orbit can hit the stability cache.
fn measure(workers: usize, order: usize) -> Result<(u128, Vec<u64>)> {
    let qp = order == 7;
    let (c, _, _) = amplifier(if qp { -45. } else { -22. }, qp, workers)?;
    let start = Instant::now();
    if qp {
        let hb = c.harmonic_balance_qp(F1, F2, QpLattice::Diamond { order })?;
        let ns = start.elapsed().as_nanos();
        let mut data = words(&hb.harmonics);
        data.push(hb.truncation_defect.to_bits());
        Ok((ns, data))
    } else {
        let (hb, steps) = c.harmonic_balance_counted(F1, order)?;
        let ns = start.elapsed().as_nanos();
        let mut data = words(&hb.harmonics);
        data.push(steps as u64);
        Ok((ns, data))
    }
}

fn batch(workers: usize, order: usize) -> Result<(u128, u64)> {
    let (_, reference) = measure(workers, order)?;
    let mut total = 0;
    for _ in 0..3 {
        let (ns, result) = measure(workers, order)?;
        assert_eq!(reference, result);
        total += ns;
    }
    Ok((total, digest(&reference)))
}

fn sample(binary: &std::path::Path, workers: usize, order: usize) -> (u128, u64) {
    let result = Command::new(binary)
        .args(["--ignored", "--exact", "paired_hb_benchmark", "--nocapture"])
        .env("HB_CASE", format!("{workers} {order}"))
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let text = String::from_utf8(result.stdout).unwrap();
    let mut fields = text.split_once("HB_SAMPLE ").unwrap().1.split_whitespace();
    (
        fields.next().unwrap().parse().unwrap(),
        fields.next().unwrap().parse().unwrap(),
    )
}

#[test]
#[ignore = "release paired benchmark"]
fn paired_hb_benchmark() -> Result<()> {
    if let Ok(case) = std::env::var("HB_CASE") {
        let (workers, order) = case.split_once(' ').unwrap();
        let (ns, hash) = batch(workers.parse().unwrap(), order.parse().unwrap())?;
        println!("HB_SAMPLE {ns} {hash}");
        return Ok(());
    }
    let current = std::env::current_exe().unwrap();
    let baseline = std::env::var_os("HB_BASELINE").map(std::path::PathBuf::from);
    for workers in [1, 8] {
        for order in [15, 31, 7] {
            let mode = if order == 7 { "QP" } else { "PA" };
            let Some(base) = &baseline else {
                let (ns, hash) = batch(workers, order)?;
                println!("{mode} {order} {workers}T 3 solves {ns} ns {hash:016x}");
                continue;
            };
            let mut pairs = Vec::new();
            for i in 0..7 {
                let run = |binary| sample(binary, workers, order);
                let ((before, a), (after, b)) = if i % 2 == 0 {
                    (run(base), run(&current))
                } else {
                    let candidate = run(&current);
                    (run(base), candidate)
                };
                assert_eq!(a, b, "{mode} {order} {workers}T");
                pairs.push((before, after, before as f64 / after as f64));
            }
            pairs.sort_by(|a, b| a.2.total_cmp(&b.2));
            let (before, after, speedup) = pairs[pairs.len() / 2];
            println!("{mode} {order} {workers}T 3 solves, median of 7 pairs {before} ns -> {after} ns, {speedup:.3}x");
        }
    }
    Ok(())
}
