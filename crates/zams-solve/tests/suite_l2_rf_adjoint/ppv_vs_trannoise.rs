//! Comparisons use the same seeds, offsets and observation lengths for
//! every topology and both noise bandwidths.
use super::oscillator_matrix::{oscillator, seed};
use std::f64::consts::{PI, TAU};
use zams_solve::*;
const SEEDS: [u64; 2] = [0x28_01, 0x28_02];
const PERIODS: usize = 8192;
const SCALE: f64 = 1e7;
const WINDOW: usize = 128;
const BINS: [usize; 3] = [1, 2, 4];

fn crossings(
    c: &Circuit,
    hb: &HarmonicBalance,
    probe: Node,
    cells: usize,
    key: u64,
    scale: f64,
) -> Result<Vec<f64>> {
    let t = 1. / hb.frequency_hz;
    // Quantize the step to avoid sub-ULP tails at accumulated cell edges.
    let h = (t * 256.).round() / (256. * cells as f64);
    let mut sim = Simulator::new(
        c.worker_clone()?,
        Config {
            initial_step: h,
            max_step: h,
            rtol: 1e-9,
            atol: 1e-12,
            adaptive: false,
            white_noise_seed: Some(key),
            noise_scale: scale,
            keep_noise_clock: true,
            noise_fmax: Some(0.5 / h),
            ..Config::default()
        },
        vec![],
        true,
    )?;
    sim.x = seed(hb).into();
    sim.jump()?;
    let mut times = Vec::new();
    let stop = (PERIODS + 128) as f64 * t;
    while times.len() < PERIODS + 65 {
        assert!(sim.time < stop);
        let (s, _) = sim.step(stop)?;
        if s.first[probe.0] < 0. && s.last[probe.0] >= 0. {
            let (mut lo, mut hi) = (0., 1.);
            for _ in 0..40 {
                let u = 0.5 * (lo + hi);
                if s.node_at(probe, u) < 0. {
                    lo = u;
                } else {
                    hi = u;
                }
            }
            times.push(s.time_at(hi));
        }
    }
    Ok(times.split_off(64))
}

// Separate the AM-to-crossing intercept from the phase random walk.
// Non-overlapping blocks provide at least 512 observations even at k=8.
fn slope(times: &[f64], t: f64) -> f64 {
    let mut cov = 0.;
    let mut sum = 0.;
    for k in [1, 2, 4, 8] {
        let intervals: Vec<_> = (0..PERIODS)
            .step_by(k)
            .map(|i| times[i + k] - times[i])
            .collect();
        let mean = intervals.iter().sum::<f64>() / intervals.len() as f64;
        let var = intervals.iter().map(|x| (x - mean).powi(2)).sum::<f64>()
            / (intervals.len() - 1) as f64;
        let x = (k as f64 - 3.75) * t;
        cov += x * var;
        sum += x * x;
    }
    cov / sum
}

// Rectangular periodograms of successive timing differences. Divide
// by the exact first-difference response and convert seconds to phase.
// The factor of two for a one-sided PSD cancels the SSB factor 1/2.
fn ssb(times: &[f64], t: f64, k: usize) -> f64 {
    let w = TAU * k as f64 / WINDOW as f64;
    let mut power = 0.;
    for start in (0..PERIODS).step_by(WINDOW) {
        let mut z = Complex64::default();
        for j in 0..WINDOW {
            let i = start + j;
            let (s, c) = (w * j as f64).sin_cos();
            z += Complex64::new(c, -s) * (times[i + 1] - times[i] - t);
        }
        power += z.abs().powi(2);
    }
    power * t / PERIODS as f64 * (TAU / t).powi(2) / (2. * (w / 2.).sin()).powi(2)
}
fn compare(name: &str) -> Result<()> {
    let (c, opt) = oscillator(name)?;
    let hb = c.harmonic_balance_auto(opt)?;
    let ppv = c.hb_auto_pnoise(&hb)?;
    let t = ppv.f0_hz.recip();
    let predicted = ppv.c * SCALE.powi(2);
    let mut rates = Vec::new();
    for cells in [32, 64] {
        let run = |key, scale| crossings(&c, &hb, opt.probe.0, cells, key, scale);
        let floor = run(SEEDS[0], 0.)?;
        let mut rate = -slope(&floor, t);
        let mut spectrum = BINS.map(|k| -ssb(&floor, t, k));
        for key in SEEDS {
            let times = run(key, SCALE)?;
            rate += slope(&times, t) / SEEDS.len() as f64;
            for (p, k) in spectrum.iter_mut().zip(BINS) {
                *p += ssb(&times, t, k) / SEEDS.len() as f64;
            }
        }
        eprintln!(
            "floor {} rate {} predicted {}",
            slope(&floor, t),
            rate,
            predicted
        );
        let rms = (rate / predicted).sqrt();
        rates.push(rms);
        eprintln!("{name} {cells} cells RMS ratio {rms}");
        assert!((rms - 1.).abs() <= 0.15);
        for (p, k) in spectrum.into_iter().zip(BINS) {
            let df = k as f64 / (WINDOW as f64 * t);
            assert!(df > 10. * PI * predicted / t.powi(2));
            let expected = c.hb_auto_pnoise_at(&hb, df)?.l_dbc_per_hz + 20. * SCALE.log10();
            let db = 10. * p.log10() - expected;
            eprintln!("{name} {cells} bin {k} error {db} dB");
            assert!(db.abs() <= 1.5);
        }
    }
    assert!((rates[1] / rates[0] - 1.).abs() <= 0.15);
    Ok(())
}
#[test]
fn lc() -> Result<()> {
    compare("negative-gm LC")
}
#[test]
fn ring() -> Result<()> {
    compare("5-stage ring")
}
#[test]
fn diff() -> Result<()> {
    compare("4-stage diff ring")
}
