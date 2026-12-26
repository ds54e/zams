//! Build this test first on 405dff43, save the release test executable and set
//! HB_BASELINE to its path when running the candidate with
//! `v0490_hb_pnoise_pac_turbo:: --ignored --nocapture`.
//! The fallback below gives that build the same workload using its point API.

use std::{f64::consts::TAU, path::Path, process::Command, time::Instant};
use zams_solve::{
    AnalyticWaveform, Circuit, CircuitBuilder, Complex64 as Z, DeviceEval, DiodeModel, EvalFlags,
    EvalPoint, HarmonicBalance, HbCrossNoisePoint, LocalStamp, Node, NoiseCapability, Result,
    Source, Tline, GROUND,
};

const F0: f64 = 1e6;
const MOD: f64 = 0.36;
type Probes = [(Node, Node); 2];

// Noiseless modulated shunt in parallel with a 1 ohm resistor. Both signal
// nodes have zero large-signal bias, but every small-signal band is coupled.
struct Shunt([Node; 2]);

impl DeviceEval for Shunt {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn noise_capability(&self) -> NoiseCapability {
        NoiseCapability::WhiteOnly
    }
    fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
        Ok(Vec::new())
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        s.f[1] = MOD * p.x[0] * p.x[1];
        s.jf[2] = MOD * p.x[1];
        s.jf[3] = MOD * p.x[0];
        EvalFlags::default()
    }
}

fn mixer(workers: usize, k: usize) -> Result<(Circuit, HarmonicBalance, Probes, Vec<Z>)> {
    let mut b = CircuitBuilder::new();
    let [lo, x, y] = ["lo", "x", "y"].map(|name| b.node(name));
    let pump = AnalyticWaveform::parse("sin", &[0., 1., F0, 0., 0., 90.], 1e-9, 1. / F0)?;
    b.voltage(lo, GROUND, Source::Analytic(pump));
    b.device(Box::new(Shunt([lo, x])));
    b.vccs(GROUND, y, x, GROUND, 1.25);
    for (node, pole) in [(x, 0.25), (y, 0.75)] {
        b.resistor(node, GROUND, 1.);
        b.capacitor(node, GROUND, pole / (TAU * F0));
    }
    let c = b.build()?;
    c.set_osdi_workers(workers);
    let orbit = c.harmonic_balance(F0, k)?;
    let mut drive = vec![Z::default(); c.initial().len()];
    drive[x.0] = Z::new(0.8, -0.6);
    Ok((c, orbit, [(x, GROUND), (y, GROUND)], drive))
}

trait ReleaseSweep {
    fn hb_pnoise_sweep(
        &self,
        hb: &HarmonicBalance,
        hz: &[f64],
        probes: Probes,
    ) -> Result<Vec<HbCrossNoisePoint>>;
}

impl ReleaseSweep for Circuit {
    fn hb_pnoise_sweep(
        &self,
        hb: &HarmonicBalance,
        hz: &[f64],
        probes: Probes,
    ) -> Result<Vec<HbCrossNoisePoint>> {
        hz.iter()
            .map(|&f| self.hb_pnoise_devices(hb, f, probes))
            .collect()
    }
}

fn words(z: Z) -> [u64; 2] {
    [z.re.to_bits(), z.im.to_bits()]
}

fn noise_words(points: &[HbCrossNoisePoint]) -> Vec<u64> {
    points
        .iter()
        .flat_map(|p| [p.output_psd, p.half_band_psd])
        .flatten()
        .flatten()
        .flat_map(words)
        .collect()
}

fn pac_words(points: &[Vec<Vec<Z>>]) -> Vec<u64> {
    points
        .iter()
        .flatten()
        .flatten()
        .copied()
        .flat_map(words)
        .collect()
}

// Independent tridiagonal solve. A cosine shunt gives the two real adjacent
// coefficients MOD/2. Symmetry of this complex matrix makes the center
// column also the transfer row from independent white noise in each band.
fn transfer(k: usize, ratio: f64) -> Vec<Z> {
    let coupling = Z::new(MOD / 2., 0.);
    let mut diag: Vec<_> = (0..=2 * k)
        .map(|i| Z::new(1., 0.25 * (ratio + i as f64 - k as f64)))
        .collect();
    let mut h = vec![Z::default(); diag.len()];
    h[k].re = 1.;
    for i in 1..diag.len() {
        let l = coupling / diag[i - 1];
        diag[i] -= l * coupling;
        h[i] = h[i] - l * h[i - 1];
    }
    for i in (0..diag.len()).rev() {
        let next = h.get(i + 1).copied().unwrap_or_default();
        h[i] = (h[i] - coupling * next) / diag[i];
    }
    h
}

fn close(actual: Z, expected: Z) {
    assert!(
        (actual - expected).abs() <= 1e-6 * expected.abs(),
        "{actual:?} vs {expected:?}"
    );
}

fn regression(workers: usize) -> Result<Vec<u64>> {
    const K: usize = 3;
    let (c, hb, probes, rhs) = mixer(workers, K)?;
    let [(x, _), (y, _)] = probes;
    let plan = c.hb_pac_plan(&hb)?;
    let centers = [
        0.33, -0.125, 0.01, 1.3, 0.33, -0.71, 0.1, 0.4, 0.125, 0.2, 0.23, -1.3, 0.3, 0.45, 0.28,
        1.1, 1.3,
    ]
    .map(|r| r * F0);
    let pac = plan.sweep(&centers, &rhs)?;
    let scalar = centers
        .iter()
        .map(|&f| c.hb_pac(&hb, f, &rhs))
        .collect::<Result<Vec<_>>>()?;
    assert_eq!(pac_words(&pac), pac_words(&scalar));
    let filter = |r| Z::new(1., 0.) / Z::new(1., 0.75 * r);
    for (&f, response) in centers.iter().zip(&pac) {
        let r = f / F0;
        let h = transfer(K, r);
        assert_eq!(response.len(), h.len());
        for (i, band) in response.iter().enumerate() {
            let v = rhs[x.0] * h[i];
            close(band[x.0], v);
            close(band[y.0], filter(r + i as f64 - K as f64) * v * 1.25);
        }
    }
    let mut frequencies = centers.map(f64::abs);
    frequencies[..3].copy_from_slice(&[0., F0 / 2., F0]);
    let noise = c.hb_pnoise_sweep(&hb, &frequencies, probes)?;
    let scalar = ReleaseSweep::hb_pnoise_sweep(&c, &hb, &frequencies, probes)?;
    assert_eq!(noise_words(&noise), noise_words(&scalar));
    let density = 4. * 1.380649e-23 * 300.15;
    for (&f, point) in frequencies.iter().zip(&noise) {
        let r = f / F0;
        let h = transfer(K, r);
        let gain = filter(r) * 1.25;
        for (limit, psd) in [(K, point.output_psd), (K / 2, point.half_band_psd)] {
            let sx = density
                * h[K - limit..=K + limit]
                    .iter()
                    .map(|v| v.abs().powi(2))
                    .sum::<f64>();
            let sy = sx * gain.abs().powi(2) + density * filter(r).abs().powi(2);
            close(psd[0][0], Z::new(sx, 0.));
            close(psd[1][1], Z::new(sy, 0.));
            close(psd[0][1], gain.conj() * sx);
            close(psd[1][0], gain * sx);
            assert!((10. * (psd[1][1].re / sy).log10()).abs() <= 1e-6);
        }
    }
    let mut bits = pac_words(&pac);
    bits.extend(noise_words(&noise));
    Ok(bits)
}

#[test]
fn mixer_sweeps_match_physics_and_point_solves_zero_ulp() -> Result<()> {
    let reference = regression(1)?;
    for workers in [4, 8] {
        assert_eq!(regression(workers)?, reference, "{workers}T");
    }
    Ok(())
}

#[test]
fn wide_grid_refreshes_delay_stamps() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [a, z] = ["a", "z"].map(|v| b.node(v));
    let td = 0.125 / F0;
    b.tline(Tline {
        p1: a,
        n1: GROUND,
        p2: z,
        n2: GROUND,
        z0: 50.,
        td,
    })?;
    for node in [a, z] {
        b.resistor(node, GROUND, 50.);
    }
    let pump = AnalyticWaveform::parse("sin", &[0., 1e-3, F0], 1e-9, 1. / F0)?;
    b.current(GROUND, a, Source::Analytic(pump));
    // Unity buffers make the system large enough to parallelize over bands.
    let mut out = z;
    for _ in 0..70 {
        let next = b.private_node();
        b.vccs(next, GROUND, next, out, 1.);
        out = next;
    }
    let c = b.build()?;
    let hb = c.harmonic_balance(F0, 7)?;
    let mut drive = vec![Z::default(); c.initial().len()];
    drive[a.0].re = 1.;
    let grid = [0.125, 0.32, -0.125, 1.25, 0.125].map(|r| r * F0);
    let mut reference = None;
    for workers in [1, 4, 8] {
        c.set_osdi_workers(workers);
        let plan = c.hb_pac_plan(&hb)?;
        let response = plan.sweep(&grid, &drive)?;
        for (&f, point) in grid.iter().zip(&response) {
            let (s, c) = (-TAU * f * td).sin_cos();
            close(point[7][out.0], Z::new(c, s) * 25.);
        }
        let noise = c.hb_pnoise_sweep(&hb, &grid.map(f64::abs), [(out, GROUND); 2])?;
        for p in &noise {
            close(
                p.output_psd[0][0],
                Z::new(4. * 1.380649e-23 * 300.15 * 25., 0.),
            );
        }
        let mut bits = pac_words(&response);
        bits.extend(noise_words(&noise));
        assert_eq!(&bits, reference.get_or_insert_with(|| bits.clone()));
    }
    Ok(())
}

#[test]
fn translated_flicker_rejects_dc_even_late_in_a_sweep() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let d = b.node("d");
    let pump = AnalyticWaveform::parse("sin", &[0.25, 0.004, F0], 1e-9, 1. / F0)?;
    let branch = b.voltage(d, GROUND, Source::Analytic(pump));
    b.diode_model(
        d,
        GROUND,
        DiodeModel {
            kf: 1e-12,
            ..Default::default()
        },
    )?;
    let c = b.build()?;
    let hb = c.harmonic_balance(F0, 7)?;
    let probes = [(branch, GROUND); 2];
    let grid = [F0 / 4., F0 / 8., 1.25 * F0];
    let reference = ReleaseSweep::hb_pnoise_sweep(&c, &hb, &grid, probes)?;
    assert!(
        reference[0].output_psd[0][0].re
            > c.hb_model_noise(&hb, grid[0], probes, false)?.output_psd[0][0].re
    );
    for workers in [1, 4, 8] {
        c.set_osdi_workers(workers);
        for dc in [0., F0] {
            let error = c.hb_pnoise_sweep(&hb, &[grid[0], dc], probes).unwrap_err();
            assert!(error.to_string().contains("singular"), "{error}");
        }
        assert_eq!(
            noise_words(&reference),
            noise_words(&c.hb_pnoise_sweep(&hb, &grid, probes)?)
        );
    }
    Ok(())
}

#[test]
fn rejected_points_do_not_poison_a_plan() -> Result<()> {
    let (c, hb, probes, rhs) = mixer(4, 1)?;
    let plan = c.hb_pac_plan(&hb)?;
    let hz = F0 / 4.;
    let good = plan.sweep(&[hz], &rhs)?;
    assert!(plan.sweep(&[], &rhs)?.is_empty());
    assert!(plan.pac_at_band(hz, i32::MIN, &rhs).is_err());
    assert!(plan.sweep(&[hz], &rhs[1..]).is_err());
    let mut invalid = rhs.clone();
    invalid[0].im = f64::NAN;
    assert!(plan.sweep(&[hz], &invalid).is_err());
    for bad in [
        0.,
        -0.,
        F0 / 2.,
        -F0,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::MAX,
    ] {
        assert!(plan.sweep(&[hz, bad, hz], &rhs).is_err());
    }
    for bad in [-hz, f64::NAN, f64::INFINITY, f64::NEG_INFINITY, f64::MAX] {
        assert!(c.hb_pnoise_sweep(&hb, &[hz, bad, hz], probes).is_err());
        assert!(c
            .hb_pnoise(&hb, bad, probes[0], |_, _| panic!("sampled bad frequency"))
            .is_err());
    }
    for bad in [0., -hz, f64::NAN, f64::INFINITY] {
        assert!(c.hb_auto_pnoise_at(&hb, bad).is_err());
        let mut orbit = hb.clone();
        orbit.frequency_hz = bad;
        assert!(c.hb_pac_plan(&orbit).is_err());
        assert!(c.hb_pnoise_sweep(&orbit, &[hz], probes).is_err());
    }
    for len in [0, 1] {
        let mut orbit = hb.clone();
        orbit.harmonics.truncate(len);
        assert!(c.hb_pac_plan(&orbit).is_err());
        assert!(c.hb_pnoise_sweep(&orbit, &[hz], probes).is_err());
    }
    assert_eq!(pac_words(&plan.sweep(&[hz], &rhs)?), pac_words(&good));
    Ok(())
}

#[test]
fn singular_and_nonfinite_jacobians_fail_closed() -> Result<()> {
    // At initialization the device is open. At the positive pump peak its
    // slope becomes non-finite, with the residual still exactly zero.
    struct BadSlope([Node; 2]);
    impl DeviceEval for BadSlope {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn noise_capability(&self) -> NoiseCapability {
            NoiseCapability::WhiteOnly
        }
        fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
            Ok(Vec::new())
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            if p.x[0] > 0.9 {
                s.jf[3] = f64::NAN;
            }
            EvalFlags::default()
        }
    }
    for singular in [true, false] {
        let mut b = CircuitBuilder::new();
        let [lo, x] = ["lo", "x"].map(|v| b.node(v));
        let tone = AnalyticWaveform::parse("sin", &[0., 1., F0, 0., 0., 90.], 1e-9, 1. / F0)?;
        b.voltage(lo, GROUND, Source::Analytic(tone));
        b.resistor(x, GROUND, 1.);
        if singular {
            b.vccs(GROUND, x, x, GROUND, 1.);
        } else {
            b.device(Box::new(BadSlope([lo, x])));
        }
        let c = b.build()?;
        c.set_osdi_workers(4);
        let mut harmonics = vec![vec![Z::default(); c.initial().len()]; 2];
        harmonics[1][lo.0].re = 0.5;
        let hb = HarmonicBalance {
            frequency_hz: F0,
            harmonics,
            fft_size: 16,
        };
        let hz = [F0 / 3., F0 / 4.];
        let drive = &hb.harmonics[0];
        assert!(c
            .hb_pac_plan(&hb)
            .and_then(|p| p.sweep(&hz, drive))
            .is_err());
        assert!(c.hb_pnoise_sweep(&hb, &hz, [(x, GROUND); 2]).is_err());
    }
    Ok(())
}

fn measure(workers: usize) -> Result<([u128; 2], Vec<u64>)> {
    let (c, hb, probes, rhs) = mixer(workers, 15)?;
    let hz: Vec<_> = (1..=32).map(|i| f64::from(i) * F0 / 67.).collect();
    let plan = c.hb_pac_plan(&hb)?;
    let sample = || -> Result<_> {
        let start = Instant::now();
        let noise = c.hb_pnoise_sweep(&hb, &hz, probes)?;
        let pnoise_ns = start.elapsed().as_nanos();
        let start = Instant::now();
        let response = plan.sweep(&hz, &rhs)?;
        let pac_ns = start.elapsed().as_nanos();
        let mut data = noise_words(&noise);
        data.extend(pac_words(&response));
        Ok(([pnoise_ns, pac_ns], data))
    };
    let (_, reference) = sample()?;
    let (times, data) = sample()?;
    assert_eq!(reference, data);
    Ok((times, data))
}

fn run(binary: &Path, workers: usize) -> ([u128; 2], String) {
    let output = Command::new(binary)
        .args([
            "--exact",
            "paired_release_benchmark",
            "v0490_hb_pnoise_pac_turbo::paired_release_benchmark",
            "--ignored",
            "--nocapture",
        ])
        .env("HB_SAMPLE_THREADS", workers.to_string())
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = String::from_utf8(output.stdout).unwrap();
    let mut fields = text.split_once("HB_TIMES ").unwrap().1.split_whitespace();
    let times = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
    let data = text
        .split_once("HB_WORDS ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap();
    (times, data.to_owned())
}

#[test]
#[ignore = "paired release benchmark with HB_BASELINE from 405dff43"]
fn paired_release_benchmark() -> Result<()> {
    if let Ok(workers) = std::env::var("HB_SAMPLE_THREADS") {
        let ([noise, pac], data) = measure(workers.parse().unwrap())?;
        println!("HB_TIMES {noise} {pac}\nHB_WORDS {data:?}");
        return Ok(());
    }
    let baseline = std::env::var_os("HB_BASELINE").expect("supply the 405dff43 test executable");
    let base = Path::new(&baseline);
    let current = std::env::current_exe().unwrap();
    let mut reference = None;
    for workers in [1, 4, 8] {
        let mut pairs = [Vec::new(), Vec::new()];
        for i in 0..5 {
            let ((before, a), (after, b)) = if i % 2 == 0 {
                (run(base, workers), run(&current, workers))
            } else {
                let b = run(&current, workers);
                (run(base, workers), b)
            };
            assert!(
                a == b && reference.get_or_insert(a) == &b,
                "{workers}T bit mismatch"
            );
            for j in 0..2 {
                pairs[j].push((before[j], after[j], before[j] as f64 / after[j] as f64));
            }
        }
        for (name, mut results) in ["PNoise", "PAC"].into_iter().zip(pairs) {
            results.sort_by(|a, b| a.2.total_cmp(&b.2));
            let (before, after, speedup) = results[2];
            println!("{name} {workers}T 32 offsets K=15 median pair of 5 {:.6} ms -> {:.6} ms, {speedup:.3}x", before as f64 / 1e6, after as f64 / 1e6);
        }
    }
    Ok(())
}
