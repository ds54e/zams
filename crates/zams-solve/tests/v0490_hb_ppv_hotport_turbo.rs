//! Build this test at 405dff43 with --release --no-run and save the executable.
//! Set HB_BASELINE to its path when running the ignored test with --nocapture.
//! The parent compares all returned words on the same host, including signed zeros.
use std::{f64::consts::TAU, path::Path, process::Command, time::Instant};
use zams_solve::{linear::Backend, Complex64 as Z, *};

const W: f64 = 1.15;
const BETA: f64 = 0.04;
const PSD: f64 = 1e-18;
const F0: f64 = 1e9;
const PUMP: Z = Z::new(0., -0.25);
const BANDS: [i32; 5] = [1, -1, 0, 2, -2];
const UNIQUE: [f64; 6] = [1e6, 8e6, 30e6, 65e6, 125e6, 250e6];
const OFFSETS: [f64; 6] = [1e6, 8e6, 30e6, 8e6, 125e6, 1e6];

fn matrix(bits: &mut Vec<u64>, m: &[Vec<Z>]) {
    bits.extend(
        m.iter()
            .flatten()
            .flat_map(|z| [z.re.to_bits(), z.im.to_bits()]),
    );
}

fn close(got: Z, want: Z) {
    assert!((got - want).abs() < 1e-9, "{got:?} vs {want:?}");
}

// Stuart-Landau oscillator with total charge Q = (1 + beta*(r²-1))*(x,y).
// On its unit cycle the charge tangent is unchanged but the radial slope is 1+2*beta.
struct Oscillator([Node; 2]);

impl DeviceEval for Oscillator {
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
        true
    }
    fn charge_conserving_terminals(&self) -> bool {
        false
    }
    fn noise_capability(&self) -> NoiseCapability {
        NoiseCapability::WhiteOnly
    }
    fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
        Ok(self.0.map(|n| (n, GROUND, PSD)).to_vec())
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let (x, y) = (p.x[0], p.x[1]);
        let r2 = x * x + y * y;
        let a = 0.2 * (r2 - 1.);
        let w = 1. + 0.15 * r2;
        s.f.copy_from_slice(&[a * x + w * y, a * y - w * x]);
        s.jf.copy_from_slice(&[
            a + 0.4 * x * x + 0.3 * x * y,
            w + 0.4 * x * y + 0.3 * y * y,
            -w + 0.4 * x * y - 0.3 * x * x,
            a + 0.4 * y * y - 0.3 * x * y,
        ]);
        let b = BETA * (r2 - 1.);
        s.q.copy_from_slice(&[b * x, b * y]);
        s.jq.copy_from_slice(&[
            b + 2. * BETA * x * x,
            2. * BETA * x * y,
            2. * BETA * y * x,
            b + 2. * BETA * y * y,
        ]);
        EvalFlags::default()
    }
}

fn oscillator(workers: usize, k: usize, neutral: bool) -> Result<(Circuit, HarmonicBalance)> {
    let mut b = CircuitBuilder::new();
    let [x, y, z] = ["x", "y", "z"].map(|name| b.node(name));
    for n in [x, y, z] {
        b.capacitor(n, GROUND, 1.);
    }
    if !neutral {
        b.vccs(z, GROUND, z, GROUND, 0.5);
    }
    b.named_current("ib", GROUND, x, Source::Dc(0.), Z::default())?;
    b.device(Box::new(Oscillator([x, y])));
    let c = b.build()?;
    c.set_osdi_workers(workers);
    let mut harmonics = vec![vec![Z::default(); 3]; k + 1];
    harmonics[1][x.0] = Z::new(0.5, 0.);
    harmonics[1][y.0] = Z::new(0., -0.5);
    Ok((
        c,
        HarmonicBalance {
            frequency_hz: W / TAU,
            harmonics,
            fft_size: (4 * k).next_power_of_two().max(16),
        },
    ))
}

fn ppv(workers: usize, k: usize, bits: &mut Vec<u64>) -> Result<u128> {
    // A fresh workspace avoids the identical-orbit adjoint cache.
    let (c, hb) = oscillator(workers, k, false)?;
    let start = Instant::now();
    let v = c.hb_auto_adjoint(&hb)?;
    let ns = start.elapsed().as_nanos();
    matrix(bits, &v.harmonics);
    let noise = c.hb_auto_pnoise(&hb)?;
    bits.extend(
        [
            v.mu,
            v.normalization_error,
            v.transverse_radius,
            v.transverse_margin,
            v.df_unc_hz,
            v.source_sensitivities["ib"],
            noise.c,
            noise.f0_hz,
        ]
        .map(f64::to_bits),
    );
    // Radial timing sensitivity per unit injected charge follows from the
    // ratio of angular frequency pulling to radial relaxation at r = 1.
    let radial = (0.15 - W * BETA) / 0.2;
    assert!(v.mu.abs() < 1e-9 && v.normalization_error < 1e-9);
    assert!((noise.c / (0.5 * PSD * (1. + radial * radial) / (W * W)) - 1.).abs() < 1e-9);
    for j in 0..127 {
        let theta = TAU * j as f64 / 127.;
        let (s, co) = theta.sin_cos();
        let [vx, vy] = [0, 1].map(|i| {
            v.harmonics[0][i].re
                + v.harmonics
                    .iter()
                    .enumerate()
                    .skip(1)
                    .map(|(h, row)| {
                        let (sn, cs) = (h as f64 * theta).sin_cos();
                        2. * (cs * row[i].re - sn * row[i].im)
                    })
                    .sum::<f64>()
        });
        assert!((vx - (radial * co - s) / W).abs() < 1e-9);
        assert!((vy - (radial * s + co) / W).abs() < 1e-9);
        // u = dQ/dt on the unit circle.
        assert!((W * (vy * co - vx * s) - 1.).abs() < 1e-9);
    }
    Ok(ns)
}

// Unilateral cubic current gives conversion by +/-2 pump harmonics only.
struct Mixer([Node; 2]);
impl DeviceEval for Mixer {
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
    fn hb_voltage_regions(&self, _: &mut Vec<f64>) -> Option<[Node; 2]> {
        Some([self.0[0], GROUND])
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        s.f[1] = 0.01 * p.x[0].powi(3);
        s.jf[2] = 0.03 * p.x[0].powi(2);
        EvalFlags::default()
    }
}

fn driven(workers: usize, mixer: bool) -> Result<(Circuit, HarmonicBalance)> {
    let mut b = CircuitBuilder::new();
    let [p, q] = ["p", "q"].map(|name| b.node(name));
    b.rf_port(p, GROUND, 50., 0.)?;
    b.rf_port(q, GROUND, if mixer { 50. } else { 75. }, 0.)?;
    if mixer {
        b.resistor(p, GROUND, 50.);
        b.resistor(q, GROUND, 50.);
        b.device(Box::new(Mixer([p, q])));
    } else {
        b.resistor(p, q, 51.);
        b.capacitor(q, GROUND, 1.7e-12);
    }
    b.current(
        GROUND,
        p,
        Source::Analytic(AnalyticWaveform::parse("sin", &[0., 0.02, F0], 1e-12, 1.)?),
    );
    let c = b.build()?;
    c.set_osdi_workers(workers);
    let hb = c.harmonic_balance(F0, 7)?;
    Ok((c, hb))
}

fn point_bits(bits: &mut Vec<u64>, p: &HbSpFullPoint) {
    bits.extend([p.stats.factor_nnz, p.stats.products, p.stats.iterations].map(|n| n as u64));
    bits.extend(p.bands.iter().map(|b| b.signed_hz.to_bits()));
    matrix(bits, &p.s);
}

fn ports(workers: usize, mixer: bool, bits: &mut Vec<u64>, verify: bool) -> Result<[u128; 3]> {
    let (c, hb) = driven(workers, mixer)?;
    let start = Instant::now();
    let hot = c.hb_hot_ports(&hb, 1, PUMP)?;
    let hot_ns = start.elapsed().as_nanos();
    let plan = c.hb_sp_plan(&hb)?;
    let start = Instant::now();
    let unique = plan.sweep_full(&UNIQUE, &BANDS)?;
    let unique_ns = start.elapsed().as_nanos();
    let start = Instant::now();
    let full = plan.sweep_full(&OFFSETS, &BANDS)?;
    let sweep_ns = start.elapsed().as_nanos();
    for h in &hot {
        for m in [&h.s, &h.t, &h.s0, &h.t0] {
            matrix(bits, m);
        }
    }
    for p in unique.iter().chain(&full) {
        point_bits(bits, p);
    }
    if !verify {
        return Ok([hot_ns, unique_ns, sweep_ns]);
    }
    if mixer {
        close(hot[0].s[1][0], Z::new(-0.75 * 2. * PUMP.abs().powi(2), 0.));
        close(hot[0].t[1][0], PUMP * PUMP * (-0.75));
        close(hot[2].s[1][0], hot[0].t[1][0]);
    } else {
        let cold = c.port_sweep(&[F0], &Backend::Sparse)?;
        close(hot[0].s[0][1], hot[0].s[1][0]);
        close(hot[0].hot_s22(0.37)?, cold[0].s[1][1]);
    }
    let rows = [5, 0, 3];
    let sparse = plan.sweep_rows(&OFFSETS, &BANDS, &rows)?;
    let pairs = plan.sweep(&OFFSETS)?;
    for (i, &hz) in OFFSETS.iter().enumerate() {
        let p = &full[i];
        let mut reference = Vec::new();
        point_bits(&mut reference, &c.hb_sp_full(&hb, hz, &BANDS)?);
        let mut actual = Vec::new();
        point_bits(&mut actual, p);
        assert_eq!(actual, reference);
        point_bits(bits, &sparse[i]);
        bits.extend([pairs[i].signal_hz, pairs[i].image_hz].map(f64::to_bits));
        matrix(bits, &pairs[i].s);
        for (&idx, row) in rows.iter().zip(&sparse[i].s) {
            for (&a, &b) in row.iter().zip(&p.s[idx]) {
                close(a, b);
            }
        }
        for (r, row) in pairs[i].s.iter().enumerate() {
            for (j, &z) in row.iter().enumerate() {
                close(z, p.s[r][j]);
            }
        }
        if mixer {
            close(p.s[1][2], hot[0].t[1][0]);
        } else {
            let cold = c.port_sweep(
                &BANDS.map(|m| f64::from(m).mul_add(F0, hz).abs()),
                &Backend::Sparse,
            )?;
            for (j, band) in p.bands.iter().enumerate() {
                let r = 2 * j;
                close(p.s[r + 1][r], p.s[r][r + 1]);
                for a in 0..2 {
                    for b in 0..2 {
                        let s = cold[j].s[a][b];
                        close(p.s[r + a][r + b], if band.m < 0 { s.conj() } else { s });
                    }
                }
            }
        }
    }
    Ok([hot_ns, unique_ns, sweep_ns])
}

fn regression(workers: usize) -> Result<Vec<u64>> {
    let mut bits = Vec::new();
    for k in [3, 31] {
        ppv(workers, k, &mut bits)?;
    }
    for mixer in [false, true] {
        ports(workers, mixer, &mut bits, true)?;
    }
    Ok(bits)
}

#[test]
fn ppv_and_hot_port_physics_and_zero_ulp() -> Result<()> {
    let reference = regression(1)?;
    for workers in [4, 8] {
        let actual = regression(workers)?;
        assert_eq!(reference.len(), actual.len());
        for (i, (a, b)) in reference.iter().zip(actual).enumerate() {
            assert_eq!(*a, b, "{workers}T word {i}");
        }
    }
    let (singular, orbit) = oscillator(1, 3, true)?;
    let err = singular.hb_auto_adjoint(&orbit).unwrap_err();
    assert!(err.to_string().contains("transverse Floquet"), "{err}");
    let (osc, mut cycle) = oscillator(1, 3, false)?;
    let (c, mut hb) = driven(1, false)?;
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let plan = c.hb_sp_plan(&hb)?;
    assert!(b.rf_port(p, GROUND, f64::from_bits(1), 0.).is_err());
    assert!(c.hb_hot_ports(&hb, 1, Z::default()).is_err());
    assert!(c.hb_hot_ports(&hb, 1, Z::new(f64::NAN, 1.)).is_err());
    for invalid in [0., -0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(b.rf_port(p, GROUND, invalid, 0.).is_err());
        assert!(c.hb_sp(&hb, invalid).is_err());
        assert!(plan.sweep(&[1e6, invalid]).is_err());
        assert!(plan.sweep_rows(&[invalid], &BANDS, &[1]).is_err());
        hb.frequency_hz = invalid;
        cycle.frequency_hz = invalid;
        assert!(c.hb_sp(&hb, 1e6).is_err());
        assert!(c.hb_sp_plan(&hb).is_err());
        assert!(c.hb_hot_ports(&hb, 1, PUMP).is_err());
        assert!(osc.hb_auto_adjoint(&cycle).is_err());
        hb.frequency_hz = F0;
    }
    cycle.frequency_hz = W / TAU;
    cycle.harmonics[1].fill(Z::default());
    assert!(osc.hb_auto_adjoint(&cycle).is_err());
    // An exact negative shunt cancels the matched port at every frequency.
    // Keep a driven row so both analyses reach numeric factorization.
    let q = b.node("drive");
    b.resistor(q, GROUND, 1.);
    b.current(
        GROUND,
        q,
        Source::Analytic(AnalyticWaveform::parse("sin", &[0., 1., F0], 1e-12, 1.)?),
    );
    b.rf_port(p, GROUND, 1., 0.)?;
    b.vccs(p, GROUND, p, GROUND, -1.);
    let c = b.build()?;
    let zero = HarmonicBalance {
        frequency_hz: F0,
        harmonics: vec![vec![Z::default(); 2], vec![Z::default(), Z::new(0., -0.5)]],
        fft_size: 16,
    };
    for err in [
        c.hb_sp(&zero, 1e6).unwrap_err(),
        c.hb_hot_ports(&zero, 1, PUMP).unwrap_err(),
    ] {
        assert!(err.to_string().contains("singular"), "{err}");
    }
    Ok(())
}

const RUNS: usize = 5;

type Times = [u128; 4];

fn sample(exe: &Path, workers: usize) -> (Times, String) {
    let output = Command::new(exe)
        .args([
            "--ignored",
            "--exact",
            "paired_release_benchmark",
            "--nocapture",
        ])
        .env("HB_PPV_SAMPLE", workers.to_string())
        .output()
        .unwrap();
    let text = String::from_utf8(output.stdout).unwrap();
    assert!(
        output.status.success(),
        "{text}\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let (ns, words) = text
        .split_once("HB_TIMES ")
        .unwrap()
        .1
        .split_once(" HB_WORDS ")
        .unwrap();
    let times: Vec<_> = ns.split_whitespace().map(|s| s.parse().unwrap()).collect();
    (
        times.try_into().unwrap(),
        words.lines().next().unwrap().to_owned(),
    )
}

#[test]
#[ignore = "paired release benchmark with HB_BASELINE"]
fn paired_release_benchmark() -> Result<()> {
    if let Ok(workers) = std::env::var("HB_PPV_SAMPLE") {
        let workers = workers.parse().unwrap();
        let mut total = [0; 4];
        let mut reference = None;
        for i in 0..=RUNS {
            let mut bits = Vec::new();
            let adj = ppv(workers, 31, &mut bits)?;
            let [hot, unique, sweep] = ports(workers, true, &mut bits, false)?;
            assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
            if i != 0 {
                for (sum, t) in total.iter_mut().zip([adj, hot, unique, sweep]) {
                    *sum += t;
                }
            }
        }
        let [a, b, c, d] = total;
        let mut words = reference.unwrap();
        words.extend(regression(workers)?);
        println!("HB_TIMES {a} {b} {c} {d} HB_WORDS {words:x?}");
        return Ok(());
    }
    let base = std::env::var_os("HB_BASELINE");
    let candidate = std::env::current_exe().unwrap();
    let mut reference = None;
    for workers in [1, 4, 8] {
        let Some(base) = &base else {
            let (times, words) = sample(&candidate, workers);
            assert_eq!(reference.get_or_insert_with(|| words.clone()), &words);
            println!(
                "{workers}T {RUNS} calls, PPV, hot, unique and repeated sweeps (ns) {times:?}"
            );
            continue;
        };
        let mut pairs = Vec::new();
        for i in 0..7 {
            let mut order = [Path::new(base), &candidate];
            if i % 2 == 1 {
                order.reverse();
            }
            let mut runs = order.map(|exe| sample(exe, workers));
            if i % 2 == 1 {
                runs.reverse();
            }
            let [(a, x), (b, y)] = runs;
            assert_eq!(x, y, "{workers}T baseline vs candidate");
            assert_eq!(reference.get_or_insert(x), &y, "{workers}T vs 1T");
            pairs.push((a, b));
        }
        for (j, label) in [
            "PPV",
            "hb_hot_ports",
            "sweep_full unique",
            "sweep_full repeated",
        ]
        .iter()
        .enumerate()
        {
            let ratio = |(a, b): &(Times, Times)| a[j] as f64 / b[j] as f64;
            pairs.sort_by(|x, y| ratio(x).total_cmp(&ratio(y)));
            let pair = &pairs[pairs.len() / 2];
            println!(
                "{label} {workers}T {RUNS} calls, median of 7 pairs {:.6} ms -> {:.6} ms ({:.4}x)",
                pair.0[j] as f64 / 1e6,
                pair.1[j] as f64 / 1e6,
                ratio(pair)
            );
        }
    }
    Ok(())
}
