//! Build this test on 405dff43 with --release --no-run and save the executable.
//! Set PASSIVE_BASELINE to its path for full same-host comparison, then run
//! flock -x /tmp/zams-bench.lock cargo test --offline --locked --release -p zams-solve \
//! --test v0490_analysis_suite -- v0490_passive_passivity_linalg_turbo:: --ignored --nocapture
//! Compare the actual words locally since hypot rounding varies between libms.

use std::{f64::consts::PI, path::Path, process::Command, time::Instant};
use zams_solve::{
    passive::{clip_scattering, scattering_sigma_max, Mode, PassiveModel},
    CircuitBuilder, Complex64 as C, Result, GROUND,
};

fn record(bits: &mut Vec<u64>, values: &[C]) {
    bits.extend(values.iter().flat_map(|z| [z.re.to_bits(), z.im.to_bits()]));
}

fn mode(pole: f64, residue: &[f64]) -> Mode {
    Mode {
        pole: C::new(-pole, 0.),
        residue: residue.iter().map(|&r| C::new(r, 0.)).collect(),
    }
}

// A cyclic through connection with a band-pass peak of 9g/11 at sqrt(10).
// The DC null must survive the residue perturbations.
fn bandpass(n: usize, g: f64) -> Result<PassiveModel> {
    let path: Vec<_> = (0..n * n)
        .map(|k| g * f64::from(k % n == (k / n + 1) % n))
        .collect();
    PassiveModel::from_modes(
        vec![0.; n],
        vec![0.; n * n],
        vec![
            mode(1., &path.iter().map(|x| -x).collect::<Vec<_>>()),
            mode(10., &path),
        ],
    )
}

fn passivity(case: usize) -> Result<Vec<u64>> {
    let mut bits = vec![];
    let n = 1 + case % 4;
    let g = if case < 4 { 0.75 } else { 1.5 };
    let model = bandpass(n, g)?;
    let scale = model.passivity_scale();
    if case < 4 {
        assert_eq!(scale, 1.);
    } else {
        assert!(scale > 0. && scale < 1.);
    }
    bits.push(scale.to_bits());
    for w in [0., 0.1, 1., 10_f64.sqrt(), 10., 100.] {
        let h = model.scattering(w / (2. * PI));
        let gain = scattering_sigma_max(n, &h)?;
        assert!(gain <= 1. + 1e-12);
        if w == 0. || case < 4 {
            let exact = 9. * w * g / (1. + w * w).sqrt() / (100. + w * w).sqrt();
            assert!((gain - exact).abs() < 1e-12);
        }
        record(&mut bits, &h);
        bits.push(gain.to_bits());
    }
    // Both the reciprocal reduction and the full Hamiltonian. For each
    // orthogonal channel |d + r/(1+jw)| = 1 at w² = ((d+r)²-1)/(1-d²).
    let rate = (case + 1) as f64;
    let (d, r) = if case.is_multiple_of(2) {
        (0.25, 2.)
    } else {
        (0.125, 1.5)
    };
    let cuts = PassiveModel::unit_gain_crossings(
        2,
        vec![0., 0.25, d, 0.],
        vec![mode(rate, &[0., 2., r, 0.])],
        128,
    )?;
    for (a, b) in [(0.25, 2.), (d, r)] {
        let want = rate * (((a + b).powi(2) - 1.) / (1. - a * a)).sqrt();
        assert!(cuts.iter().any(|w| (w - want).abs() < 1e-11), "{cuts:?}");
    }
    bits.push(cuts.len() as u64);
    bits.extend(cuts.into_iter().map(f64::to_bits));

    // Nearly dependent complex columns, checked against the two Gram roots.
    let x = C::new(0.5, 0.25);
    let y = C::new(0.125, -0.75);
    let mut h = [x, x, y, y + C::new(rate * 1e-14, 0.)];
    let trace: f64 = h.iter().map(|z| z.re * z.re + z.im * z.im).sum();
    let det = (h[0] * h[3] - h[1] * h[2]).abs().powi(2);
    let exact = ((trace + (trace * trace - 4. * det).sqrt()) * 0.5).sqrt();
    let gain = scattering_sigma_max(2, &h)?;
    assert!((gain - exact).abs() < 1e-12);
    clip_scattering(&mut h, 2)?;
    assert!((scattering_sigma_max(2, &h)? - 1.).abs() < 1e-12);
    bits.push(gain.to_bits());
    record(&mut bits, &h);
    if case == 7 {
        bits.extend(dense_crossings()?);
    }
    Ok(bits)
}

// Two orthogonal reflections mix independent channels with four common
// poles. Check each contact of the 64-state Hamiltonian in the modal basis.
fn dense_crossings() -> Result<Vec<u64>> {
    let gains = std::array::from_fn::<_, 8, _>(|i| 1.125 + i as f64 / 8.);
    let sign = |i: usize| if i.is_multiple_of(2) { 1. } else { -1. };
    let mut residue = vec![0.; 64];
    for (k, entry) in residue.iter_mut().enumerate() {
        for (j, g) in gains.iter().enumerate() {
            let left = f64::from(k / 8 == j) - 0.25;
            let right = f64::from(j == k % 8) - 0.25 * sign(j) * sign(k % 8);
            *entry += 0.25 * left * g * right;
        }
    }
    let rates = [1., 2., 4., 8.];
    let modes = rates.map(|p| mode(p, &residue)).to_vec();
    let cuts = PassiveModel::unit_gain_crossings(8, vec![0.; 64], modes, 128)?;
    assert_eq!(cuts.len(), gains.len());
    for (&w, g) in cuts.iter().zip(gains) {
        let h = rates.iter().fold(C::default(), |h, &p| {
            h + C::new(0.25 * g * p, 0.) / C::new(p, w)
        });
        assert!((h.abs() - 1.).abs() < 1e-11, "{g} at {w}");
    }
    Ok(cuts.into_iter().map(f64::to_bits).collect())
}

// Unit RC ladder with a unit shunt at each node and grounded ends.
// G is tridiagonal (-1,3,-1). The shifted inverse passed to QR is dense.
fn eigen(n: usize, workers: usize) -> Result<Vec<u64>> {
    let mut b = CircuitBuilder::new();
    let mut last = GROUND;
    for _ in 0..n {
        let node = b.private_node();
        b.resistor(last, node, 1.);
        b.resistor(node, GROUND, 1.);
        b.capacitor(node, GROUND, 1.);
        last = node;
    }
    b.resistor(last, GROUND, 1.);
    let roots = b
        .build()?
        .pole_zero_with_workers(None, (last, GROUND), workers)?
        .poles;
    assert_eq!(roots.len(), n);
    for (i, &z) in roots.iter().rev().enumerate() {
        let want = -3. + 2. * (PI * (i + 1) as f64 / (n + 1) as f64).cos();
        assert!((z - C::new(want, 0.)).abs() < 1e-11, "{z:?} vs {want}");
    }
    let mut bits = vec![];
    record(&mut bits, &roots);
    Ok(bits)
}

fn regression(workers: usize) -> Result<Vec<u64>> {
    // Model construction is serial. Partition eight independent models and
    // collect in case order, then use the solver's workers for the pencil.
    let mut cases = vec![vec![]; 8];
    std::thread::scope(|scope| {
        for (i, chunk) in cases.chunks_mut(8 / workers).enumerate() {
            scope.spawn(move || {
                for (j, dst) in chunk.iter_mut().enumerate() {
                    *dst = passivity(i * (8 / workers) + j).unwrap();
                }
            });
        }
    });
    let mut words = cases.concat();
    words.extend(eigen(48, workers)?);
    Ok(words)
}

#[test]
fn physical_accuracy_and_zero_ulp() -> Result<()> {
    assert!(PassiveModel::from_modes(vec![], vec![], vec![]).is_err());
    assert!(clip_scattering(&mut [], 0).is_err());
    assert!(PassiveModel::unit_gain_crossings(1, vec![1.], vec![], 0)?.is_empty());
    let static_model = PassiveModel::from_modes(vec![0.], vec![1.], vec![])?;
    assert_eq!(static_model.passivity_scale(), 1.);
    assert_eq!(static_model.scattering(1e9), [C::new(1., 0.)]);
    for v in [f64::INFINITY, f64::NAN] {
        assert!(clip_scattering(&mut [C::new(v, 0.)], 1).is_err());
        assert!(PassiveModel::from_modes(vec![0.], vec![0.], vec![mode(1., &[v])]).is_err());
    }
    assert!(
        PassiveModel::unit_gain_crossings(1, vec![1. - 1e-14], vec![mode(1., &[1.])], 128).is_err()
    );
    let reference = regression(1)?;
    for workers in [4, 8] {
        assert_eq!(reference, regression(workers)?, "{workers}T");
    }
    if let Some(base) = std::env::var_os("PASSIVE_BASELINE") {
        assert_eq!(
            sample(Path::new(&base), "regression").1,
            format!("{reference:x?}")
        );
    }
    Ok(())
}

fn batch() -> Result<([u128; 2], Vec<u64>)> {
    let mut bits = vec![];
    let start = Instant::now();
    for _ in 0..8 {
        for i in 4..8 {
            bits.extend(passivity(i)?);
        }
    }
    let pass = start.elapsed().as_nanos();
    let start = Instant::now();
    bits.extend(eigen(128, 1)?);
    Ok(([pass, start.elapsed().as_nanos()], bits))
}

fn sample(exe: &Path, case: &str) -> ([u128; 2], String) {
    let output = Command::new(exe)
        .args(["--ignored", "--exact", "paired_release", "--nocapture"])
        .arg("v0490_passive_passivity_linalg_turbo::paired_release")
        .env("PASSIVE_SAMPLE", case)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let out = String::from_utf8(output.stdout).unwrap();
    let row = out
        .split_once("PASSIVE_WORDS ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap();
    let mut fields = row.splitn(3, ' ');
    let times = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
    (times, fields.next().unwrap().to_owned())
}

#[test]
#[ignore = "paired release benchmark under flock -x /tmp/zams-bench.lock"]
fn paired_release() -> Result<()> {
    if let Ok(case) = std::env::var("PASSIVE_SAMPLE") {
        let ([p, e], bits) = if case == "regression" {
            ([0, 0], regression(1)?)
        } else {
            let _warm = batch()?;
            batch()?
        };
        println!("PASSIVE_WORDS {p} {e} {bits:x?}");
        return Ok(());
    }
    let current = std::env::current_exe().unwrap();
    let base =
        std::env::var_os("PASSIVE_BASELINE").expect("path to the 405dff43 release test executable");
    let base = Path::new(&base);
    let mut pairs = [vec![], vec![]];
    for i in 0..7 {
        let run = |exe| sample(exe, "bench");
        let ((before, a), (after, b)) = if i % 2 == 0 {
            (run(base), run(&current))
        } else {
            let new = run(&current);
            (run(base), new)
        };
        assert_eq!(a, b, "paired release outputs");
        for j in 0..2 {
            pairs[j].push((before[j], after[j], before[j] as f64 / after[j] as f64));
        }
    }
    for (name, mut samples) in ["passivity", "eigensolve"].into_iter().zip(pairs) {
        samples.sort_by(|x, y| x.2.total_cmp(&y.2));
        let (old, new, speedup) = samples[3];
        println!(
            "{name} median pair of 7, baseline {:.6} ms, optimized {:.6} ms, {speedup:.3}×",
            old as f64 / 1e6,
            new as f64 / 1e6
        );
    }
    Ok(())
}
