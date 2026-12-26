//! Build with `cargo test --release -p zams-solve --test v0490_passive_fit_step_turbo --no-run`
//! on 405dff43 first and save its executable. Set PASSIVE_BASELINE to that
//! executable to compare every output word locally. Run the new executable
//! with --ignored --nocapture for alternating paired timings.
use std::{env, f64::consts::TAU, path::Path, process::Command, thread, time::Instant};
use zams_solve::{
    passive::{
        step::{Mode as StepMode, StepKernel},
        Mode, PassiveModel,
    },
    Complex64 as C, Result,
};

struct Fixture {
    truth: PassiveModel,
    hz: Vec<f64>,
    samples: Vec<C>,
}

impl Fixture {
    // A weakly coupled multiport with off-grid resonances and unequal flight times.
    fn new(n: usize, points: usize, pairs: usize, case: usize) -> Result<Self> {
        let delays = (0..n).map(|i| (i + case + 1) as f64 * 2.3e-12).collect();
        let direct = (0..n * n)
            .map(|k| if k / n == k % n { 0.06 } else { -0.003 })
            .collect();
        let modes = (0..=pairs)
            .map(|j| {
                let f = TAU * (j as f64 + 0.27) * 3.2e9;
                let pole = if j == 0 {
                    C::new(-f, 0.)
                } else {
                    C::new(-0.09 * f, f)
                };
                let residue = (0..n * n)
                    .map(|k| {
                        let x = ((j + 1) * (k + case + 1)) as f64;
                        C::new(0.014 * x.cos(), if j == 0 { 0. } else { 0.008 * x.sin() })
                    })
                    .collect();
                Mode { pole, residue }
            })
            .collect();
        let truth = PassiveModel::from_modes(delays, direct, modes)?;
        let hz: Vec<_> = (0..points)
            .map(|i| 20e9 * i as f64 / (points - 1) as f64)
            .collect();
        let samples = hz.iter().flat_map(|&f| truth.scattering(f)).collect();
        Ok(Self { truth, hz, samples })
    }

    fn fit(&self, order: usize) -> Result<PassiveModel> {
        PassiveModel::fit(
            self.truth.ports(),
            &self.hz,
            &self.samples,
            order,
            Some(self.truth.delays()),
        )
    }
}

fn responses(model: &PassiveModel, count: usize) -> Result<Vec<f64>> {
    let n = model.ports();
    let ui = 37e-12;
    let times: Vec<_> = (0..count).map(|i| i as f64 * 1.1e-12).collect();
    let mut values = Vec::with_capacity(n * n * (4 * count + 2));
    for k in 0..n * n {
        let kernel = model.step_kernel(k / n, k % n)?;
        values.extend([kernel.delay(), kernel.dc_gain()]);
        values.extend(kernel.evaluate(&times)?);
        values.extend(kernel.sbr(ui, count)?);
        for &t in &times {
            values.extend([kernel.ramp(t, 12e-12)?, kernel.pulse(t, ui)?]);
        }
    }
    Ok(values)
}

fn spectrum(model: &PassiveModel, hz: &[f64]) -> Vec<f64> {
    let mut values = vec![model.passivity_scale(), model.pole_count() as f64];
    values.extend(model.delays());
    for &f in hz {
        values.extend(model.scattering(f).into_iter().flat_map(|z| [z.re, z.im]));
    }
    values
}

fn close(got: f64, expected: f64) {
    assert!((got - expected).abs() < 1e-10, "{got} vs {expected}");
}

fn case_words(case: usize) -> Result<Vec<u64>> {
    let pairs = 1 + case % 3;
    let mut fixture = Fixture::new(3, 65, pairs, case)?;
    let fit = fixture.fit(2 * pairs + 1)?;
    let off_grid: Vec<_> = fixture.hz.iter().map(|f| f + 93e6).collect();
    let mut values = spectrum(&fit, &off_grid);
    for (&got, expected) in values.iter().zip(spectrum(&fixture.truth, &off_grid)) {
        close(got, expected);
    }
    let trace = responses(&fit, 67)?;
    for (&got, expected) in trace.iter().zip(responses(&fixture.truth, 67)?) {
        close(got, expected);
    }
    values.extend(trace);
    // Exercise phase extrapolation, pole-free fitting and the zero-delay fallback.
    if case == 7 {
        // Different missing increments must not share a tail factorization.
        fixture.samples[44 * 9 + 1] = C::default();
        fixture.samples[53 * 9 + 2] = C::default();
    }
    for order in [0, 3] {
        let model = PassiveModel::fit(3, &fixture.hz, &fixture.samples, order, None)?;
        values.extend(spectrum(&model, &off_grid));
    }
    // The first probe fits the seed pole exactly. The next one forces the
    // denominator solve to include that deferred probe in original order.
    let mixed: Vec<_> = fixture
        .hz
        .iter()
        .flat_map(|&f| {
            let rc = |corner| C::new(0.1, 0.) / C::new(1., f / corner);
            [rc(fixture.hz[1]), rc(2e9), rc(7e9), C::default()]
        })
        .collect();
    let model = PassiveModel::fit(2, &fixture.hz, &mixed, 1, Some(&[0., 0.]))?;
    values.extend(spectrum(&model, &off_grid));
    let kernel = fit.step_kernel(1, 0)?;
    // Include non-binary spacing where (k*ui)-ui differs from (k-1)*ui.
    for ui in [37e-12, 2.0_f64.powi(-35)] {
        for (i, y) in kernel.sbr(ui, 128)?.into_iter().enumerate() {
            let t = i as f64 * ui;
            let scalar = kernel.step(t)? - kernel.step(t - ui)?;
            assert_eq!(y.to_bits(), scalar.to_bits());
        }
    }
    let (t, y) = kernel.bit_peak(37e-12, 12e-12)?;
    values.extend([t, y, kernel.bit_tail(t + 1e-9, 37e-12, 12e-12)]);
    Ok(values.into_iter().map(f64::to_bits).collect())
}

#[test]
fn analytic_rc_and_fit_edges() -> Result<()> {
    let hz: Vec<_> = (0..=64).map(|i| i as f64 * 1e8).collect();
    let response = |f| C::new(0.5, 0.) / C::new(1., f / 8e8);
    let samples: Vec<_> = hz
        .iter()
        .flat_map(|&f| [C::new(0.125, 0.), response(f), response(f), C::default()])
        .collect();
    let rc = PassiveModel::fit(2, &hz, &samples, 1, Some(&[0., 0.]))?;
    let k = rc.step_kernel(1, 0)?;
    let tau = 1. / (TAU * 8e8);
    let step = |t: f64| {
        if t < 0. {
            0.
        } else {
            -0.5 * (-t / tau).exp_m1()
        }
    };
    let integral = |t: f64| 0.5 * t.max(0.) - tau * step(t);
    let rise = 0.7 * tau;
    for scale in [-0.5, 0., 0.001, 0.49, 0.5, 0.51, 0.7, 1.2, 4., 25.] {
        let t = scale * tau;
        close(k.step(t)?, step(t));
        close(k.ramp(t, rise)?, (integral(t) - integral(t - rise)) / rise);
        close(k.pulse(t, rise)?, step(t) - step(t - rise));
        assert_eq!(k.ramp(t, 0.)?.to_bits(), k.step(t)?.to_bits());
    }
    for f in [0., 0.33e8, 8e8, 1.25e9, 7.9e9] {
        close((rc.scattering(f)[2] - response(f)).abs(), 0.);
    }
    for band in [&hz[..], &hz[1..3], &hz[1..]] {
        for gain in [0., 0.375] {
            let flat = vec![C::new(gain, 0.); band.len()];
            for order in [0, 2] {
                let fit = PassiveModel::fit(1, band, &flat, order, None)?;
                assert_eq!(fit.pole_count(), order);
                close(fit.step_kernel(0, 0)?.step(1e-9)?, gain);
                close(fit.scattering(2e9)[0].re, gain);
            }
        }
    }
    for grid in [&[][..], &[0.], &[0., 0.], &[1., 0.], &[0., f64::INFINITY]] {
        assert!(PassiveModel::fit(1, grid, &vec![C::default(); grid.len()], 0, None).is_err());
    }
    let fit = |z, order| PassiveModel::fit(1, &hz[..2], &[C::default(), z], order, None);
    assert!(fit(C::default(), usize::MAX).is_err());
    for z in [C::new(0., f64::NAN), C::new(f64::INFINITY, 0.)] {
        assert!(fit(z, 0).is_err());
        assert!(fit(z, 1).is_err());
    }
    assert!(PassiveModel::fit(1, &hz[..2], &samples[..2], 1, Some(&[1e308])).is_err());
    Ok(())
}

#[test]
fn settled_step_matches_direct_division() -> Result<()> {
    // The imaginary numerator can still matter for an extremely high-Q pair.
    for b in [3., 2.0_f64.powi(32), 2.0_f64.powi(128)] {
        let mode = StepMode::ConjugatePair {
            pole: C::new(-1., b),
            residue: C::new(1., 0.),
        };
        let k = StepKernel::new(vec![mode], 0., 0.)?;
        for t in [
            64.0_f64.next_down(),
            64.,
            64.0_f64.next_up(),
            65.,
            128.,
            800.,
        ] {
            let t = std::hint::black_box(t);
            let (s, c) = (b * t).sin_cos();
            let e = (-t).exp();
            let r = -1. / b;
            let re = ((e * c - 1.) * r + e * s) / (b - r);
            assert_eq!(k.step(t)?.to_bits(), (2. * re).to_bits());
        }
    }
    Ok(())
}

#[test]
fn constant_and_invalid_time_grids() -> Result<()> {
    let gain = StepKernel::new(vec![], 0.5, 1.)?;
    assert_eq!(gain.evaluate(&[-1., 0., 1., 2.])?, [0., 0., 0.5, 0.5]);
    assert_eq!(gain.ramp(1.25, 0.5)?, 0.25);
    assert_eq!(gain.bit_peak(1., 0.5)?, (1.75, 0.5));
    for d in [0., -0.5] {
        assert_eq!(StepKernel::new(vec![], d, 1.)?.bit_peak(1., 0.)?, (1., 0.));
        let (t, y) = StepKernel::new(vec![], d, -0.)?.bit_peak(1., 0.)?;
        assert_eq!([t.to_bits(), y.to_bits()], [0, 0]);
    }
    assert!(gain.sbr(1., 0)?.is_empty());
    assert!(gain.evaluate(&[])?.is_empty());
    assert!(gain.sbr(f64::MAX, 3).is_err());
    assert!(gain.sbr(1., usize::MAX).is_err());
    for dt in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(gain.evaluate(&[0., dt]).is_err());
        assert!(gain.sbr(dt, 8).is_err());
        assert!(gain.pulse(2., dt).is_err());
        assert!(gain.bit_peak(dt, 0.).is_err());
        assert!(gain.bit_tail(3., dt, 0.).is_infinite());
        if dt != 0. {
            assert!(gain.ramp(2., dt).is_err());
            assert!(gain.bit_peak(1., dt).is_err());
        }
    }
    for pole in [0., 1., f64::NAN, f64::NEG_INFINITY] {
        assert!(StepKernel::new(vec![StepMode::Real { pole, residue: 1. }], 0., 0.).is_err());
    }
    let huge = StepKernel::new(
        vec![StepMode::Real {
            pole: -1.,
            residue: f64::MAX,
        }],
        f64::MAX,
        0.,
    )?;
    assert!(huge.step(1.).is_err());
    assert!(huge.ramp(2., 1.).is_err());
    Ok(())
}

// The public fit and step APIs are serial. Schedule the same eight independent
// fittings on scoped workers and collect all vectors in input order.
fn run(workers: usize) -> Vec<u64> {
    thread::scope(|s| {
        let tasks: Vec<_> = (0..workers)
            .map(|worker| {
                s.spawn(move || {
                    (worker * 8 / workers..(worker + 1) * 8 / workers)
                        .flat_map(|case| case_words(case).unwrap())
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        tasks.into_iter().flat_map(|t| t.join().unwrap()).collect()
    })
}

fn child(exe: &Path, test: &str, ignored: bool) -> String {
    let mut cmd = Command::new(exe);
    cmd.args(["--exact", test, "--nocapture"])
        .env_remove("PASSIVE_BASELINE")
        .env("PASSIVE_CHILD", "1");
    if ignored {
        cmd.arg("--ignored");
    }
    let out = cmd.output().unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout)
        .unwrap()
        .split_once("PASSIVE_RESULT ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap()
        .to_owned()
}

#[test]
fn passive_fit_step_zero_ulp() {
    let reference = run(1);
    for workers in [4, 8] {
        let actual = run(workers);
        assert_eq!(reference.len(), actual.len());
        for (i, (&a, b)) in reference.iter().zip(actual).enumerate() {
            assert_eq!(a, b, "1T vs {workers}T at word {i}");
        }
    }
    if env::var_os("PASSIVE_CHILD").is_some() {
        println!("PASSIVE_RESULT {reference:x?}");
    } else if let Some(base) = env::var_os("PASSIVE_BASELINE") {
        let expected = child(Path::new(&base), "passive_fit_step_zero_ulp", false);
        assert!(expected == format!("{reference:x?}"), "release mismatch");
    }
}

fn measure() -> Result<[u128; 3]> {
    let fixture = Fixture::new(8, 385, 5, 0)?;
    let now = Instant::now();
    let fit = fixture.fit(11)?;
    let fit_ns = now.elapsed().as_nanos();
    let now = Instant::now();
    let mut trace = responses(&fit, 1024)?;
    let step_ns = now.elapsed().as_nanos();
    trace.extend(spectrum(&fit, &fixture.hz));
    let hash = trace.iter().fold(0xcbf29ce484222325_u64, |h, x| {
        (h ^ x.to_bits()).wrapping_mul(0x100000001b3)
    });
    Ok([fit_ns, step_ns, hash.into()])
}

#[test]
#[ignore = "paired release timings on the same host"]
fn paired_passive_fit_step() -> Result<()> {
    if env::var_os("PASSIVE_CHILD").is_some() {
        let [fit, step, hash] = measure()?;
        println!("PASSIVE_RESULT {fit} {step} {hash}");
        return Ok(());
    }
    let Some(base) = env::var_os("PASSIVE_BASELINE") else {
        println!("standalone [fit ns, step ns, checksum] {:?}", measure()?);
        return Ok(());
    };
    let current = env::current_exe().unwrap();
    let sample = |path: &Path| -> [u128; 3] {
        child(path, "paired_passive_fit_step", true)
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap()
    };
    let mut pairs = Vec::new();
    for i in 0..7 {
        let (old, new) = if i % 2 == 0 {
            (sample(Path::new(&base)), sample(&current))
        } else {
            let new = sample(&current);
            (sample(Path::new(&base)), new)
        };
        assert_eq!(old[2], new[2]);
        pairs.push((old, new));
    }
    for (j, name) in ["fit", "step"].into_iter().enumerate() {
        let mut old = pairs.iter().map(|p| p.0[j]).collect::<Vec<_>>();
        let mut new = pairs.iter().map(|p| p.1[j]).collect::<Vec<_>>();
        old.sort_unstable();
        new.sort_unstable();
        let (a, b) = (old[3] as f64 * 1e-6, new[3] as f64 * 1e-6);
        println!(
            "{name} median of 7 pairs: baseline {a:.6} ms, candidate {b:.6} ms, {:.3}×",
            a / b
        );
    }
    Ok(())
}
