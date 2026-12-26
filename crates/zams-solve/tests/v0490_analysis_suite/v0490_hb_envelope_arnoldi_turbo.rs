//! Compile this target with --release --no-run on 405dff43 and save the test
//! executable before rebuilding. Set RF_BASELINE to its path. Run the pair via
//! flock -x /tmp/zams-bench.lock cargo test --offline --locked --release \
//! -p zams-solve --test v0490_analysis_suite -- v0490_hb_envelope_arnoldi_turbo:: --ignored --nocapture
//! Word comparisons are local to the host and include signed zeros.
use std::{
    f64::consts::TAU,
    path::Path,
    process::Command,
    time::{Duration, Instant},
};
use zams_solve::{
    floquet::{Boundary, ForcedOrbit, PeriodicOrbit, Shooting, WarmStart},
    AnalyticWaveform, CircuitBuilder, Complex64 as Z, Config, Method, NonlinearCapacitor,
    PulseWaveform, QpLattice, Simulator, Source, GROUND,
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
const F: f64 = 1_048_576.;
const DT: f64 = 2. / F;
const SHOOTING: Shooting = Shooting {
    period: 1.,
    max_newton: 4,
    atol: 1e-12,
    rtol: 1e-10,
};

fn sine(dc: f64, hz: f64) -> Result<Source> {
    Ok(Source::Analytic(AnalyticWaveform::parse(
        "sin",
        &[dc, 1., hz],
        DT / 128.,
        DT,
    )?))
}

fn close(z: Z, expected: Z) {
    assert!((z - expected).abs() < 1e-10, "{z:?} vs {expected:?}");
}

fn record(words: &mut Vec<u64>, values: &[Z]) {
    words.extend(values.iter().flat_map(|z| [z.re.to_bits(), z.im.to_bits()]));
}

// Independently solve the positive-frequency BDF2 equation of a parallel
// RC and check the rectified charge of a voltage-driven cubic capacitor.
fn envelope(workers: usize, large: bool, words: &mut Vec<u64>) -> Result<Duration> {
    let mut time = Duration::ZERO;
    for nonlinear in [false, true] {
        let mut b = CircuitBuilder::new();
        let v = b.node("rf");
        let cap = DT / 8.;
        let cubic = DT / 32.;
        let probe = if nonlinear {
            b.nonlinear_capacitor(NonlinearCapacitor::new(v, GROUND, cap, cubic));
            b.voltage(v, GROUND, sine(2., F)?)
        } else {
            b.current(GROUND, v, sine(0., F)?);
            b.resistor(v, GROUND, 1.);
            b.capacitor(v, GROUND, cap);
            v
        };
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let repeats = match (large, nonlinear) {
            (false, _) => 1,
            (true, false) => 24,
            (true, true) => 3,
        };
        let gains = [0.25, 0.5, 1., 0.75, -0.5, 0., 0., 0.125].repeat(repeats);
        let start = Instant::now();
        let (frames, work) = c.hb_envelope_with_work(F, 3, DT, &gains)?;
        time += start.elapsed();
        assert_eq!(frames.len(), gains.len());
        assert_eq!(work.outer_steps, gains.len() - 1);
        words.extend(
            [work.outer_steps, work.rejected_steps, work.hb_linear_solves].map(|n| n as u64),
        );
        let beta = cap / (2. * DT);
        let admittance = Z::new(1., TAU * F * cap);
        let mut previous = Z::new(0., -0.5 * gains[0]) / admittance;
        let mut older = previous;
        for (i, frame) in frames.iter().enumerate() {
            if nonlinear {
                // DC component of (2 + A sin(phi))^3 = 8 + 3 A².
                let q = |lag| 3. * cubic * gains[i.saturating_sub(lag)].powi(2);
                let current = -(3. * q(0) - 4. * q(1) + q(2)) / (2. * DT);
                close(frame.harmonics[0][probe.0], Z::new(current, 0.));
            } else {
                let rhs = Z::new(0., -0.5 * gains[i]) + (previous * 4. - older) * beta;
                let expected = rhs / (admittance + Z::new(3. * beta, 0.));
                close(frame.harmonics[1][probe.0], expected);
                (older, previous) = (previous, expected);
            }
            words.extend([frame.frequency_hz.to_bits(), frame.fft_size as u64]);
            for band in &frame.harmonics {
                record(words, band);
            }
        }
    }
    Ok(time)
}

// One-ohm load with a sampled ramp on axis one, and a triangular pulse
// plus a sine on axis two. All mixed sidebands must vanish.
fn drive(workers: usize, large: bool, words: &mut Vec<u64>) -> Result<Duration> {
    let mut b = CircuitBuilder::new();
    let v = b.node("sum");
    b.resistor(v, GROUND, 1.);
    let count = if large { 32768 } else { 64 };
    let mut points: Vec<_> = (0..=count)
        .map(|i| {
            let t = f64::from(i) / f64::from(count);
            (t / F, t)
        })
        .collect();
    // Include a zero-width segment and a change of width in the same ramp.
    points[13] = points[12];
    b.current(GROUND, v, Source::timed_pwl(points, Some(0.), 0.)?);
    let f2 = F * 1.0625;
    b.current(GROUND, v, sine(0., f2)?);
    b.current(
        GROUND,
        v,
        Source::Pulse(PulseWaveform {
            lo: -1.,
            hi: 1.,
            delay: 0.,
            rise: 0.5 / f2,
            width: 0.,
            fall: 0.5 / f2,
            period: 1. / f2,
        }),
    );
    let c = b.build()?;
    c.set_osdi_workers(workers);
    let grid = QpLattice::Box {
        k1_max: 7,
        k2_max: 3,
    };
    let start = Instant::now();
    let qp = c.harmonic_balance_qp(F, f2, grid)?;
    let elapsed = start.elapsed();
    assert_eq!(qp.harmonics.len(), 53);
    for (&(a, b), band) in qp.indices.iter().zip(&qp.harmonics) {
        let expected = match (a, b) {
            (0, 0) => Z::new(0.5, 0.),
            (_, 0) => Z::new(0., 1. / (TAU * f64::from(a))),
            (0, 1 | 3) => Z::new(
                -16. / (TAU * f64::from(b)).powi(2),
                if b == 1 { -0.5 } else { 0. },
            ),
            _ => Z::default(),
        };
        close(band[v.0], expected);
        record(words, band);
    }
    words.push(qp.truncation_defect.to_bits());
    Ok(elapsed)
}

fn rc(workers: usize, n: usize, storage: bool) -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    for i in 0..n {
        let v = b.node(&format!("v{i}"));
        b.resistor(v, GROUND, 1. / (1 + i % 8) as f64);
        if storage {
            b.capacitor(v, GROUND, 1.);
        }
    }
    simulator(b, workers, Method::BackwardEuler)
}

fn simulator(b: CircuitBuilder, workers: usize, method: Method) -> Result<Simulator> {
    Ok(Simulator::new(
        b.build()?,
        Config {
            method,
            initial_step: 1.,
            max_step: 1.,
            adaptive: false,
            osdi_workers: workers,
            ..Config::default()
        },
        vec![],
        true,
    )?)
}

// Above the dense cutoff, PSTB exposes the full-space residuals as well
// as the roots. Use a single TR-BDF2 step with eight separated slow poles.
fn checked_ritz(workers: usize, words: &mut Vec<u64>) -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [p, n] = ["p", "n"].map(|s| b.node(s));
    b.named_voltage("probe", p, n, Source::Dc(0.), Z::default())?;
    b.resistor(p, GROUND, 1.);
    b.resistor(n, GROUND, 1.);
    for i in 1..=62 {
        let v = b.private_node();
        let g = if i <= 8 {
            i as f64 / 10.
        } else {
            2. + i as f64 / 256.
        };
        b.resistor(v, GROUND, 1. / g);
        b.capacitor(v, GROUND, 1.);
    }
    let sim = simulator(b, workers, Method::TrBdf2)?;
    let orbit = ForcedOrbit::shoot(&sim, SHOOTING)?;
    let report = orbit.pstb_with_workers(&[], "probe", workers)?;
    assert_eq!(report.residuals.len(), 8);
    assert_eq!(report.multipliers.len(), 8);
    let d = 1. - std::f64::consts::FRAC_1_SQRT_2;
    for (i, &mu) in report.multipliers.iter().enumerate() {
        let g = (i + 1) as f64 / 10.;
        let expected = (1. - (1. - 2. * d) * g) / (1. + d * g).powi(2);
        close(mu, Z::new(expected, 0.));
        assert!(report.residuals[i] < 1e-10);
    }
    record(words, &report.multipliers);
    words.extend(report.residuals.into_iter().map(f64::to_bits));
    words.push(report.products as u64);
    Ok(())
}

fn arnoldi(workers: usize, large: bool, words: &mut Vec<u64>) -> Result<Duration> {
    // Unit BE step gives 1/(1+G), six copies of each. Independent right
    // and transpose projections must restart to recover multiplicities.
    let orbit = ForcedOrbit::shoot(&rc(workers, 48, true)?, SHOOTING)?;
    let mut time = Duration::ZERO;
    for _ in 0..if large { 12 } else { 1 } {
        let start = Instant::now();
        let roots = orbit.leading_floquet()?;
        time += start.elapsed();
        assert_eq!(roots.len(), 8);
        for (i, &mu) in roots.iter().enumerate() {
            close(mu, Z::new(if i < 6 { 0.5 } else { 1. / 3. }, 0.));
        }
        record(words, &roots);
    }
    checked_ritz(workers, words)?;
    for (n, storage) in [(1, true), (1, false), (12, false)] {
        let orbit = PeriodicOrbit::settle(
            &mut rc(workers, n, storage)?,
            WarmStart {
                period: 1.,
                max_periods: 1,
                atol: 1e-12,
                rtol: 1e-10,
            },
        )?;
        let map = orbit.monodromy(Boundary::Periodic)?;
        assert!(map.top_multipliers(0).is_err());
        let roots = map.top_multipliers(8)?;
        assert_eq!(roots.len(), n.min(8));
        for &mu in &roots {
            close(mu, Z::new(if storage { 0.5 } else { 0. }, 0.));
        }
        record(words, &roots);
        if n == 1 {
            let packed = orbit.monodromy(Boundary::Bloch {
                k: 0.7,
                entries: &[],
            })?;
            let roots = packed.top_multipliers(1)?;
            assert_eq!(roots.len(), 1);
            close(roots[0], Z::new(if storage { 0.5 } else { 0. }, 0.));
            record(words, &roots);
        }
    }
    Ok(time)
}

fn run(workers: usize, large: bool) -> Result<([Duration; 3], Vec<u64>)> {
    let mut words = Vec::new();
    let times = [
        envelope(workers, large, &mut words)?,
        drive(workers, large, &mut words)?,
        arnoldi(workers, large, &mut words)?,
    ];
    Ok((times, words))
}

#[test]
fn physical_accuracy_and_worker_parity() -> Result<()> {
    let reference = run(1, false)?.1;
    for workers in [1, 4, 8] {
        let actual = run(workers, false)?.1;
        assert_eq!(reference.len(), actual.len());
        for (i, (a, b)) in reference.iter().zip(actual).enumerate() {
            assert_eq!(*a, b, "1T vs {workers}T at word {i}");
        }
    }
    let mut b = CircuitBuilder::new();
    let v = b.node("v");
    b.current(GROUND, v, sine(0., F)?);
    b.resistor(v, GROUND, 1.);
    let c = b.build()?;
    for bad in [0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(c.hb_envelope(bad, 1, DT, &[1.]).is_err());
        assert!(c.hb_envelope(F, 1, bad, &[1.]).is_err());
        assert!(c.check_hb_drive(bad, 1).is_err());
        assert!(c.check_channel_drive(bad, 1).is_err());
    }
    assert!(c.hb_envelope(F, 0, DT, &[1.]).is_err());
    assert!(c.check_hb_drive(F, 0).is_err());
    assert!(c.check_channel_drive(F, 0).is_err());
    Ok(())
}

fn sample(binary: &Path, workers: usize, reference: &mut Option<String>) -> Result<[u128; 3]> {
    let output = Command::new(binary)
        .args(["--ignored", "--exact", "paired_release", "--nocapture"])
        .arg("v0490_hb_envelope_arnoldi_turbo::paired_release")
        .env("RF_SAMPLE", workers.to_string())
        .output()?;
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let stdout = String::from_utf8(output.stdout)?;
    let line = stdout
        .split_once("RF_RESULT ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap();
    let (times, words) = line.split_once(" bits ").unwrap();
    if let Some(expected) = reference {
        assert!(
            expected == words,
            "output mismatch for {binary:?} at {workers}T"
        );
    } else {
        *reference = Some(words.into());
    }
    let mut fields = times.split_whitespace();
    Ok(std::array::from_fn(|_| {
        fields.next().unwrap().parse().unwrap()
    }))
}

#[test]
#[ignore = "paired release benchmark under /tmp/zams-bench.lock"]
fn paired_release() -> Result<()> {
    if let Ok(workers) = std::env::var("RF_SAMPLE") {
        let workers = workers.parse()?;
        let (_, warm) = run(workers, true)?;
        let (times, words) = run(workers, true)?;
        assert!(warm == words);
        let [a, b, c] = times.map(|t| t.as_nanos());
        println!("RF_RESULT {a} {b} {c} bits {words:016x?}");
        return Ok(());
    }
    let base =
        std::env::var_os("RF_BASELINE").ok_or("set RF_BASELINE to the 405dff43 test executable")?;
    let current = std::env::current_exe()?;
    let mut reference = None;
    for workers in [1, 4, 8] {
        let mut pairs = Vec::new();
        for i in 0..7 {
            let mut measure = |exe| sample(exe, workers, &mut reference);
            let mut pair = [Path::new(&base), &current];
            if i % 2 == 1 {
                pair.reverse();
            }
            let mut times = [measure(pair[0])?, measure(pair[1])?];
            if i % 2 == 1 {
                times.reverse();
            }
            pairs.push(times);
        }
        for (i, name) in ["envelope", "drive", "arnoldi"].iter().enumerate() {
            let ratio = |pair: &[[u128; 3]; 2]| pair[0][i] as f64 / pair[1][i] as f64;
            pairs.sort_by(|x, y| ratio(x).total_cmp(&ratio(y)));
            let median = &pairs[pairs.len() / 2];
            let [before, after] = median.map(|t| t[i] as f64 / 1e6);
            println!(
                "{name} {workers}T median of 7 pairs {before:.6} ms -> {after:.6} ms ({:.3}×)",
                ratio(median)
            );
        }
    }
    Ok(())
}
