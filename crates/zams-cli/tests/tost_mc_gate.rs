//! Pre-registered ordinary MC, one family of K = 4 independent Gaussian outputs.
//! Pilot draws never enter the confirmatory estimates or set their tolerances.
//! The roadmap's scale-only power estimate is 0.9906^K ≈ 0.9629. Replaying a
//! seed and injecting faults add no independent observations to that family.
#[path = "support/test_dir.rs"]
mod test_dir;

use std::{collections::BTreeMap, fs, process::Command, time::Instant};

const PILOT: u64 = 10_101;
const CONFIRM: u64 = 20_270_101;
const N: usize = 10_000;
const K: usize = 4;
const MARGIN: f64 = 0.03;

// Complementary resistor mismatch keeps the denominator exactly 2 kOhm.
// At DC the capacitor opens. Two opposing square-law currents drive Rmix.
// A common-mode draw cancels in the differential measurement, leaving a
// deliberate 10 mV offset so a relative location margin is well defined.
const DECK: &str = "Analytic MC
.param dr={agauss(0,40,1)}
Vref ref 0 1
Rtop ref tap {1000-dr}
Rbot tap 0 {1000+dr}
Irc 0 rc {agauss(1m,50u,1)}
Rrc rc 0 2k
Crc rc 0 1n
.param cm={agauss(0.5,50m,1)}
Vp p 0 {cm+agauss(10m,2m,1)}
Vn n 0 {cm+agauss(0,2m,1)}
Vx x 0 {agauss(0.2,0.02,1)}
Bplus 0 mix I={1m*(1+v(x))*(1+v(x))}
Bminus mix 0 I={1m*(1-v(x))*(1-v(x))}
Rmix mix 0 1k
Vwatch watch 0 1
.meas dc offset find v(p,n) at=0
.meas dc bias find v(watch) at=0
.meas dc leak find i(vwatch) at=0
.end
";

// (CSV column, exact mean in volts, exact standard deviation in volts).
const ORACLES: [(&str, f64, f64); K] = [
    ("v(tap)", 0.5, 40. / 2000.),
    ("v(rc)", 2000. * 1e-3, 2000. * 50e-6),
    ("v(mix)", 4. * 0.2, 4. * 0.02), // (1+x)^2 - (1-x)^2 = 4x
    ("offset", 0.010, std::f64::consts::SQRT_2 * 0.002),
];

fn mc(deck: &str, seed: u64, runs: usize, threads: usize, report: &str) -> String {
    let dir = test_dir::create("tost-mc");
    fs::write(dir.join("mc.sp"), deck).unwrap();
    let start = Instant::now();
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .env("TMPDIR", &dir)
        .args(["mc", "--netlist", "mc.sp", "--probe", "v(tap),v(rc),v(mix)"])
        .args(["--seed", &seed.to_string(), "--runs", &runs.to_string()])
        .args(["--threads", &threads.to_string(), "--report", report])
        .output()
        .unwrap();
    eprintln!(
        "seed={seed} n={runs} threads={threads} {report} {:?}",
        start.elapsed()
    );
    fs::remove_dir_all(dir).unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

fn samples(csv: &str, runs: usize, shunt_siemens: f64) -> [Vec<f64>; K] {
    let mut lines = csv.lines();
    assert_eq!(
        lines.next(),
        Some("run,status,v(tap),v(rc),v(mix),offset,bias,leak")
    );
    let mut columns = std::array::from_fn(|_| Vec::with_capacity(runs));
    for run in 0..runs {
        let row = lines.next().expect("missing trial");
        let mut fields = row.split(',');
        assert_eq!(fields.next().unwrap().parse::<usize>().unwrap(), run);
        assert_eq!(fields.next(), Some("ok"), "{row}");
        let mut number = || {
            let x = fields.next().unwrap().parse::<f64>().unwrap();
            assert!(x.is_finite(), "{row}");
            x
        };
        for values in &mut columns {
            values.push(number());
        }
        // OP MC has no policy column. KCL at the unloaded 1 V witness
        // gives the permanent global shunt directly, including on each draw.
        let bias = number();
        let leak = number();
        assert_eq!(bias, 1.0, "{row}");
        assert_eq!(-leak / bias, shunt_siemens, "{row}");
        assert_eq!(fields.next(), None, "{row}");
    }
    assert_eq!(lines.next(), None);
    columns
}

#[test]
fn pilot_checks_draws_and_detects_a_one_nanosiemens_shunt() {
    const RUNS: usize = 1000;
    assert_ne!(PILOT, CONFIRM);
    let draws = samples(&mc(DECK, PILOT, RUNS, 1, "full"), RUNS, 0.0);
    let other = samples(&mc(DECK, PILOT + 1, 1, 1, "full"), 1, 0.0);
    for (values, alternate) in draws.into_iter().zip(other) {
        assert!(values.iter().any(|&v| v != values[0]));
        assert_ne!(values[0], alternate[0], "ignored --seed");
    }
    let leaky = DECK.replace(".end", ".options rshunt=1e9\n.end");
    samples(&mc(&leaky, PILOT, 1, 1, "full"), 1, 1e-9);
}

#[derive(Debug)]
struct Moments {
    mean: f64,
    sd: f64,
    excess: f64,
}

fn moments(values: &[f64]) -> Moments {
    assert_eq!(values.len(), N);
    let n = N as f64;
    let mean = values.iter().sum::<f64>() / n;
    let central = |k| values.iter().map(|x| (x - mean).powi(k)).sum::<f64>() / n;
    let variance = central(2);
    Moments {
        mean,
        sd: variance.sqrt(), // population divisor, as in --report summary
        excess: central(4) / variance.powi(2) - 3.,
    }
}

// TOST at one-sided alpha = 0.05 is strict containment of the central
// 90% CI in the equivalence interval. For Gaussian draws the exact pivots
// use Student t and chi-square with N-1 df and SSE = N * population SD^2.
fn tost(m: &Moments, mu: f64, sigma: f64) -> (bool, bool) {
    const _: () = assert!(N - 1 == 9999);
    // qt(.95, 9999), qchisq(c(.05, .95), 9999)
    const T95: f64 = 1.645_006_033_311_299_5;
    const CHI05: f64 = 9_767.536_767_106_13;
    const CHI95: f64 = 10_232.737_266_236_884;
    let half = T95 * m.sd / ((N - 1) as f64).sqrt();
    let sse = N as f64 * m.sd.powi(2);
    let inside = |low: f64, high: f64, target: f64| {
        low > target * (1. - MARGIN) && high < target * (1. + MARGIN)
    };
    (
        inside(m.mean - half, m.mean + half, mu),
        inside((sse / CHI95).sqrt(), (sse / CHI05).sqrt(), sigma),
    )
}

#[test]
fn rejects_biased_and_misscaled_distributions() {
    // Standardized two-point fixture isolates the TOST decisions from the
    // separate Gaussian kurtosis audit. Exercise both one-sided boundaries.
    let check = |mean: f64, sd: f64| {
        let data = [mean - sd, mean + sd].repeat(N / 2);
        tost(&moments(&data), 1., 1.)
    };
    assert_eq!(check(1., 1.), (true, true));
    for sign in [-1., 1.] {
        assert_eq!(check(1. + sign * 0.06, 1.), (false, true));
        assert_eq!(check(1., 1. + sign * 0.06), (true, false));
        // Point estimates alone would incorrectly pass these cases.
        assert_eq!(check(1. + sign * 0.025, 1.), (false, true));
        assert_eq!(check(1., 1. + sign * 0.025), (true, false));
    }
}

fn replay(report: &str) -> String {
    let serial = mc(DECK, CONFIRM, N, 1, report);
    let parallel = mc(DECK, CONFIRM, N, 4, report);
    // Both reports use round-trip f64 formatting. Compare every byte,
    // including signed zeros, run order, statuses and summary quantiles.
    assert!(serial == parallel, "worker-dependent {report} CSV");
    serial
}

#[test]
fn confirmatory_gaussian_tost_and_worker_determinism() {
    let columns = samples(&replay("full"), N, 0.0);
    let summary = replay("summary");
    let mut lines = summary.lines();
    let names = lines.next().unwrap().split(',');
    let values = lines
        .next()
        .unwrap()
        .split(',')
        .map(|s| s.parse::<f64>().unwrap());
    assert_eq!(lines.next(), None);
    assert_eq!(names.clone().count(), values.clone().count());
    let fields: BTreeMap<_, _> = names.zip(values).collect();
    assert!(fields.values().all(|v| v.is_finite()));
    assert_eq!(fields["trials"], N as f64);
    assert_eq!(fields["converged"], N as f64);
    assert_eq!(fields["solver_failures"], 0.);
    assert_eq!(fields["unresolved"], 0.);
    assert_eq!(fields["finite_fraction"], 1.);

    let stats = columns.each_ref().map(|values| moments(values));
    for ((name, mu, sigma), m) in ORACLES.into_iter().zip(&stats) {
        let verdict = tost(m, mu, sigma);
        eprintln!("{name} target=({mu}, {sigma}) {m:?} TOST={verdict:?}");
        assert_eq!(verdict, (true, true), "{name} {m:?}");
        // Five asymptotic standard errors for Gaussian excess kurtosis.
        assert!(
            m.excess.abs() < 5. * (24. / N as f64).sqrt(),
            "{name} {m:?}"
        );
        let field = |key| fields[format!("{name}_{key}").as_str()];
        assert_eq!(field("count"), N as f64);
        assert_eq!(field("finite_fraction"), 1.);
        for (key, estimate) in [("mean", m.mean), ("std", m.sd)] {
            // The CLI uses compensated sums, the independent oracle two passes.
            assert!(
                (field(key) - estimate).abs() < 1e-12 * estimate.abs(),
                "{name} {key}"
            );
        }
    }

    // Shared random streams would invalidate the family power calculation.
    // Check each pair against five null standard errors of correlation.
    for (i, a) in stats.iter().enumerate() {
        for (j, b) in stats[..i].iter().enumerate() {
            let cross = columns[i]
                .iter()
                .zip(&columns[j])
                .map(|(x, y)| (x - a.mean) * (y - b.mean))
                .sum::<f64>();
            let rho = cross / (N as f64 * a.sd * b.sd);
            assert!(
                rho.abs() < 5. / ((N - 1) as f64).sqrt(),
                "rho[{i},{j}]={rho}"
            );
        }
    }
}
