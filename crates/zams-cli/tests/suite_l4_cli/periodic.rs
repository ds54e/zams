//! Independent oracles for forced shooting, frequency conversion and sampled noise.
use std::{f64::consts::TAU, path::Path, process::Command};
use zams_solve::Complex64 as Z;

fn run(command: &str, fixture: &str, args: &[&str]) -> std::process::Output {
    let deck = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/analysis")
        .join(fixture);
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .arg("pss")
        .args(match command {
            "pac" => vec!["--pac"],
            "pnoise" => vec!["--pnoise"],
            "pss" => vec![],
            _ => unreachable!(),
        })
        .arg("--netlist")
        .arg(deck)
        .args(["--period", "1", "--probe", "v(out)"])
        .args(args)
        .output()
        .unwrap()
}

fn rows(run: std::process::Output) -> (String, Vec<Vec<f64>>) {
    let log = String::from_utf8(run.stderr).unwrap();
    assert!(run.status.success(), "{log}");
    (
        log,
        String::from_utf8(run.stdout)
            .unwrap()
            .lines()
            .skip(1)
            .map(|row| row.split(',').map(|s| s.parse().unwrap()).collect())
            .collect(),
    )
}

#[test]
fn high_q_forced_tank_closes_within_ten_newton_corrections() {
    for method in ["be", "trbdf2"] {
        let (log, data) = rows(run("pss", "forced_tank.sp", &["--method", method]));
        let iters: usize = log
            .split_whitespace()
            .find_map(|w| w.strip_prefix("newton_iterations="))
            .unwrap()
            .parse()
            .unwrap();
        assert!((1..=10).contains(&iters), "{log}");
        let strobe = data[0][1];
        let (_, end) = data.last().unwrap().split_at(1);
        assert!((end[0] - strobe).abs() < 1e-5);
        // H(s)=1/(1+sR/omega0+(s/omega0)^2). BE shifts the resonance
        // appreciably at Q=100, so use its exact discrete frequency variable.
        let expected = if method == "be" {
            let h = 1. / 512.;
            let s = Z::new(1. - (TAU * h).cos(), (TAU * h).sin()) * (1. / (TAU * h));
            (Z::new(1., 0.) / (Z::new(1., 0.) + s * 0.01 + s * s)).im
        } else {
            -100.
        };
        assert!(
            (strobe / expected - 1.).abs() < 1e-3,
            "{method}: {strobe}, expected {expected}"
        );
    }
}

#[test]
fn phase_shifted_pac_converts_both_signed_sidebands() {
    for (k, start) in [(-1, 0.), (1, 0.), (1, 0.125)] {
        let (_, data) = rows(run(
            "pac",
            "pac_mixer.sp",
            &[
                "--frequency",
                "0.37",
                "--source",
                "Vin",
                "--sideband",
                &k.to_string(),
                "--start",
                &start.to_string(),
            ],
        ));
        let y = &data[0];
        let angle = TAU * f64::from(k) * start;
        let expected = Z::new(angle.cos(), angle.sin()) * Z::new(0., -0.5 * f64::from(k))
            / Z::new(1., TAU * 0.05 * (0.37 + f64::from(k)));
        assert!(
            (Z::new(y[3], y[4]) - expected).abs() < 1e-4,
            "{y:?}, expected {expected:?}"
        );
    }
}

#[test]
fn sampled_switch_noise_integrates_to_kt_over_c() {
    let kt_c = 1.380649e-23 * 300.15 / 1e-3;
    // For this smooth switch, integral G(t)/C dt = 3/8 per period.
    let a = (-0.375_f64).exp();
    let bins = 16;
    let mut variance = 0.;
    for i in 0..bins {
        let hz = (i as f64 + 0.5) / (2. * bins as f64);
        let (_, data) = rows(run(
            "pnoise",
            "pnoise_sampler.sp",
            &["--readout", "sampled", "--frequency", &hz.to_string()],
        ));
        let psd = data[0][1];
        let expected = 2. * kt_c * (1. - a * a) / (1. + a * a - 2. * a * (TAU * hz).cos());
        assert!(
            (psd / expected - 1.).abs() < 0.01,
            "f={hz}, {psd:e} vs {expected:e}"
        );
        variance += psd / (2. * bins as f64);
    }
    let error = (variance / kt_c - 1.).abs();
    println!("SC sampled variance {variance:e}, kT/C {kt_c:e}, relative error {error:e}");
    assert!(error <= 0.01);
}

#[test]
fn modulated_behavioral_resistor_has_sampled_kt_over_c_noise() {
    // The integral of G(t)/C over one period is 2. Thermal equilibrium
    // gives variance kT/C, and successive period samples correlate by exp(-2).
    let hz = 0.25;
    let a = (-2_f64).exp();
    let expected =
        2. * 1.380649e-23 * 320.15 / 1e-3 * (1. - a * a) / (1. + a * a - 2. * a * (TAU * hz).cos());
    let (_, data) = rows(run(
        "pnoise",
        "pnoise_behavioral_r.sp",
        &["--readout", "sampled", "--frequency", "0.25"],
    ));
    assert!(
        (data[0][1] / expected - 1.).abs() < 1e-3,
        "{data:?} vs {expected:e}"
    );
}

#[test]
fn average_white_spectrum_matches_lti_resistor_transfer() {
    let hz = 0.47;
    // The series resistor in the tank is a thermal voltage source with
    // one-sided voltage PSD 4 k T R driving H(jw).
    let (_, data) = rows(run("pnoise", "forced_tank.sp", &["--frequency", "0.47"]));
    let gain = Z::new(1. - hz * hz, 0.01 * hz).abs().recip();
    let expected = 4. * 1.380649e-23 * 300.15 * 0.01 * gain * gain;
    assert!(
        (data[0][1] / expected - 1.).abs() < 1e-3,
        "{} vs {expected}",
        data[0][1]
    );
}

#[test]
fn rejects_nonwhite_model_and_unsupported_integrator() {
    let out = run("pnoise", "pnoise_flicker.sp", &["--frequency", "0.1"]);
    let (log, white) = rows(out);
    assert!(log.contains("1/f") && log.contains("--flicker"));
    let (_, total) = rows(run(
        "pnoise",
        "pnoise_flicker.sp",
        &["--frequency", "0.1", "--flicker"],
    ));
    assert!(total[0][1] > white[0][1] && white[0][1] > 0.);
    let out = run("pss", "forced_tank.sp", &["--method", "gear"]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("be or trbdf2"));
}

#[test]
fn bjt_collector_shot_noise_scales_with_bias_and_area() {
    let hz = 0.47;
    let (_, data) = rows(run("pnoise", "pnoise_bjt.sp", &["--frequency", "0.47"]));
    let kt = 1.380649e-23 * 300.15;
    let q = 1.602176634e-19;
    // The reverse-biased collector junction contributes negligibly.
    let ic = 3e-15 * (0.65_f64 * q / kt).exp();
    let current_psd = 2. * q * ic + 4. * kt / 1000.;
    let expected = current_psd * 1e6 / (1. + (TAU * hz * 1e-3).powi(2));
    assert!(
        (data[0][1] / expected - 1.).abs() < 1e-3,
        "{data:?} vs {expected}"
    );
}
