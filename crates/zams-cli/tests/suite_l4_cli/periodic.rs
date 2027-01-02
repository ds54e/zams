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

fn prescribed(source: &str, law: &str, probe: &str, args: &[&str]) -> std::process::Output {
    let deck = format!(
        "prescribed rate\nV1 a 0 {source} AC 1\nR1 a o 1k\nR2 o 0 1k\n{law}\n.tran 5n 60u 0 5n\n.end\n"
    );
    repeatable_pss(&deck, "10u", probe, args)
}

fn repeatable_pss(deck: &str, period: &str, probe: &str, args: &[&str]) -> std::process::Output {
    repeatable_periodic(deck, &["pss", "--period", period, "--probe", probe], args)
}

fn repeatable_periodic(deck: &str, mode: &[&str], args: &[&str]) -> std::process::Output {
    let dir = super::scratch(mode[0]);
    std::fs::write(dir.join("test.sp"), deck).unwrap();
    let run = |threads| {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(mode)
            .args(["--netlist", "test.sp"])
            .args(args)
            .args(["--threads", threads])
            .output()
            .unwrap()
    };
    let one = run("1");
    for workers in ["4", "8"] {
        let other = run(workers);
        assert_eq!(one.status, other.status);
        assert_eq!(one.stdout, other.stdout);
        assert_eq!(one.stderr, other.stderr);
    }
    std::fs::remove_dir_all(dir).unwrap();
    one
}

#[test]
fn pss_poincare_recovers_from_overdriven_junction_trials() {
    let boost = "synchronous boost, 5 V in, two level-1 NMOS
Vin in 0 5
Vgh gh sw pulse(0 8 100n 10n 10n 380n 1u)
Vgl gl 0 pulse(8 0 50n 10n 10n 480n 1u)
L1 in sw 2.2u
M1 out gh sw sw nm w=10000u l=0.5u
M2 sw gl 0 0 nm w=10000u l=0.5u
C1 out e 47u
Re e 0 5m
Rld out 0 8
.model nm nmos(level=1 kp=100u)
.tran 5n 1u
.end";
    let buck = "* synchronous buck, NPN stage driven from the output
Vin in 0 5
S1 in sw c 0 sm
S2 sw 0 cb 0 sm
Vc c 0 pulse(0 1 0 5n 5n 0.4u 1u)
Vcb cb 0 pulse(1 0 0 5n 5n 0.4u 1u)
.model sm sw vt=0.5 ron=0.05 roff=1meg
L1 sw o1 2u
R1 o1 o 0.05
C1 o 0 1u
RL o 0 2
R9 o a 4.7k
R8 o cc 1k
Q1 cc a 0 qn
.model qn npn bf=100 is=1e-16 vaf=50
.tran 2n 100u
.end";
    // The 5 ns mesh samples the gate edges differently after a 50 us
    // delay. Compare on a finer grid as well as against settled transient.
    let fine = boost.replace(".tran 5n", ".tran 2n");
    for (deck, probe, start, volts, tolerance) in [
        (boost, "v(out)", "50u", 9.846, 0.02),
        (fine.as_str(), "v(out)", "50u", 9.846, 0.001),
        (buck, "v(o)", "20u", 1.916116, 1e-5),
    ] {
        let strobe = |args: &[&str]| {
            let (log, data) = rows(repeatable_pss(deck, "1u", probe, args));
            assert!(log.starts_with("STABLE"), "{log}");
            data[0][1]
        };
        let cold = strobe(&["--poincare"]);
        let warm = strobe(&["--poincare", "--start", start]);
        for v in [cold, warm] {
            assert!((v - volts).abs() < tolerance, "{v} vs {volts}");
        }
    }
}

#[test]
fn prescribed_expression_rates_repeat_on_a_sine() {
    let sine = "SIN(.2 1 1e5)";
    let charge = "C1 a 0 Q='1n*(x+0.5*x*x)'";
    let square = "B1 q 0 V={1u*ddt(v(a)^2)}\nRQ q 0 1k";
    for (law, probe, args) in [
        ("C1 a 0 Q='1n*x'", "v(o)", &[][..]),
        (charge, "i(V1)", &["--method", "be", "--start", "20.5u"]),
        (square, "v(q)", &["--poincare"]),
    ] {
        let (_, data) = rows(prescribed(sine, law, probe, args));
        assert!(data.len() > 1000);
        for row in data {
            let (s, c) = (TAU * 1e5 * row[0]).sin_cos();
            let v = 0.2 + s;
            let dv = TAU * 1e5 * c;
            let expected = match probe {
                "v(o)" => v / 2.,
                "i(V1)" => -v / 2000. - 1e-9 * (1. + v) * dv,
                _ => 2e-6 * v * dv,
            };
            assert!((row[1] - expected).abs() < 1e-11, "{row:?} vs {expected}");
        }
    }
    // Both the independent source and the expression itself must repeat.
    let drifting = "B1 q 0 V={1u*ddt(v(a)*time)}\nRQ q 0 1k";
    for (source, law) in [("SIN(.2 1 50k)", charge), (sine, drifting)] {
        let wrong = prescribed(source, law, "v(o)", &[]);
        assert_eq!(wrong.status.code(), Some(4));
        assert!(String::from_utf8_lossy(&wrong.stderr).contains("does not repeat"));
    }
}

#[test]
fn two_phase_clock_rates_take_both_outgoing_slopes() {
    let pulse = "PULSE(0 1 0 1u 1u 4u 10u)";
    let law = "V2 b 0 PULSE(0 1 5u 1u 1u 2u 10u)
               B1 q 0 V={1u*ddt(v(b)-v(a))}
               RQ q 0 1k";
    let (_, data) = rows(prescribed(pulse, law, "v(q)", &[]));
    // The fall of a starts one ULP before the rise of b at 5 us.
    let edge = data.iter().find(|r| (r[0] - 5e-6).abs() < 1e-18).unwrap();
    assert!((edge[1] - 2.).abs() < 1e-12, "{edge:?}");
}

#[test]
fn prescribed_rates_take_the_outgoing_slope_at_a_clock_corner() {
    let pulse = "PULSE(0 1 0 1u 1u 4u 10u)";
    let narrow = "PULSE(0 1 0 19.53125n 19.53125n 2.5u 10u)";
    let cap = "C1 a 0 C='1n*(1+v(a))'";
    let charge = "C1 a 0 Q='1n*x'";
    let nonlinear = "C1 a 0 Q='1n*(x+0.5*x*x)'";
    let rate = "B1 q 0 V={1u*ddt(v(a))}\nRQ q 0 1k";
    let pwl = "PWL(0 .5 2.5u 1 7.5u .1 10u .5) R=0";
    for (source, law, probe, args, expected) in [
        (pulse, cap, "i(V1)", &[][..], -1e-3),
        (pulse, charge, "i(V1)", &["--method", "be"], -1e-3),
        (narrow, nonlinear, "i(V1)", &[], -1e-9 / 19.53125e-9),
        (pulse, rate, "v(q)", &["--poincare"], 1.),
        (pwl, rate, "v(q)", &[], 0.2),
    ] {
        let (_, data) = rows(prescribed(source, law, probe, args));
        for row in [&data[0], data.last().unwrap()] {
            assert!((row[1] - expected).abs() < 1e-12, "{row:?}");
        }
    }
    let (_, data) = rows(prescribed(pulse, cap, "v(o)", &["--start", "1u"]));
    for row in data {
        let t = (row[0] * 1e6) % 10.;
        let expected = 0.5 * t.min(6. - t).clamp(0., 1.);
        assert!((row[1] - expected).abs() < 1e-12);
    }
    // Adding storage to the divider leaves the rate across the ideal
    // source algebraic. Compare the full RC response on the same grid.
    let load = "C2 o 0 1n";
    let (_, reference) = rows(prescribed(pulse, load, "v(o)", &[]));
    let (_, loaded) = rows(prescribed(pulse, &format!("{cap}\n{load}"), "v(o)", &[]));
    assert_eq!(loaded.len(), reference.len());
    for (row, expected) in loaded.iter().zip(reference) {
        assert_eq!(row[0], expected[0]);
        assert!((row[1] - expected[1]).abs() < 1e-12);
    }
    // The source sees 2 kOhm in parallel with a mean C of 1.5 nF.
    let (_, pac) = rows(prescribed(
        pulse,
        cap,
        "i(V1)",
        &["--pac", "--frequency", "10k"],
    ));
    assert!((pac[0][3] + 5e-4).abs() < 1e-12);
    assert!((pac[0][4] + TAU * 1e4 * 1.5e-9).abs() < 1e-11);
    let (_, noise) = rows(prescribed(
        pulse,
        cap,
        "v(o)",
        &["--pnoise", "--frequency", "10k"],
    ));
    let thermal = 4. * 1.380649e-23 * 300.15 * 500.;
    assert!((noise[0][1] / thermal - 1.).abs() < 1e-10);
}

#[test]
fn clock_capacitor_current_is_outgoing_at_both_strobes() {
    // The derivative is in a separate block from the plain capacitor.
    let law = "B1 q 0 V={1u*ddt(v(a))}\nRQ q 0 1k\nC3 a 0 1n";
    for (pulse, expected) in [
        ("PULSE(0 1 0 1u 1u 4u 10u)", -1e-3),
        // The fall ends at the wrap, so the outgoing current is zero.
        ("PULSE(0 1 4u 1u 1u 4u 10u)", 0.),
    ] {
        for args in [&[][..], &["--poincare", "--method", "be"]] {
            let (_, data) = rows(prescribed(pulse, law, "i(V1)", args));
            assert_eq!(data[0][1], expected);
            assert_eq!(data.last().unwrap()[1], expected);
        }
    }
}

#[test]
fn pac_rejects_a_pulse_longer_than_the_shooting_period() {
    let wrong = prescribed(
        "PULSE(0 1 0 1u 1u 4u 20u)",
        "B1 q 0 V={1u*ddt(v(a))}\nRQ q 0 1k",
        "v(q)",
        &["--pac", "--frequency", "10k"],
    );
    assert_eq!(wrong.status.code(), Some(4));
    assert!(String::from_utf8_lossy(&wrong.stderr).contains("does not repeat"));
}

#[test]
fn forced_pss_osdi_bsim4_with_a_low_resistance_supply_lead() {
    let lib = super::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !lib.is_file() {
        return;
    }
    let lib = zams_api::clean_canonicalize(&lib).unwrap();
    for r in ["1u", "100u", "1m", "10m"] {
        let deck = format!(
            "Common source
Vs s0 0 1.8
Rw s0 vdd {r}
Vin in 0 SIN(0.7 0.05 100meg)
Rg in g 50
RD vdd d 2k
M1 d g 0 0 mn w=5u l=0.16u
CL d 0 50f
.model mn nmos level=54 vth0=.5 k1=.53 k2=-.0186
.tran 0.05n 10n
.end"
        );
        let (_, data) = rows(repeatable_pss(
            &deck,
            "10n",
            "v(d)",
            &["--osdi", lib.to_str().unwrap()],
        ));
        let end = data.last().unwrap();
        assert_eq!(end[0], 1e-8);
        assert!((end[1] - data[0][1]).abs() < 1e-6, "{r}: {end:?}");
        // The wire drops under 1 µV. The zero-wire reference is 1.76699 V.
        assert!((end[1] - 1.76699).abs() < 5e-6, "{r}: {end:?}");
    }
}

#[test]
fn hb_and_pss_certify_a_rectifier_with_segmented_resistance() {
    use std::fmt::Write;
    let dir = super::scratch("segmented-rectifier");
    for (analysis, n, options) in [
        ("hb", 300, &["--fund", "1meg", "--harmonics", "31"][..]),
        ("pss", 520, &["--period", "1u"][..]),
    ] {
        let mut deck = String::from("* 100 ohm feed\nV1 n0 0 SIN(0.3 0.8 1meg)\n");
        for i in 1..=n {
            writeln!(deck, "R{i} n{} n{i} {}", i - 1, 100. / f64::from(n)).unwrap();
        }
        writeln!(deck, "D1 n{n} out dd\nC1 out 0 1n\nRl out 0 1k\n.model dd d is=1e-14 cjo=2p tt=1n\n.tran 5n 1u\n.end").unwrap();
        std::fs::write(dir.join("test.sp"), deck).unwrap();
        let run = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args([analysis, "test.sp", "--probe", "v(out)", "--threads", "1"])
            .args(options)
            .output()
            .unwrap();
        // Compare with the unsplit 100 ohm circuit at the same resolution.
        if analysis == "hb" {
            assert!(
                run.status.success(),
                "{}",
                String::from_utf8_lossy(&run.stderr)
            );
            let csv = String::from_utf8(run.stdout).unwrap();
            let fundamental = csv.lines().find(|r| r.contains(",1,1000000,")).unwrap();
            let amplitude: f64 = fundamental.split(',').nth(4).unwrap().parse().unwrap();
            assert!((amplitude - 0.072829081).abs() < 1e-8);
        } else {
            let (_, data) = rows(run);
            assert!((data.last().unwrap()[1] - 0.178553915).abs() < 1e-8);
        }
    }
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn forced_pss_rounded_tran_steps_preserve_the_diode_orbit() {
    let run = |step: &str| {
        let deck = format!(
            "R-L-diode resonator
V1 in 0 SIN(0 4 30meg)
R1 in a 60
L1 a out 10u
D1 out 0 d
.model d d(is=1e-14 cjo=10p vj=0.7)
.tran {step} 1u
.end\n"
        );
        let (_, data) = rows(repeatable_pss(
            &deck,
            "3.3333333333333334e-08",
            "v(out)",
            &[],
        ));
        assert_eq!(data[0][0], 0.);
        assert!(data.windows(2).all(|w| w[0][0] < w[1][0]));
        let end = data.last().unwrap();
        assert!((end[0] - 1. / 30e6).abs() <= f64::EPSILON / 30e6);
        assert!(
            (data[0][1] + 0.1852444).abs() < 1e-7,
            "{step} {:?}",
            data[0]
        );
        assert!((end[1] - data[0][1]).abs() < 1e-7, "{step} {end:?}");
        data
    };
    let reference = run("3.3333333333333335e-11");
    for step in ["33.3333333333p", "33.33333333333p"] {
        assert_eq!(run(step), reference, "{step}");
    }
    // The coarser rounding keeps a clipped last step. Compare at equal
    // times, allowing 50 uV for linear interpolation near the diode knee.
    let clipped = run("33.3333p");
    assert_eq!(clipped[1][0], 33.3333e-12);
    assert_eq!(clipped.len(), reference.len());
    for (row, window) in clipped.iter().zip(reference.windows(2)) {
        let (a, b) = (&window[0], &window[1]);
        let fraction = (row[0] - a[0]) / (b[0] - a[0]);
        assert!((0.0..=1.0).contains(&fraction));
        let expected = a[1] + fraction * (b[1] - a[1]);
        assert!((row[1] - expected).abs() < 5e-5, "{row:?} vs {expected}");
    }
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
fn sampled_white_feedthrough_precedes_ambiguous_floquet_rank() {
    let deck = "singular signed capacitance
Ra a 0 1k
Rb b 0 1k
Cab a b -1p
Ca a 0 2p
Cb b 0 2p
.tran 0.03125u 1u
.end";
    let out = repeatable_pss(
        deck,
        "1u",
        "v(a)",
        &["--pnoise", "--frequency", "250k", "--readout", "sampled"],
    );
    let log = String::from_utf8(out.stderr).unwrap();
    assert!(!out.status.success() && out.stdout.is_empty(), "{log}");
    assert!(log.contains("nonzero high-frequency transfer"), "{log}");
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

#[test]
fn clock_buffer_with_meyer_charge_settles_after_each_edge() {
    let deck = "Three-stage clock buffer
.model nm nmos level=1 vto=0.45 kp=300u lambda=0.1 tox=4.3n cgso=0.3n cgdo=0.3n
.model pm pmos level=1 vto=-0.45 kp=80u lambda=0.1 tox=4.3n cgso=0.3n cgdo=0.3n
Vdd vdd 0 1.8
Vck a 0 PULSE(0 1.8 0.1n 0.1n 0.1n 0.9n 2n)
Mp1 b a vdd vdd pm w=2u l=0.18u
Mn1 b a 0 0 nm w=0.6u l=0.18u
Mp2 c b vdd vdd pm w=6u l=0.18u
Mn2 c b 0 0 nm w=1.8u l=0.18u
Mp3 q c vdd vdd pm w=18u l=0.18u
Mn3 q c 0 0 nm w=5.4u l=0.18u
Cl q 0 100f
.tran 5p 20n
.end";
    let (_, values) = rows(repeatable_pss(deck, "2n", "v(q)", &[]));
    for (time, rail) in [(0., 1.8), (1e-9, 0.), (2e-9, 1.8)] {
        let row = values.iter().find(|r| (r[0] - time).abs() < 3e-12).unwrap();
        assert!((row[1] - rail).abs() < 1e-6, "{row:?}");
    }
}

fn shooting_psp(nqs: bool) -> Option<(String, String)> {
    let root = super::osdi_dir::osdi_dir();
    let models = root.join("ihp_sg13g2/models/cornerMOSlv.lib");
    let psp = root.join("osdi/psp103.osdi");
    let rf = root.join("osdi/psp103_nqs.osdi");
    if !models.is_file() || !psp.is_file() || nqs && !rf.is_file() {
        return None;
    }
    let mut libs = psp.display().to_string();
    if nqs {
        libs.push_str(&format!(",{}", rf.display()));
    }
    Some((models.display().to_string(), libs))
}

#[test]
fn pss_2275_native_gate_roundoff_at_small_drive() {
    let Some((models, libs)) = shooting_psp(false) else {
        return;
    };
    let deck = format!(
        r#"PMOS common-source amplifier, W=30u, drive 1m, step 2p
.lib "{models}" mos_tt
Vdd vdd 0 1.2
Vg in 0 SIN(0.5 1m 1g)
Rg in g 50
X1 out g vdd vdd sg13_lv_pmos w=30u l=0.13u ng=10
Rd out 0 100
.tran 2p 1n
.end"#
    );
    for step in ["2p", "1p", "10p"] {
        let (_, orbit) = rows(repeatable_pss(
            &deck.replace(".tran 2p", &format!(".tran {step}")),
            "1n",
            "v(out)",
            &["--osdi", &libs],
        ));
        // Settled transient and independent event shooting at the seam.
        assert!((orbit.last().unwrap()[1] - 0.10244163).abs() < 1e-6);
    }
}

#[test]
fn pss_2245_isolated_return_preserves_rectifier_and_clipper() {
    for (deck, reference) in [
        (
            "half-wave rectifier on a floating source, return tied to ground by Ri
V1 a b sin(0 5 1meg)
D1 a d dm
C1 d b 1n
R1 d b 1k
Ri b 0 1k
.model dm d is=1e-9 rs=1 cjo=10p
.tran 2n 4u
.end",
            2.21515,
        ),
        (
            "diode clipper on a floating source, return tied to ground by Ri
V1 a b sin(0 1 1meg)
R1 a d 100
D1 d b dm
C1 d b 100p
Ri b 0 1k
.model dm d is=1e-14
.tran 2n 4u
.end",
            -0.0625851,
        ),
    ] {
        for r in ["30", "1k", "1meg"] {
            let text = deck.replace("Ri b 0 1k", &format!("Ri b 0 {r}"));
            let (_, orbit) = rows(repeatable_pss(&text, "1u", "v(d,b)", &[]));
            assert!((orbit.last().unwrap()[1] - reference).abs() < 5e-6);
        }
    }
}

#[test]
fn pss_2379_resolves_the_slow_coupling_and_bypass_modes() {
    let deck = "common-emitter amplifier, 10 MHz, 1 mV
.model n npn(is=1e-15 bf=150 vaf=80 rb=50 re=0.5 rc=5 cje=5p cjc=2p tf=300p)
.param cc=1u ce=10u
Vcc vcc 0 12
Vin in 0 SIN(0 1m 10meg) AC 1m
Rs in s 600
C1 s b {cc}
R1 vcc b 68k
R2 b 0 12k
Rc vcc c 1k
Re e 0 1k
Ce e 0 {ce}
Q1 c b e n
C3 c out {cc}
Rl out 0 600
.tran 0.5n 100n
.hb 10meg 9
.ac lin 1 10meg 10meg
.end";
    for step in ["0.1n", "0.25n", "0.5n", "1n"] {
        let text = deck.replace(".tran 0.5n", &format!(".tran {step}"));
        let (_, orbit) = rows(repeatable_pss(&text, "100n", "v(out)", &[]));
        // Independent Poincare seam and 10 MHz AC fundamental.
        assert!((orbit.last().unwrap()[1] - 0.0059788).abs() < 1e-6);
        let peak = orbit.iter().map(|r| r[1].abs()).fold(0., f64::max);
        assert!((peak - 0.0079314).abs() < 3e-5);
    }
}

#[test]
fn pss_2253_diffusion_only_freewheel_recovery_and_pac() {
    let ind = "switched inductor with freewheel diode
Vin in 0 12 AC 1
Vg g 0 pulse(0 5 10n 10n 10n 400n 1u)
S1 in sw g 0 swm
.model swm sw(ron=0.05 roff=1meg vt=2.5)
D1 0 sw dd
.model dd d(is=1e-8 tt=5n)
L1 sw out 10u
Rload out 0 3
.tran 5n 10u
.end";
    let buck = "buck with freewheel diode
Vin in 0 12 AC 1
Vg g 0 pulse(0 5 10n 10n 10n 400n 1u)
S1 in sw g 0 swm
.model swm sw(ron=0.05 roff=1meg vt=2.5 vh=0.2)
D1 0 sw dd
.model dd d(is=1e-8 rs=30m n=1.05 tt=5n)
L1 sw out 10u
C1 out c 22u
Resr c 0 10m
Rload out 0 3
.tran 5n 20u
.end";
    for (deck, probe, expected, gain) in [
        (ind, "i(l1)", 1.3921, 0.130),
        (buck, "v(out)", 4.5586, 1.752),
    ] {
        for tt in ["1n", "5n"] {
            let text = deck.replace("tt=5n", &format!("tt={tt}"));
            let (log, orbit) = rows(repeatable_pss(&text, "1u", probe, &["--poincare"]));
            assert!(log.contains("STABLE lambda="));
            // The 5 ns grid has a small turn-off error relative to the
            // settled transient. Check both the orbit and conversion.
            assert!((orbit.last().unwrap()[1] / expected - 1.).abs() < 0.006);
            let (_, pac) = rows(repeatable_pss(
                &text,
                "1u",
                "i(l1)",
                &["--pac", "--frequency", "10k", "--source", "vin"],
            ));
            assert!((pac[0][3] / gain - 1.).abs() < 0.05, "{pac:?}");
            assert!(pac[0][7] < 0.01);
        }
    }
}

fn shooting_swing(text: &str, period: &str, probe: &str, flags: &[&str]) -> f64 {
    let (_, orbit) = rows(repeatable_pss(text, period, probe, flags));
    let (lo, hi) = orbit
        .iter()
        .map(|row| row[1])
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
            (lo.min(x), hi.max(x))
        });
    0.5 * (hi - lo)
}

fn hb_fundamental(deck: &str, fund: &str, k: &str, probe: &str, args: &[&str]) -> f64 {
    let out = repeatable_periodic(
        deck,
        &["hb", "--fund", fund, "--harmonics", k, "--probe", probe],
        args,
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let csv = String::from_utf8(out.stdout).unwrap();
    csv.lines()
        .find(|line| line.split(',').nth(2) == Some("1"))
        .unwrap()
        .split(',')
        .nth(4)
        .unwrap()
        .parse()
        .unwrap()
}

#[test]
fn pss_2347_nqs_stage_and_pair_decay_without_added_capacitance() {
    let Some((models, libs)) = shooting_psp(true) else {
        return;
    };
    let stage = format!(
        "* common-source stage with source degeneration
.lib {models} mos_tt
Vdd vdd 0 1.2
Rd vdd out 500
Vg in 0 dc 0.6 sin(0.6 1m 1g)
X1 out in s 0 sg13_lv_nmos w=10u l=0.13u ng=4 rfmode=1
Rs s 0 50
.tran 2p 1n
.end"
    );
    let pair = format!(
        "* differential pair with an ideal tail current
.lib {models} mos_tt
Vdd vdd 0 1.2
R1 vdd o1 500
R2 vdd out 500
Vp p 0 dc 0.8 sin(0.8 1m 1g)
Vn n 0 0.8
X1 o1 p s 0 sg13_lv_nmos w=10u l=0.13u ng=4 rfmode=1
X2 out n s 0 sg13_lv_nmos w=10u l=0.13u ng=4 rfmode=1
It s 0 1m
.tran 2p 1n
.end"
    );
    // SG13G2 rfmode=1 with the small-signal reference amplitudes.
    for (text, reference) in [(stage, 0.97349e-3), (pair, 0.85252e-3)] {
        let amplitude = shooting_swing(&text, "1n", "v(out)", &["--osdi", &libs]);
        assert!((amplitude / reference - 1.).abs() < 0.002, "{amplitude}");
        let fundamental = hb_fundamental(&text, "1g", "7", "v(out)", &["--osdi", &libs]);
        assert!(
            (fundamental / reference - 1.).abs() < 0.002,
            "{fundamental}"
        );
    }
}

#[test]
fn pss_2376_all_inductive_pin_cutsets_keep_only_finite_modes() {
    let amp = "MOS stage, bond wires Lin, Ldd, Lgnd and Lout
Vdd vdd 0 3
Vin s 0 DC 0 AC 1 SIN(0 20m 1g)
Rs s i0 50
Cin i0 i1 10p
Lin i1 b 0.8n
Ldd vdd vc 1n
Lgnd ge 0 0.5n
Lout o o1 0.9n
Rb1 vc b 20k
Rb2 b ge 8k
M1 c b e ge nm W=40u L=0.18u
Re e ge 50
Rc vc c 300
Cd vc ge 10p
Co c o 5p
Ro o ge 10k
Co2 o1 out 10p
Rl out 0 50
.model nm NMOS(level=1 vto=0.4 kp=200u cgso=0.3n cgdo=0.3n)
.tran 2p 100n
.meas tran vmax max v(out) from=98n to=100n
.meas tran vmin min v(out) from=98n to=100n
.end";
    // Half of the settled peak-to-peak swing from the independent
    // trapezoidal transient over 98–100 ns for each ground inductance.
    for (lg, reference) in [
        ("0.2n", 7.13806e-3),
        ("0.5n", 7.12377e-3),
        ("1n", 6.98906e-3),
        ("2n", 6.67283e-3),
    ] {
        let deck = amp.replace("Lgnd ge 0 0.5n", &format!("Lgnd ge 0 {lg}"));
        let amplitude = shooting_swing(&deck, "1n", "v(out)", &[]);
        assert!((amplitude / reference - 1.).abs() < 0.001, "{amplitude}");
        let fundamental = hb_fundamental(&deck, "1g", "9", "v(out)", &[]);
        assert!(
            (fundamental / reference - 1.).abs() < 0.002,
            "{fundamental}"
        );
    }
    for (text, reference) in [
        (
            "passive: four R||C arms, every corner on an inductor
V1 in 0 SIN(0 1 100meg) AC 1
Rs in s1a 50
Lp s1a s1 200n
Ls2 s2 0 200n
C1 s1 o1 .2p
R1 s1 o1 100
C2 s2 o1 .2p
R2 s2 o1 100
C3 s2 o2 .2p
R3 s2 o2 100
C4 s1 o2 .2p
R4 s1 o2 100
Lr1 o1 if 200n
Lr2 if o2 200n
Rif if 0 50
.tran 20p 10n
.end",
            0.150172,
        ),
        (
            "passive: two series branches L - (R||C) - L
V1 in 0 SIN(0 1 100meg) AC 1
Rs in if 50
L1 if a 200n
R1 a b 100
C1 a b 0.2p
L2 b if2 200n
L3 if2 c 200n
R2 c d 100
C2 c d 0.2p
L4 d 0 200n
Rl if2 0 50
.tran 20p 10n
.end",
            0.914766,
        ),
    ] {
        let amplitude = shooting_swing(text, "10n", "v(if)", &[]);
        assert!((amplitude / reference - 1.).abs() < 0.001, "{amplitude}");
        let fundamental = hb_fundamental(text, "100meg", "3", "v(if)", &[]);
        assert!(
            (fundamental / reference - 1.).abs() < 0.002,
            "{fundamental}"
        );
        // Even a mode disconnected from the readout must block publication.
        let growing = text.replace(".end", "Cx x 0 1p\nGx 0 x x 0 1\n.end");
        let hb = repeatable_periodic(
            &growing,
            &[
                "hb",
                "--fund",
                "100meg",
                "--harmonics",
                "3",
                "--probe",
                "v(if)",
            ],
            &[],
        );
        assert!(!hb.status.success() && hb.stdout.is_empty());
        let out = repeatable_pss(&growing, "10n", "v(if)", &[]);
        assert!(!out.status.success() && out.stdout.is_empty());
    }
}

#[test]
fn poincare_rejects_ambiguous_signed_capacitor_shunt() {
    // Ca rounds out of C, hiding the positive pole near 1e20.
    let deck = "signed capacitor shunt
C1 a z 2
C2 a z -1
Ca a 0 1e-20
Ra a 0 1
Rz z 0 1
G1 0 z z 0 3
V1 in 0 sin(0 1 1)
R2 in 0 1
.tran 0.01 1
.end";
    let out = repeatable_pss(deck, "1", "v(in)", &["--poincare"]);
    let log = String::from_utf8(out.stderr).unwrap();
    assert_eq!(out.status.code(), Some(5), "{log}");
    assert!(out.stdout.is_empty());
    assert!(log.contains("ambiguous Floquet charge rank"), "{log}");
}

#[test]
fn shooting_rejects_signed_charge_cancellation_at_a_pinned_node() {
    // The full charge determinant is -1. With p pinned, C2 rounds
    // out of the free (a,b) block and hides the pole at +1e20.
    let deck = "pinned signed capacitor shunt
Vp p 0 0
C1 a b 1
C2 b 0 1e-20
C3 b p -1
C4 b 0 1
R1 a b 1
G1 0 b b 0 1
V1 in 0 sin(0 1 1)
R2 in 0 1
.tran 0.01 1
.end";
    for args in [&[][..], &["--poincare"]] {
        let out = repeatable_pss(deck, "1", "v(in)", args);
        let log = String::from_utf8(out.stderr).unwrap();
        assert_eq!(out.status.code(), Some(5), "{args:?} {log}");
        assert!(out.stdout.is_empty());
        assert!(log.contains("ambiguous Floquet charge rank"), "{log}");
    }
}

#[test]
fn tiny_charge_return_preserves_the_unstable_common_mode() {
    // C2 = 2^-48 F, G1 = -2^-16 S. The isolated pair has poles
    // -1 and +2^32 even though TR-BDF2 damps both on this mesh.
    let deck = "fast unstable common mode
C1 a b 1
C2 b 0 3.552713678800501e-15
R1 a b 1
G1 0 b b 0 1.52587890625e-5
V1 in 0 sin(0 1 1)
R2 in 0 1
.tran 0.01 1
.end";
    for out in [
        repeatable_pss(deck, "1", "v(in)", &[]),
        repeatable_pss(deck, "1", "v(in)", &["--poincare"]),
        repeatable_periodic(
            deck,
            &["hb", "--fund", "1", "--harmonics", "3", "--probe", "v(in)"],
            &[],
        ),
    ] {
        let log = String::from_utf8(out.stderr).unwrap();
        assert!(
            matches!(out.status.code(), Some(4 | 5)) && out.stdout.is_empty(),
            "{log}"
        );
        assert!(
            log.contains("unstable orbit")
                || log.contains("UNKNOWN")
                || log.contains("UNDECIDABLE"),
            "{log}"
        );
    }
}
