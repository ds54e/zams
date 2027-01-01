//! Independent BVD, slow-time and stability checks for autonomous HB.
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    f64::consts::TAU,
    fs,
    process::{Command, Output},
};

const ARM: [&str; 2] = ["--resonator", "Lm,Rm,Cm"];
const KT: f64 = 1.380649e-23 * 300.15;
const WS: f64 = TAU * 10e6;
const CM: f64 = 20e-15;
const C0: f64 = 2e-12;
const LM: f64 = 1. / (WS * WS * CM);

fn run(deck: &str, args: &[&str]) -> Output {
    analysis("hb", deck, args)
}

fn analysis(command: &str, deck: &str, args: &[&str]) -> Output {
    let dir = test_dir::create("zams-m47");
    fs::write(dir.join("test.sp"), deck).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args(if command == "pnoise" {
            &["pss", "--pnoise"][..]
        } else {
            std::slice::from_ref(&command)
        })
        .args(["--netlist", "test.sp"])
        .args(args)
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    output
}

fn success(output: Output) -> String {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

fn refusal(output: Output) -> String {
    assert!(
        !output.status.success() && output.stdout.is_empty(),
        "{output:?}"
    );
    String::from_utf8(output.stderr).unwrap()
}

fn crystal(q: f64, gain: f64) -> String {
    let rm = WS * LM / q;
    let wp = WS * (1. + CM / C0).sqrt();
    let reactance = 1. / (wp * C0);
    let loss = rm / (rm * rm + reactance * reactance);
    format!(
        "Quartz
Cm j 0 {CM:e}
C0 x 0 {C0:e}
Rm i j {rm:e}
Lm x i {LM:e}
Bnl x 0 I=-{:e}*v(x)+{:e}*v(x)*v(x)*v(x)
.hb auto 10meg 7 v(x)
",
        gain * loss,
        4. * (gain - 1.) * loss / 3.
    )
}

fn field<'a>(csv: &'a str, name: &str) -> &'a str {
    let mut lines = csv.lines();
    let index = lines
        .next()
        .unwrap()
        .split(',')
        .position(|v| v == name)
        .unwrap();
    lines.next().unwrap().split(',').nth(index).unwrap()
}

fn value(csv: &str, name: &str) -> f64 {
    field(csv, name).parse().unwrap()
}

fn fundamental(csv: &str) -> [f64; 3] {
    // Split after the quoted probe, which may itself contain a comma.
    let row = csv.lines().nth(2).unwrap().rsplit_once('"').unwrap().1;
    let cells: Vec<_> = row
        .split(',')
        .skip(1)
        .map(|v| v.parse::<f64>().unwrap())
        .collect();
    [cells[0], cells[3], cells[4]]
}

#[test]
fn resonator_hb_refines_the_mos_cutoff_before_reporting() {
    let deck = "10 MHz Pierce crystal oscillator, level-1 NMOS
Vdd vdd 0 1.8
Rb vdd d 20k
M1 d g 0 0 nn w=4u l=1u
Rf d g 100k
C1 g 0 12p
C2 d 0 12p
Lm g m1 10m
Rm m1 m2 30
Cm m2 d 25.33f
C0 g d 2p
.model nn nmos vto=0.5 kp=200u lambda=0.05
.end";
    let flags = |order| {
        [
            "--autonomous",
            "--probe",
            "v(g,d)",
            "--fund-band",
            "9.7meg,10.5meg",
            "--harmonics",
            order,
            ARM[0],
            ARM[1],
        ]
    };
    let csv = success(run(deck, &flags("7")));
    let hz = value(&csv, "f0_hz");
    // Independent free-running HB with the entire motional arm present.
    assert!((hz - 10_015_974.806).abs() < 0.1, "{hz}");
    assert!((value(&csv, "neg_r_ohm") + 30.).abs() <= 30e-6);
    let start = value(&csv, "t_start_s");
    assert!(start > 0. && value(&csv, "t_90_s") > start);
    assert!(value(&csv, "mu2_abs") < 1.);
    let spectrum = success(run(deck, &[&flags("7")[..], &["--spectrum"]].concat()));
    assert_eq!(spectrum.lines().count(), 9);
    let [f, amp, ..] = fundamental(&spectrum);
    assert_eq!(hz, f);
    assert!((amp - 1.1791075).abs() < 1e-5);

    // The wider device also crosses the body-diode transition. Its
    // conversion Jacobian must agree on both quadrature grids.
    let wide = deck.replace("w=4u", "w=8u");
    let csv = success(run(&wide, &flags("31")));
    assert!((value(&csv, "f0_hz") - 10_015_980.48).abs() < 0.1);
    assert!(value(&csv, "mu2_abs") < 1.);
}

// Issue 2251. The CMOS inverter drives both gates far past cutoff.
#[test]
fn issue_2251_resonator_hb_follows_a_strong_cmos_inverter() {
    let pierce = |n: &str, p: &str, esr: &str| {
        format!(
            "CMOS Pierce oscillator, 10 MHz crystal
.model n nmos level=1 vto=0.5 kp=200u lambda=0.05
.model p pmos level=1 vto=-0.5 kp=70u lambda=0.05
Vdd vdd 0 1.8
Mn o i 0 0 n w={n} l=0.5u
Mp o i vdd vdd p w={p} l=0.5u
Rf i o 1meg
C1 i 0 12p
C2 o 0 12p
C0 i o 3p
Lm i m1 10m
Rm m1 m2 {esr}
Cm m2 o 25.33029591f
.end"
        )
    };
    let solve = |deck: &str, harmonics: &str, threads: &str, spectrum: bool| {
        let mut flags = vec![
            "--autonomous",
            "--probe",
            "v(i,o)",
            "--fund-band",
            "9.9meg,10.2meg",
            "--harmonics",
            harmonics,
            "--threads",
            threads,
            ARM[0],
            ARM[1],
        ];
        if spectrum {
            flags.push("--spectrum");
        }
        success(run(deck, &flags))
    };
    // Independent free-running HB with the entire motional arm present.
    let strong = pierce("10u", "30u", "300");
    let lossy = pierce("10u", "30u", "1000");
    let weaker = ["100", "300"].map(|esr| pierce("5u", "15u", esr));
    let cases = [
        (&strong, "15", "1", 10_016_958.436),
        (&strong, "15", "4", 10_016_958.436),
        (&strong, "15", "8", 10_016_958.436),
        (&strong, "7", "1", 10_016_958.436),
        (&weaker[0], "15", "1", 10_014_389.281),
        (&weaker[1], "15", "1", 10_015_762.559),
        (&lossy, "15", "1", f64::NAN),
    ];
    let solve = &solve;
    let spectra = std::thread::scope(|s| {
        let jobs =
            cases.map(|(deck, k, threads, _)| s.spawn(move || solve(deck, k, threads, true)));
        jobs.map(|job| job.join().unwrap())
    });
    for (csv, (.., hz)) in spectra.iter().zip(cases) {
        let f = fundamental(csv)[0];
        assert!(hz.is_nan() || (f - hz).abs() < 0.1, "{f} {hz}");
    }
    assert_eq!(spectra[0], spectra[1]);
    assert_eq!(spectra[0], spectra[2]);

    // The table reuses the selected network for pulling and startup.
    let tables = std::thread::scope(|scope| {
        let jobs = ["1", "4", "8"].map(|threads| {
            let strong = &strong;
            scope.spawn(move || solve(strong, "15", threads, false))
        });
        jobs.map(|job| job.join().unwrap())
    });
    assert_eq!(tables[0], tables[1]);
    assert_eq!(tables[0], tables[2]);
    let csv = &tables[0];
    assert_eq!(value(csv, "f0_hz"), fundamental(&spectra[0])[0]);
    assert!((value(csv, "sf") - 5.3876).abs() < 1e-3);
    assert!((value(csv, "pull_ppm_per_pf") + 122.45).abs() < 0.1);
    assert!(value(csv, "t_start_s") > 0.);
    assert!(value(csv, "t_90_s") > value(csv, "t_start_s"));
}

#[test]
fn issue_2001_pierce_high_q_full_hb_and_mc() {
    let deck = "10 MHz Pierce
.param lx=20m cx=12.665f
Vdd vdd 0 1.8
Rb vdd d 20k
B1 d 0 i='400u*pow(0.1*ln(1+exp((v(g)-0.5)/0.1)),2)'
Rf d g 100k
C1 g 0 12p
C2 d 0 12p
Lm g m1 {lx}
Rm m1 m2 30
Cm m2 d {cx}
C0 g d 2p";
    let args = [
        "--autonomous",
        "--probe",
        "v(g,d)",
        "--fund",
        "10meg",
        "--band",
        "9.95meg,10.05meg",
        "--harmonics",
        "31",
    ];
    // Independent clamped-arm solutions. These exercise the final slope
    // check, the timing adjoint and the amplitude ladder, respectively.
    for (l, c, reference) in [
        ("lx=20m", "cx=12.665f", 10_008_005.237),
        ("lx=30m", "cx=8.4433f", 10_005_376.733),
        ("lx=40m", "cx=6.3325f", 10_004_032.622),
    ] {
        let solve = |threads| {
            let flags = [&args[..], &["--set", l, "--set", c, "--threads", threads]].concat();
            success(run(deck, &flags))
        };
        let orbit = solve("1");
        assert_eq!(orbit, solve("4"));
        let [hz, peak, phase] = fundamental(&orbit);
        assert!((hz - reference).abs() < 0.1, "{hz}");
        assert!((peak - 2.1).abs() < 0.01, "{peak}");
        assert_eq!(phase, 0.);
    }
    let flags = [&args[..], &["--runs", "2", "--seed", "1", "--threads", "1"]].concat();
    let trials = success(analysis("mc", deck, &flags));
    assert_eq!(trials.lines().count(), 3);
    for row in trials.lines().skip(1) {
        let hz: f64 = row.split(',').nth(2).unwrap().parse().unwrap();
        assert!((hz - 10_008_005.237).abs() < 0.1, "{row}");
    }
}

#[test]
fn crystal_clamped_arm_matches_full_hb_and_scales_to_q_1e7() {
    for q in [1e4, 1e5, 1e6, 1e7] {
        // SF=2 leaves a marginal DC mode. SF=3 damps it and doubles
        // the expected amplitude exponent compared to unit excess gain.
        let deck = crystal(q, 3.);
        let output = run(&deck, &ARM);
        let diagnostics = String::from_utf8_lossy(&output.stderr).into_owned();
        let csv = success(output);
        assert_eq!(csv.lines().count(), 2);
        let rm = WS * LM / q;
        let residual: f64 = diagnostics
            .split("impedance_residual_ohm=")
            .nth(1)
            .unwrap()
            .split_whitespace()
            .next()
            .unwrap()
            .parse()
            .unwrap();
        assert!(residual <= 1e-6 * rm);
        assert!((value(&csv, "neg_r_ohm") + rm).abs() <= 1e-6 * rm);
        let f = value(&csv, "f0_hz");
        let d = value(&csv, "detuning_ppm") * 1e-6;
        assert!((TAU * f / WS - 1. - d).abs() < 1e-14);
        if q == 1e5 {
            let [full, ..] = fundamental(&success(run(&deck, &[])));
            assert!((f / full - 1.).abs() < 2e-8);
        }
        let [_, peak, phase] = fundamental(&success(run(&deck, &[ARM[0], ARM[1], "--spectrum"])));
        assert_eq!(phase, 0.);
        let arm_current = peak / rm.hypot(WS * LM * d * (2. + d) / (1. + d));
        assert!((value(&csv, "arm_current_a") / arm_current - 1.).abs() < 1e-6);
        assert!(
            (value(&csv, "p_xtal_uw") / (0.5 * arm_current.powi(2) * rm * 1e6) - 1.).abs() < 1e-6
        );
        let pull = -CM / (2. * C0 * C0) * 1e-6;
        assert!((value(&csv, "pull_ppm_per_pf") / pull - 1.).abs() < 0.02);
        let gap = value(&csv, "one_minus_mu2");
        assert!(
            (gap * q / (2. * TAU) - 1.).abs() < 0.02
                && (gap + value(&csv, "mu2_abs") - 1.).abs() < 1e-15
        );
    }
}

const SERIES: &str = "Sensed arm
Lm x i 100u
Rm i j 10
Cm j 0 25p
Vs a x 0
Hsense s 0 Vs 1k
.hb auto 3.18meg 7 v(x)
";

#[test]
fn crystal_sf_below_one_never_prints_a_row() {
    for (law, expected) in [
        ("9.8m*v(s)", "SF=0.98"),
        ("-10m*v(s)", "SF=-1"),
        // Fundamental gain/Rm = 2 - 1.25 a^2 + 0.25 a^4, roots at 1 and 2.
        (
            "0.02*v(s)-0.016666666666666666*v(s)^3+0.004*v(s)^5",
            "2 crossings",
        ),
        ("0.02*v(s)", "0 crossings"),
    ] {
        let err = refusal(run(&format!("{SERIES}Bamp a 0 V={law}\n"), &ARM));
        assert!(err.contains(expected), "{err}");
    }
}

// Integrate the actual Q=200 carrier equations independently by RK4.
// s=1000 I, u=Vc/(omega L * 1 mA), b=filtered s^2, theta=omega t.
// Scaling R and the sustaining voltage by 1/100 and the RC by 100
// preserves the amplitude/bias time scales in units of 2 L / R.
fn transient_90() -> f64 {
    let derivative = |[s, u, b]: [f64; 3]| {
        [
            -u + s * (1. - (2. / 3.) * s * s - b) / 200.,
            s,
            (s * s - b) / 4000.,
        ]
    };
    let add = |x: [f64; 3], k: [f64; 3], dt: f64| std::array::from_fn(|i| x[i] + dt * k[i]);
    let mut x = [1e3 * (2. * KT / 100e-6).sqrt(), 0., 0.];
    let h = TAU / 128.;
    for i in 0..150_000 {
        if x[0].hypot(x[1]) >= 0.9 {
            return i as f64 * h / 20e6;
        }
        let k1 = derivative(x);
        let k2 = derivative(add(x, k1, 0.5 * h));
        let k3 = derivative(add(x, k2, 0.5 * h));
        let k4 = derivative(add(x, k3, h));
        x = std::array::from_fn(|j| x[j] + h * (k1[j] + 2. * k2[j] + 2. * k3[j] + k4[j]) / 6.);
    }
    panic!("Q=200 reference did not start");
}

#[test]
fn crystal_slow_bias_rejects_quasistatic_startup() {
    let deck = format!(
        "{}Bamp a 0 V=0.0002*v(s)-0.00006666666666666667*v(s)^3-0.0001*v(b)*v(s)
Rb b 0 100k
Cb b 0 200n
Bdet 0 b I=0.00001*v(s)^2
",
        SERIES.replace("j 10\n", "j 0.1\n")
    );
    let csv = success(run(&deck, &[ARM[0], ARM[1], "--threads", "1"]));
    assert_eq!(field(&csv, "envelope"), "coupled");
    let t = value(&csv, "t_90_s");
    assert!((t / (100. * transient_90()) - 1.).abs() < 0.05, "{csv}");
    assert!(value(&csv, "t_start_s") < t);
    // At A=1 mA and b=1/2 the averaged (A/mA,b) Jacobian is
    // [-500, -500; 50, -50]. Use the slower of its two eigenvalues.
    let lambda = (-550. + 102500_f64.sqrt()) / 2.;
    let gap = -(lambda * TAU / 20e6).exp_m1();
    assert!(
        (value(&csv, "one_minus_mu2") / gap - 1.).abs() < 1e-4,
        "{csv}"
    );
    assert!((value(&csv, "mu2_abs") + value(&csv, "one_minus_mu2") - 1.).abs() < 1e-15);
}

#[test]
fn resonator_table_refuses_squegging_and_hidden_growth() {
    // Same static gain as the slow-bias fixture but the instantaneous
    // cubic reinforces growth. [500, -1500; 50, -50] has poles +200, +250.
    let agc = format!(
        "{}Bamp a 0 V=0.0002*v(s)+0.00006666666666666667*v(s)^3-0.0003*v(b)*v(s)
Rb b 0 100k
Cb b 0 200n
Bdet 0 b I=0.00001*v(s)^2
",
        SERIES.replace("j 10\n", "j 0.1\n")
    );
    let f0 = WS * (1. + CM / C0).sqrt() / TAU;
    let hidden = format!(
        "{}Cz z 0 1\nGz z 0 z 0 -{:e}\n",
        crystal(1e5, 3.),
        1e-3 * f0
    );
    for deck in [agc, hidden] {
        for extra in [&[][..], &["--pnoise", "10k"][..]] {
            let err = refusal(run(&deck, &[&ARM[..], extra, &["--threads", "1"]].concat()));
            assert!(err.contains("unstable transverse Floquet"), "{err}");
        }
    }
}

#[test]
fn pierce_table_checks_stability_before_startup() {
    // At Q=1e4 the higher gain still permits a forced spectrum, but
    // startup on that unstable branch used to fail with a Newton error.
    let pierce = |gm| {
        format!(
            "Pierce
Lm x i {LM:e}
Rm i j {:e}
Cm j y {CM:e}
C0 x y 2p
C1 x 0 10p
C2 y 0 10p
Rf x y 10meg
Ro y 0 100k
Bamp y 0 I={gm}u*v(x)-0.0001*v(x)^3
.hb auto 10meg 7 v(x,y)
",
            WS * LM / 1e4
        )
    };
    let stable = success(run(&pierce(110), &ARM));
    assert!(value(&stable, "one_minus_mu2") > 0.);
    let unstable = pierce(300);
    success(run(&unstable, &[ARM[0], ARM[1], "--spectrum"]));
    let err = refusal(run(&unstable, &ARM));
    assert!(err.contains("unstable transverse Floquet"), "{err}");
}

#[test]
fn resonator_rejects_close_crossings_in_every_readout() {
    // Q=20000, SF=2. For u=(A/mA)^2 the excess fundamental gain
    // is (1-u)(1-u/a)(1-u/b). Undo the cosine projections of s^3,5,7.
    for a in [1.1, 1.05, 1.2, 1.001] {
        let b = 2.5;
        let deck = format!(
            "{}Bamp a 0 V=0.0002*v(s)-{:e}*v(s)^3+{:e}*v(s)^5-{:e}*v(s)^7\n",
            SERIES.replace("j 10\n", "j 0.1\n"),
            1e-4 * (1. + 1. / a + 1. / b) * 4. / 3.,
            1e-4 * (1. / a + 1. / b + 1. / (a * b)) * 8. / 5.,
            1e-4 / (a * b) * 64. / 35.
        );
        for (command, extra) in [
            ("hb", &[][..]),
            ("hb", &["--spectrum"]),
            ("hb", &["--pnoise", "10k"]),
            ("hb", &["--report", "summary"]),
            ("pss", &["--autonomous", "--engine", "hb"]),
        ] {
            let err = refusal(analysis(
                command,
                &deck,
                &[&ARM[..], extra, &["--threads", "1"]].concat(),
            ));
            assert!(err.contains("2 crossings"), "{a} {extra:?} {err}");
        }
    }
}

#[test]
fn resonator_checks_beyond_first_crossing_and_refuses_incomplete_scan() {
    let series = SERIES.replace("j 10\n", "j 0.1\n");
    // Excess gain (1-u)(1-u/400) changes sign again at 20 mA.
    let far = format!(
        "{series}Bamp a 0 V=0.0002*v(s)-{:e}*v(s)^3+4e-7*v(s)^5\n",
        1e-4 * 1.0025 * 4. / 3.
    );
    let err = refusal(run(&far, &ARM));
    assert!(err.contains("2 crossings"), "{err}");

    // A separate algebraic equation loses its real solution beyond the
    // first crossing. No DC offset can make mean(z+z^2) less than -1/4.
    let fails = format!("{series}Bamp a 0 V=0.0002*v(s)-0.00013333333333333334*v(s)^3\nBbad z 0 I=v(z)+v(z)^2+0.05*v(s)^2\n");
    let err = refusal(run(&fails, &[ARM[0], ARM[1], "--spectrum"]));
    assert!(err.contains("incomplete scan after 1 crossing"), "{err}");
}

#[test]
fn deflated_mu2_certifies_q_1e7_but_rejects_hidden_slow_growth() {
    let args = [ARM[0], ARM[1], "--pnoise", "10k,100k"];
    for q in [1e5, 1e6, 1e7] {
        // SF=3 gives positive mean differential conductance at saturation.
        let deck = crystal(q, 3.);
        let csv = success(run(&deck, &args));
        for row in csv.lines().skip(1) {
            let mut cols = row.split(',').map(|v| v.parse::<f64>().unwrap());
            let df = cols.next().unwrap();
            let db = cols.next().unwrap();
            let rm = WS * LM / q;
            let a = WS * (1. + CM / C0).sqrt() * C0;
            let leeson = KT * rm / (TAU * df * LM * a).powi(2);
            assert!((db - 10. * leeson.log10()).abs() <= 0.2, "{row}");
        }
    }
    let deck = crystal(1e7, 3.);
    let f0 = WS * (1. + CM / C0).sqrt() / TAU;
    let hidden = format!("{deck}Cz z 0 1\n");
    let growth = format!("{hidden}Gz z 0 z 0 -{:e}\n", 1e-8 * f0);
    let err = refusal(run(&growth, &args));
    assert!(err.contains("transverse Floquet"), "{err}");
    let err = refusal(run(&hidden, &args));
    assert!(err.contains("transverse Floquet"), "{err}");

    // At Q=1e5 the mesh separates the amplitude mode. The remaining
    // near-unit pair must reach deflation and recover the added pole.
    // The isolated capacitor is tested directly in hb/deflated.rs too,
    // since an ideal open DC row cannot get past circuit initialization.
    let growth = format!(
        "{}Cz z 0 1\nGz z 0 z 0 -{:e}\n",
        crystal(1e5, 3.),
        1e-8 * f0
    );
    for mode in [&args[..], &ARM[..]] {
        let err = refusal(run(&growth, &[mode, &["--threads", "1"]].concat()));
        let exponent = err
            .split_once("transverse Floquet deflation: unresolved exponent ")
            .unwrap_or_else(|| panic!("{err}"))
            .1
            .split(',')
            .next()
            .unwrap()
            .parse::<f64>()
            .unwrap();
        assert!((exponent / (1e-8 * f0) - 1.).abs() < 1e-6, "{err}");
    }
}

#[test]
fn sg13g2_vco_single_ended_hb_recovers_the_differential_mode() {
    let deck = include_str!("../../../../tests/real_circuits/sg13g2_vco/circuit.sp");
    let solve = |probe| {
        run(
            deck,
            &[
                "--autonomous",
                "--fund-band",
                "2.2G,2.4G",
                "--probe",
                probe,
                "--threads",
                "1",
            ],
        )
    };
    let out = solve("v(out)");
    assert!(String::from_utf8_lossy(&out.stderr).contains("differential peer neg"));
    let [f, a, phase] = fundamental(&success(out));
    let [other, ..] = fundamental(&success(solve("v(out,neg)")));
    assert!((f / other - 1.).abs() < 1e-9 && (2.2e9..=2.4e9).contains(&f));
    assert!((0.39..=0.52).contains(&(2. * a)));
    assert_eq!(phase, 0.);
    let passive = "Passive tank\nL1 out 0 4n\nC1 out 0 1.2p\nR1 out 0 1k\n";
    let err = refusal(run(
        passive,
        &[
            "--autonomous",
            "--fund-band",
            "2.2G,2.4G",
            "--probe",
            "v(out)",
        ],
    ));
    assert!(err.contains("negative-conductance") && err.contains("susceptance zero"));
}

#[test]
fn resonator_thread_counts_and_aliases_agree() {
    let deck = crystal(1e7, 3.);
    for extra in [&[][..], &["--pnoise", "10k,100k"][..], &["--spectrum"][..]] {
        let solve = |i: usize| {
            success(run(
                &deck,
                &[&ARM[..], extra, &["--threads", &i.to_string()]].concat(),
            ))
        };
        let serial = solve(1);
        for i in 2..=20 {
            assert_eq!(solve(i), serial, "threads={i}");
        }
    }
    let reversed = deck
        .replace("Lm x i", "Lm i x")
        .replace("Rm i j", "Rm j i")
        .replace("Cm j 0", "Cm 0 j");
    let alias = [
        "--autonomous",
        "--engine",
        "hb",
        "--fund-band",
        "9meg,11meg",
        ARM[0],
        ARM[1],
    ];
    let pnoise = success(analysis(
        "pnoise",
        &reversed,
        &[&alias[..], &["--frequency", "10k"]].concat(),
    ));
    assert_eq!(
        pnoise,
        success(run(&deck, &[ARM[0], ARM[1], "--pnoise", "10k"]))
    );
    let wave = success(analysis("pss", &reversed, &alias));
    assert!(wave.starts_with("time_s,v(x)"));
    for command in ["pss", "pnoise"] {
        for flag in [&ARM, ["--fund-band", "9meg,11meg"].as_ref()] {
            assert!(refusal(analysis(command, &deck, flag)).contains("--engine hb"));
        }
    }
    let json = success(run(&deck, &[ARM[0], ARM[1], "--json"]));
    assert!(json.contains("\"envelope\"") && json.contains("\"quasistatic\""));
}

#[test]
fn resonator_requires_an_isolated_arm_and_in_band_root() {
    let deck = crystal(1e5, 2.);
    refusal(run(&format!("{deck}Rtap i 0 1meg\n"), &ARM));
    refusal(run(&deck, &["--resonator", "Rm,Lm,Cm"]));
    refusal(run(&deck, &[ARM[0], ARM[1], "--fund-band", "9meg,10meg"]));
    refusal(run(&deck, &["--fund-band", "10meg,9meg"]));
    let err = refusal(run(
        &deck,
        &[
            ARM[0],
            ARM[1],
            "--fund",
            "5meg",
            "--fund-band",
            "9meg,11meg",
        ],
    ));
    assert!(
        err.contains("--fund ") && err.contains("--fund-band"),
        "{err}"
    );
    let err = refusal(analysis("pss", &deck, &["--engine", "hb", ARM[0], ARM[1]]));
    assert!(err.contains("--autonomous"), "{err}");
    let driven = deck.replace(".hb auto 10meg 7 v(x)", ".hb 10meg 7");
    for flag in [&ARM, ["--fund-band", "9meg,11meg"].as_ref()] {
        assert!(refusal(run(&driven, flag)).contains("autonomous"));
    }
}

#[test]
fn pierce_resonator_with_an_overtone_or_spurious_mode() {
    let deck = "10 MHz Pierce oscillator
Vdd vdd 0 1.8
Rb vdd d 20k
B1 d 0 i='400u*pow(0.1*ln(1+exp((v(g)-0.5)/0.1)),2)'
Rf d g 100k
C1 g 0 12p
C2 d 0 12p
Lm g m1 10m
Rm m1 m2 30
Cm m2 d 25.33f
C0 g d 2p
L3 g n1 0.009868105
R3 n1 n2 60
C3 n2 d 2.81444e-15
.end";
    let spurious = deck
        .replace("0.009868105", "100m")
        .replace("n2 60", "n2 300")
        .replace("2.81444e-15", "2.38762f");
    for (model, k) in [(deck, "11"), (deck, "31"), (&spurious, "21")] {
        let csv = success(run(
            model,
            &[
                "--autonomous",
                "--fund-band",
                "9.7meg,10.5meg",
                ARM[0],
                ARM[1],
                "--probe",
                "v(g,d)",
                "--harmonics",
                k,
                "--threads",
                "1",
            ],
        ));
        assert!(value(&csv, "one_minus_mu2") > 0., "{csv}");
        assert!(value(&csv, "t_90_s") > value(&csv, "t_start_s"));
        if model == deck {
            // At the fundamental the overtone looks like 3.16 fF in
            // parallel with C0. Allow 1 Hz and 0.1% for the higher tones.
            assert!((value(&csv, "f0_hz") - 10_015_939.4).abs() < 1., "{csv}");
            assert!(
                (value(&csv, "arm_current_a") / 1.052e-3 - 1.).abs() < 1e-3,
                "{csv}"
            );
            assert!((value(&csv, "sf") - 5.752).abs() < 0.001, "{csv}");
        }
    }
}
