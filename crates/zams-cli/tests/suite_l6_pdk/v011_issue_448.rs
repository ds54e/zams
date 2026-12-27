//! Issue #448. Statistical SIN offsets through the CLI's draw projection.
#[path = "../support/analysis_command.rs"]
mod analysis_command;
use std::{
    fs,
    process::{Command, Output},
    sync::atomic::{AtomicUsize, Ordering},
};

const DIVIDER: &str = "simulator lang=spectre
parameters dv=0
statistics {
    mismatch {
        vary dv dist=gauss std=0.01
    }
}
V1 (in 0) vsource type=sine sinedc=1.0+dv ampl=0.1 freq=1G mag=1
R1 (in out) resistor r=1k
R2 (out 0) resistor r=1k
ac1 ac start=1M stop=1M lin=1
tran1 tran stop=1n
";
const SINE: &str = "type=sine sinedc=1.0+dv ampl=0.1 freq=1G";
const HB: &[&str] = &["--fund", "1g", "--harmonics", "3", "--harmonic", "0"];

fn run(deck: &str, cmd: &str, args: &[&str]) -> Output {
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    let dir = std::env::temp_dir().join(format!(
        "zams-448-{}-{}",
        std::process::id(),
        NEXT.fetch_add(1, Ordering::Relaxed)
    ));
    fs::create_dir(&dir).unwrap();
    let name = if deck.starts_with("simulator") {
        "test.scs"
    } else {
        "test.sp"
    };
    fs::write(dir.join(name), deck).unwrap();
    let mut command = Command::new(env!("CARGO_BIN_EXE_zams"));
    command
        .current_dir(&dir)
        .args(analysis_command::args(cmd))
        .args(["--netlist", name]);
    if cmd != "stbmatch" {
        command.args(["--probe", "v(out)"]);
    }
    let output = command.args(args).output().unwrap();
    fs::remove_dir_all(dir).unwrap();
    output
}

fn report(deck: &str, cmd: &str, args: &[&str]) -> String {
    let out = run(deck, cmd, args);
    assert!(
        out.status.success(),
        "{cmd}: {}\n{deck}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn field(csv: &str, name: &str) -> f64 {
    let mut lines = csv.lines();
    let i = lines
        .next()
        .unwrap()
        .split(',')
        .position(|k| k == name)
        .unwrap_or_else(|| panic!("missing {name}: {csv}"));
    lines
        .next()
        .unwrap()
        .split(',')
        .nth(i)
        .unwrap()
        .parse()
        .unwrap_or_else(|_| panic!("invalid {name}: {csv}"))
}

fn near(actual: f64, expected: f64) {
    assert!((actual - expected).abs() < 1e-10, "{actual} vs {expected}");
}

fn check(deck: &str, cmd: &str, nominal: f64, signed: f64) {
    let csv = report(deck, cmd, if cmd == "hbmatch" { HB } else { &[] });
    assert_eq!(csv.lines().count(), 2, "{csv}");
    let (value, sensitivity, sigma) = match cmd {
        "acmatch" => {
            near(field(&csv, "rms"), signed.abs());
            near(field(&csv, "sensitivity_imag"), 0.);
            ("nominal_real", "sensitivity_real", "sigma_mag")
        }
        "hbmatch" => ("nominal_real", "sensitivity_real", "sigma_re"),
        _ => ("nominal", "sensitivity", "sigma"),
    };
    near(field(&csv, value), nominal);
    near(field(&csv, sensitivity), signed);
    near(field(&csv, sigma), signed.abs());
}

#[test]
fn sine_divider_matches_dc_and_harmonic_zero() {
    check(&DIVIDER.replace(SINE, "dc=1.0+dv"), "dcmatch", 0.5, 0.005);
    check(DIVIDER, "acmatch", 0.5, 0.);
    for cmd in ["dcmatch", "tranmatch", "hbmatch"] {
        check(DIVIDER, cmd, 0.5, 0.005);
    }
}

#[test]
fn acmatch_combines_the_offset_with_a_shared_phasor_draw_before_variance() {
    // Only the AC magnitude contributes to the linear divider response.
    check(
        &DIVIDER.replace("mag=1", "mag=1-dv"),
        "acmatch",
        0.5,
        -0.005,
    );
}

#[test]
fn explicit_dc_and_sinedc_are_independent() {
    let deck = DIVIDER.replace("sinedc=", "dc=2 sinedc=");
    check(&deck, "dcmatch", 1., 0.);
    check(&deck, "acmatch", 0.5, 0.);
    check(&deck, "tranmatch", 0.5, 0.005);
    check(
        &deck.replace("stop=1n", "stop=0.25n"),
        "tranmatch",
        0.55,
        0.005,
    );
    check(&deck, "hbmatch", 0.5, 0.005);
    // Stop well before the 1 ns time constant. The initial charge and
    // its sensitivity must come from the waveform, including sinedc.
    let initial = deck.replace(
        "tran1 tran stop=1n",
        "C1 (out 0) capacitor c=2p\ntran1 tran stop=1f maxstep=0.1f",
    );
    let csv = report(&initial, "tranmatch", &[]);
    assert!((field(&csv, "nominal") - 0.5).abs() < 1e-6, "{csv}");
    near(field(&csv, "sigma"), 0.005);

    let deck = deck.replace("dc=2 sinedc=1.0+dv", "dc=2-2*dv sinedc=1.0");
    check(&deck, "dcmatch", 1., -0.01);
    check(&deck, "acmatch", 0.5, 0.);
    check(&deck, "tranmatch", 0.5, 0.);
    check(&deck, "hbmatch", 0.5, 0.);
}

#[test]
fn transient_retains_initial_charge_and_differentiates_the_drive() {
    // Rth = 500 ohms, C = 2 pF. A cosine starts the capacitor at
    // 0.55 V, with the offset draw already present in its initial charge.
    let deck = DIVIDER
        .replace(
            SINE,
            "type=sine dc=2+2*dv sinedc=1-dv ampl=0.1 freq=1G sinephase=90",
        )
        .replace(
            "tran1 tran stop=1n",
            "C1 (out 0) capacitor c=2p\ntran1 tran stop=1n maxstep=1p",
        );
    let csv = report(&deck, "tranmatch", &[]);
    let b2 = std::f64::consts::TAU.powi(2);
    let at = |t: f64, cos| 0.5 + 0.05 * (cos + b2 * (-t).exp()) / (1. + b2);
    assert!((field(&csv, "nominal") - at(1., 1.)).abs() < 2e-6, "{csv}");
    near(field(&csv, "sensitivity"), -0.005);

    // At half a period, dV/dt = (0.45 V - V)/tau and dV/dz = -5 mV.
    let threshold = at(0.5, -1.);
    let timing = report(
        &deck,
        "tranmatch",
        &[
            "--threshold",
            &threshold.to_string(),
            "--direction",
            "falling",
        ],
    );
    assert!(
        (field(&timing, "nominal") - 0.5e-9).abs() < 2e-15,
        "{timing}"
    );
    let expected = 0.005e-9 / (0.45 - threshold);
    assert!(
        (field(&timing, "sensitivity") - expected).abs() < 1e-15,
        "{timing}"
    );
}

#[test]
fn issue_935_explicit_dc_does_not_inject_a_sine_startup_transient() {
    let deck = include_str!("../../../../tests/fixtures/issues/0935/rc.sp");
    let csv = report(deck, "tranmatch", &[]);
    assert_eq!(csv, report(&deck.replace("DC 1 ", ""), "tranmatch", &[]));
    // At two periods, V = -0.1 b (1 - exp(-2)) / (1 + b^2),
    // b = omega RC. Differentiate in R with sigma_R = 10 ohms.
    assert!((field(&csv, "nominal") + 0.0134216).abs() < 5e-7, "{csv}");
    assert!(
        (field(&csv, "sensitivity") - 0.00016960).abs() < 1e-8,
        "{csv}"
    );
    let crossing = run(
        deck,
        "tranmatch",
        &["--threshold", "0.5", "--direction", "falling"],
    );
    assert!(!crossing.status.success(), "{crossing:?}");
    assert!(String::from_utf8_lossy(&crossing.stderr).contains("crossing not found"));
}

#[test]
fn spice_sine_current_preserves_sign_phase_and_timing() {
    let deck = "current
.param dv=agauss(0,10u,1)
I1 out 0 SIN({1m+dv} 100u 1G 0 0 90) AC 1m
R1 out 0 500
.ac lin 1 1meg 1meg
.tran 1p 1n
.end";
    check(deck, "dcmatch", -0.55, -0.005);
    check(deck, "acmatch", -0.5, 0.);
    check(deck, "tranmatch", -0.55, -0.005);
    let csv = report(
        deck,
        "tranmatch",
        &["--threshold", "-0.5", "--direction", "rising"],
    );
    let slope = 0.05 * std::f64::consts::TAU * 1e9;
    assert!(
        (field(&csv, "sensitivity") * slope - 0.005).abs() < 1e-6,
        "{csv}"
    );
    let combined = deck.replace("SIN(", "DC 2m SIN(");
    check(&combined, "dcmatch", -1., 0.);
    check(&combined, "tranmatch", -0.55, -0.005);
}

#[test]
fn stbmatch_rebiases_a_nonlinear_loop_like_a_dc_source() {
    let deck = "loop
.param dv=agauss(0,.001,1)
I1 0 p SIN({.6+dv} .1 1k)
Vloop p n 0
G1 p 0 n 0 2
R1 p 0 1
C1 p 0 1
D1 p 0 1e-5 .025
.stb Vloop dec 20 .001 10
.end";
    let dc = report(
        &deck.replace("SIN({.6+dv} .1 1k)", "DC {.6+dv}"),
        "stbmatch",
        &[],
    );
    let sine = report(deck, "stbmatch", &[]);
    assert!(field(&dc, "sigma") > 0., "{dc}");
    near(field(&sine, "sigma"), field(&dc, "sigma"));
    let fixed = report(&deck.replace("SIN(", "DC .6 SIN("), "stbmatch", &[]);
    near(field(&fixed, "sigma"), 0.);
    let amplitude = deck.replace("{.6+dv} .1", ".6 {.1+dv}");
    let rejected = run(&amplitude, "stbmatch", &[]);
    assert!(!rejected.status.success());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("unsupported parameter at i1"));
}

#[test]
fn rejects_other_waveform_parameters() {
    for source in [
        "type=sine sinedc=1 ampl=0.1+dv freq=1G sinephase=30",
        "type=sine sinedc=1 ampl=0.1 freq=1G sinephase=30+dv",
        "type=pulse val0=dv val1=1 rise=1p fall=1p width=0.5n period=1n",
        "type=pwl wave=[0 dv 1n 1]",
    ] {
        for bias in ["", "dc=2 "] {
            let source = format!("{bias}{source}");
            for cmd in ["dcmatch", "acmatch", "tranmatch"] {
                let out = run(&DIVIDER.replace(SINE, &source), cmd, &[]);
                let err = String::from_utf8_lossy(&out.stderr);
                assert!(
                    !out.status.success() && err.contains("unsupported parameter at v1"),
                    "{cmd} {source}: {err}"
                );
            }
        }
    }
}
