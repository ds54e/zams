#[path = "../support/test_dir.rs"]
mod test_dir;

use std::fs;
use std::process::{Command, Output};

fn run(deck: &str, args: &[&str]) -> Output {
    let dir = test_dir::create("zams-hb-issues");
    fs::write(dir.join("test.sp"), deck).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args(args)
        .args(["--netlist", "test.sp"])
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    out
}

fn success(out: &Output) -> &str {
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    std::str::from_utf8(&out.stdout).unwrap()
}

#[test]
fn open_subohm_resistor_preserves_hb_spectrum_and_readouts() {
    let deck = "* half-wave detector
V1 in 0 sin(0.4 0.2 1g)
R1 in out 1k
R2 out 0 1k
D1 out 0 dm
.model dm D is=1e-14 cjo=5f";
    let two = deck.replace("V1 in 0", "V2 mid 0 sin(0 0.02 1.1g)\nV1 in mid");
    for mode in [
        &[][..],
        &["--pac", "1meg", "--source", "V1"],
        &["--pxf", "1meg"],
        &["--pnoise", "1meg"],
        &["--sens", "v(out)"],
        &["--tones", "1g,1.1g"],
    ] {
        let mut args = vec!["hb", "--harmonics", "7"];
        let input = if mode.starts_with(&["--tones"]) {
            &two
        } else {
            args.extend(["--fund", "1g"]);
            deck
        };
        if !mode.starts_with(&["--sens"]) {
            args.extend(["--probe", "v(out)"]);
        }
        args.extend(mode);
        let simulate = |stub: &str, threads| {
            let deck = format!("{input}\n{stub}\n.end");
            let mut args = args.clone();
            args.extend(["--threads", threads]);
            success(&run(&deck, &args)).to_owned()
        };
        let base = simulate("", "1");
        let stub = simulate("Rs out x 0.1", "1");
        assert_eq!(stub, simulate("Rs out x 0.1", "4"), "{mode:?}");
        // The stub adds a named sensitivity, identically zero.
        let mut rows = stub.lines();
        if mode.starts_with(&["--sens"]) {
            let rs = rows.find(|row| row.contains("\"rs\"")).unwrap();
            assert!(rs
                .split(',')
                .skip(7)
                .all(|v| v.parse::<f64>().unwrap() == 0.));
        }
        assert!(
            stub.lines()
                .filter(|row| !row.contains("\"rs\""))
                .eq(base.lines()),
            "HB result changed with an open resistor for {mode:?}"
        );
    }
}

fn oscillator(kick: &str) -> String {
    format!(
        "* LC negative-conductance oscillator with completed 200ps startup kick
L1 tank 0 15.915494309189533n
C1 tank 0 15.915494309189533p
R1 tank 0 500
Bneg tank 0 I = -6e-3*v(tank) + 2e-3*v(tank)^3
{kick}
.tran 20p 25n
.end"
    )
}

const PSS: &[&str] = &[
    "pss",
    "--autonomous",
    "--engine",
    "hb",
    "--probe",
    "v(tank)",
    "--fund",
    "318.3meg",
    "--harmonics",
    "9",
];
const KICK: &str = "Ikick 0 tank PWL(0 0 100p 5m 200p 0)";

#[test]
fn issue_419_completed_startup_preserves_the_entire_pss_waveform() {
    let bare = run(&oscillator(""), PSS);
    let reference = success(&bare);
    assert!(reference.starts_with("time_s,v(tank)\n"));
    let (period, _) = reference.lines().last().unwrap().split_once(',').unwrap();
    let peak = reference
        .lines()
        .skip(1)
        .map(|row| row.split_once(',').unwrap().1.parse::<f64>().unwrap().abs())
        .fold(0., f64::max);
    assert!((310e6..320e6).contains(&period.parse::<f64>().unwrap().recip()));
    assert!((1.6..1.7).contains(&peak));
    for kick in [KICK, "Ikick 0 tank PWL(0 0 50p 5m 150p 5m 200p 0) TD=1n"] {
        let out = run(&oscillator(kick), PSS);
        assert_eq!(success(&out), reference);
        assert!(String::from_utf8_lossy(&out.stderr).contains("ikick at terminal DC bias"));
    }
}

#[test]
fn issue_419_pnoise_uses_the_final_bias_even_when_it_differs_from_startup() {
    let mut args = PSS.to_vec();
    args.insert(1, "--pnoise");
    args.extend(["--frequency", "100k"]);
    for (baseline, startup) in [
        ("", KICK),
        (
            "Ikick 0 tank DC 1m",
            "Ikick 0 tank PWL(0 0 100p 5m 200p 1m)",
        ),
        (
            "Ikick 0 tank DC 1m",
            "Ikick 0 tank PWL(0 0 100p 1m 200p 1m)",
        ),
    ] {
        let dc = run(&oscillator(baseline), &args);
        let ramp = run(&oscillator(startup), &args);
        assert!(success(&dc).contains("100000,"));
        assert_eq!(success(&ramp), success(&dc));
    }
}

#[test]
fn issue_419_continuing_drives_and_exponential_tails_are_rejected() {
    for wave in [
        "PWL(0 0 1 1)",
        "PULSE(0 5m 0 100p 100p 0 1n)",
        "PULSE(0 5m 0 100p 100p 0 1u)",
        "PWL(0 0 100p 5m 200p 0) R=0",
        "EXP(0 5m 0 10p 100p 10p)",
    ] {
        let out = run(&oscillator(&format!("Ikick 0 tank {wave}")), PSS);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success() && out.stdout.is_empty(), "{wave}");
        assert!(
            err.contains("autonomous HB requires finite DC sources"),
            "{wave}: {err}"
        );
    }
}

const KNEE: &str = "* Biased diode RF limiter / detector stage crossing FC * VJ = 0.5 V
Vin in 0 SIN(0.55 0.45 1e9)
R1 in mid 100
Cmid mid 0 2p
R2 mid out 100
D1 out 0 dmod
C1 out 0 2p
.model dmod D(IS=1e-14 CJO=0.5p)
.end";

#[test]
fn issue_539_diode_knee_passes_with_local_warnings_in_hb_and_envelope() {
    for (extra, frames, fundamental, context) in [
        (&[][..], 1, 0.090975, "HB"),
        (
            &["--envelope", "--dtau", "2n", "--iq", "0,0;2,0"][..],
            2,
            0.159755,
            "HB envelope step 1",
        ),
    ] {
        let mut args = vec![
            "hb",
            "--fund",
            "1e9",
            "--harmonics",
            "31",
            "--probe",
            "v(out)",
        ];
        args.extend(extra);
        let out = run(KNEE, &args);
        let mut lines = success(&out).lines();
        let header = lines.next().unwrap();
        let column = |name| header.split(',').position(|s| s == name).unwrap();
        let rows: Vec<_> = lines.collect();
        assert_eq!(rows.len(), frames * 32);
        let mut amplitudes = Vec::new();
        for (h, row) in rows[rows.len() - 32..].iter().enumerate() {
            let fields: Vec<_> = row.split(',').collect();
            assert_eq!(fields[column("harmonic")].parse::<usize>().unwrap(), h);
            let amplitude = fields[column("amplitude")].parse::<f64>().unwrap();
            assert!(amplitude.is_finite());
            amplitudes.push(amplitude);
        }
        assert!((amplitudes[1] - fundamental).abs() < 1e-6);
        assert!((1e-12..1e-9).contains(&amplitudes[31]));
        let err = String::from_utf8_lossy(&out.stderr);
        let warning = format!("warning: {context} harmonic 31 exceeds local tolerance");
        assert_eq!(err.matches(&warning).count(), 1, "{err}");
    }
}

#[test]
fn issue_539_underresolved_conduction_pulses_still_fail_verification() {
    for extra in [
        &[][..],
        &["--envelope", "--dtau", "2u", "--iq", "0,0;1,0"][..],
    ] {
        let mut args = vec!["hb", "--probe", "v(out)"];
        args.extend(extra);
        let out = run(include_str!("../sp/envelope-peak.sp"), &args);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success() && out.stdout.is_empty(), "{err}");
        assert!(
            err.contains("harmonic truncation") && err.contains("K=1"),
            "{err}"
        );
    }
}

#[test]
fn issue_1330_absolute_tolerances_follow_the_ac_equation_units() {
    // The missing second harmonic is 30 fA on a 1 nA scale, or 30 nV on
    // a 1 mV scale. Tightening the corresponding tolerance must reject it.
    let current = "R1 in out 1G\nB1 out 0 I=1.2e-13*v(in)^2";
    let voltage = "R1 out 0 1k\nB1 out 0 V=v(in)+0.12*v(in)^2";
    for (source, load, tight, grid) in [
        (
            "V1 in 0 SIN(0 1 1meg)",
            current,
            "abstol=1f",
            ["--fund", "1meg"],
        ),
        (
            "V1 in a SIN(0 1 1meg)\nV2 a 0 SIN(0 0.25 1.1meg)",
            current,
            "abstol=1f",
            ["--tones", "1meg,1.1meg"],
        ),
        (
            "V1 in 0 SIN(0 1m 1meg)",
            voltage,
            "vntol=1n",
            ["--fund", "1meg"],
        ),
    ] {
        let solve = |options: &str, threads: &str| {
            let deck = format!("* Weak quadratic term\n{source}\n{load}\n.options {options}\n.end");
            let mut args = vec![
                "hb",
                "--harmonics",
                "1",
                "--probe",
                "v(out)",
                "--threads",
                threads,
            ];
            args.extend(grid);
            run(&deck, &args)
        };
        for options in [tight, "reltol=1e-6 abstol=1u vntol=1m"] {
            let out = solve(options, "1");
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(!out.status.success() && err.contains("truncation"), "{err}");
        }
        let one = solve("abstol=1p vntol=1u", "1");
        let four = solve("abstol=1p vntol=1u", "4");
        assert_eq!(success(&one), success(&four));
    }
}

#[test]
fn issue_381_narrow_window_still_fails_at_both_phases() {
    for phase in [0, 30] {
        let deck = format!(
            "* Two narrow current pulses per cycle
Vin in 0 SIN(0 1 1meg 0 0 {phase})
R1 in 0 10k
B1 in 0 I=abs(v(in)-0.5)<0.5m?10m:0
.options reltol=1e-6 abstol=1e-5 vntol=1e-3
.end"
        );
        let out = run(
            &deck,
            &[
                "hb",
                "--fund",
                "1meg",
                "--harmonics",
                "31",
                "--probe",
                "i(vin)",
            ],
        );
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success() && out.stdout.is_empty(), "{err}");
        assert!(err.contains("harmonic truncation at K=31"), "{err}");
    }
}

#[test]
fn injection_locked_tank_crosses_the_small_signal_fold() {
    // Peak voltages from integrating the shooting orbit against the
    // fundamental after 50 us of settling. Allow 0.1 mV for quadrature.
    for (current, peak) in [
        ("0.5m", 1.34599),
        ("1m", 1.48952),
        ("2m", 1.70137),
        ("5m", 2.11668),
        ("10m", 2.55868),
    ] {
        let deck = format!(
            "locked LC tank
R1 t 0 1k
L1 t 0 1u
C1 t 0 1n
B1 t 0 I=-2m*v(t)+1m*v(t)*v(t)*v(t)
I1 0 t SIN(0 {current} 5.04meg)
.end"
        );
        let out = run(
            &deck,
            &[
                "hb",
                "--fund",
                "5.04meg",
                "--harmonics",
                "9",
                "--probe",
                "v(t)",
                "--report",
                "summary",
            ],
        );
        let csv = success(&out);
        let amplitude: f64 = csv
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(3)
            .unwrap()
            .parse()
            .unwrap();
        assert!((amplitude - peak).abs() < 1e-4, "{current}: {csv}");
    }
}
