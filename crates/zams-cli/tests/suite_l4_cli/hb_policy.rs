//! HB and RF analyses share one truncation policy and one roundoff model.
use super::{osdi_dir, test_dir};

use std::{
    fs,
    process::{Command, Output},
};

// Run on 1, 4 and 8 threads and demand identical bytes on both streams.
fn run(deck: &str, args: &[&str]) -> Output {
    let dir = test_dir::create("zams-hb-policy");
    fs::write(dir.join("test.sp"), deck).unwrap();
    let solve = |threads| {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(args)
            .args(["--netlist", "test.sp", "--threads", threads])
            .output()
            .unwrap()
    };
    let serial = solve("1");
    for threads in ["4", "8"] {
        assert_eq!(serial, solve(threads), "{args:?} threads={threads}");
    }
    fs::remove_dir_all(dir).unwrap();
    serial
}

fn success(deck: &str, args: &[&str]) -> String {
    let out = run(deck, args);
    assert!(
        out.status.success(),
        "{args:?} {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn refusal(deck: &str, args: &[&str], code: i32) -> String {
    let out = run(deck, args);
    assert_eq!(out.status.code(), Some(code), "{args:?} {out:?}");
    String::from_utf8(out.stderr).unwrap()
}

// Numeric cells of the data rows, and NaN for labels.
fn rows(csv: &str) -> Vec<Vec<f64>> {
    csv.lines()
        .skip(1)
        .map(|line| {
            line.rsplit('"')
                .next()
                .unwrap()
                .split(',')
                .map(|v| v.parse().unwrap_or(f64::NAN))
                .collect()
        })
        .collect()
}

const COMPARATOR: &str = "Current-driven comparator
I1 0 input SIN(1 1e-18 1meg)
Rin input 0 1
B1 0 out I=if(v(input)>1,1,0)
Rout out 0 1
.end";

const DRIVER: &str = "BJT common-emitter driver stage
.model q NPN(IS=1e-16 BF=100 VAF=50 IKF=20m ISE=1e-14 NE=1.6 BR=4 RB=10 RE=1 RC=5 CJE=200f VJE=.8 MJE=.35 CJC=80f VJC=.6 MJC=.4 XCJC=.5 TF=8p XTF=2 VTF=2 ITF=20m TR=1n CJS=60f VJS=.6 MJS=.4)
Vcc vcc 0 3
Vbb bb 0 0.82
Lb bb b 20n
P1 in 0 port=1 z0=50
Cin in b 20p
Q1 c b 0 0 q
Lc vcc c 20n
Cout c out 20p
P2 out 0 port=2 z0=50
.end";

fn with_card(deck: &str, card: &str) -> String {
    deck.replace(".end", &format!("{card}\n.end"))
}

// Issue 2276. The private reltol=1e-9 of an RF sweep belongs to Newton alone.
#[test]
fn rf_power_readouts_do_not_tighten_the_truncation_limit() {
    let p1db = |deck: &str, harmonics: &str| {
        run(
            deck,
            &[
                "rf",
                "--engine",
                "hb",
                "--f1",
                "1g",
                "--rs",
                "50",
                "--rl",
                "50",
                "--p1db",
                "--harmonics",
                harmonics,
            ],
        )
    };
    for deck in [DRIVER.to_owned(), with_card(DRIVER, ".options reltol=1e-3")] {
        let out = p1db(&deck, "31");
        assert!(out.status.success(), "{out:?}");
        let row = &rows(std::str::from_utf8(&out.stdout).unwrap())[0];
        // Shooting: -16.338 dBm in and 2.927 dBm out.
        assert!((row[2] + 16.338).abs() < 2e-3, "{row:?}");
        assert!((row[3] - 2.927).abs() < 2e-3, "{row:?}");
    }
    // Nine harmonics miss even the loosest limit. Say where and what helps.
    let out = p1db(DRIVER, "9");
    assert_eq!(out.status.code(), Some(4));
    let err = String::from_utf8(out.stderr).unwrap();
    assert!(
        err.contains("K=9") && err.contains("increase the harmonic order"),
        "{err}"
    );

    let load_pull = |deck: &str, pin: &str, harmonics: &str| {
        let csv = success(
            deck,
            &[
                "rf",
                "--engine",
                "hb",
                "--f1",
                "1g",
                "--load-pull",
                "--pin-dbm",
                pin,
                "--harmonics",
                harmonics,
            ],
        );
        rows(&csv)
    };
    let deck = with_card(DRIVER, "Rdc out 0 1meg");
    let (coarse, fine) = (load_pull(&deck, "-20", "9"), load_pull(&deck, "-20", "31"));
    assert_eq!(coarse.len(), fine.len());
    for (a, b) in coarse.iter().flatten().zip(fine.iter().flatten()) {
        assert!(a.is_nan() && b.is_nan() || (a - b).abs() <= 1e-5 * (1. + b.abs()));
    }
    load_pull(&deck, "-15", "31");
    // An explicit tight request still gets the strict check.
    let tight = with_card(&deck, ".options reltol=1e-9");
    let err = refusal(
        &tight,
        &[
            "rf",
            "--engine",
            "hb",
            "--f1",
            "1g",
            "--load-pull",
            "--pin-dbm",
            "-20",
            "--harmonics",
            "9",
        ],
        4,
    );
    assert!(
        err.contains("truncation") && err.contains("RELTOL"),
        "{err}"
    );
}

// Issue 2296. Both resolution checks of the HB tangent have a fallback.
#[test]
fn hot_s_uses_finite_differences_when_the_tangent_tail_is_unresolved() {
    let deck = with_card(DRIVER, "Rdc out 0 1meg\n.options reltol=1e-3");
    let hot = |pin: &str, harmonics: &str| {
        let csv = success(
            &deck,
            &[
                "rf",
                "--engine",
                "hb",
                "--f1",
                "1g",
                "--hot-s",
                "--pin-dbm",
                pin,
                "--harmonics",
                harmonics,
            ],
        );
        rows(&csv)[0].clone()
    };
    for (pin, order) in [("-20", "31"), ("-19", "31"), ("-17", "31"), ("-18", "13")] {
        hot(pin, order);
    }
    // Shooting with the pump amplitude changed by two percent gives
    // S21 - T21 along the pump, because the 1 GHz source is a sine.
    let row = hot("-18", "31");
    let (re, im) = (row[6] - row[14], row[7] - row[15]);
    assert!((re + 8.4242).abs() < 2e-3, "{re}");
    assert!((im - 0.7639).abs() < 2e-3, "{im}");
}

const HOT_S: &[&str] = &[
    "rf",
    "--engine",
    "hb",
    "--f1",
    "1meg",
    "--hot-s",
    "--pin-dbm",
    "0",
    "--harmonics",
];

#[test]
fn hot_s_rejects_a_switch_between_unshifted_grid_points() {
    // At 1 V peak the switch is visible on the tangent's shifted dense
    // mesh but absent from both unshifted difference grids.
    let deck = "Narrow switching interval
P1 in 0 port=1 z0=125
P2 out 0 port=2 z0=125
B1 0 out I=0.008*v(in)+0.072*if(abs(v(in)-0.999999855)<1.35e-7,1,0)*(v(in)-v(out))
.end";
    // Sample 4 of the shifted 65-point grid also trips the Jacobian
    // comparison. The switch must take precedence over that retryable error.
    let shifted = deck.replace(
        "abs(v(in)-0.999999855)<1.35e-7",
        "abs(v(in)-0.616537855)<8e-5",
    );
    for deck in [deck, &shifted] {
        let err = refusal(deck, &[HOT_S, &["1"]].concat(), 4);
        assert!(
            err.contains("unresolved HB tangent at a switching transition"),
            "{err}"
        );
    }
}

#[test]
fn hot_s_resolves_a_balanced_internal_stage() {
    let deck = "Resistively loaded feedforward stage
P1 in 0 port=1 z0=125
P2 out 0 port=2 z0=125
B1 0 mid I=0.008*v(in)+8e-12*v(in)*v(in)
Rmid mid 0 125
Gout 0 out mid 0 0.008
.end";
    let csv = success(deck, &[HOT_S, &["1"]].concat());
    // The quadratic term mixes the probe only to DC and the second harmonic.
    assert!((rows(&csv)[0][6] - 2.).abs() < 1e-8, "{csv}");
}

#[test]
fn hot_s_rejects_a_step_converged_but_harmonically_truncated_derivative() {
    // The pump has v(in) == v(out). The linearized output conductance
    // mixes a perturbation with the pump even though the pump is pure.
    let deck = "Matched behavioral two-port
P1 in 0 port=1 z0=125
P2 out 0 port=2 z0=125
B1 0 out I=0.008*v(in)+0.0008*v(in)*(v(in)-v(out))
.end";
    let err = refusal(deck, &[HOT_S, &["1"]].concat(), 4);
    assert!(err.contains("harmonic order"), "{err}");
    let csv = success(deck, &[HOT_S, &["9"]].concat());
    let row = &rows(&csv)[0];
    assert!((row[8] + row[16] - 1.00502515735).abs() < 1e-8, "{csv}");

    // At 1 V peak the conductance modulation is sin(5 theta). Neither
    // K=1 nor K=3 includes the fourth and sixth sidebands, giving a false
    // S22 of 1 instead of 2/sqrt(1 - 0.08^2) - 1.
    let fifth = deck.replace(
        "0.0008*v(in)",
        "0.00064*v(in)*(16*pow(v(in),4)-20*v(in)*v(in)+5)",
    );
    // Gnull carries zero current even under perturbation. Its two large
    // Jacobian entries must cancel before scaling the omitted sidebands.
    let copy = with_card(&fifth, "Ecopy copy 0 out 0 1\nGnull out 0 out copy 2");
    // The same cancellation can span the behavioral and linear stamps.
    let split = with_card(
        &fifth.replace("I=", "I=4*v(out)+"),
        "Ecopy copy 0 out 0 1\nGnull out 0 copy 0 4",
    );
    // The mirrored capacitor current cancels across flow and charge.
    let mirror = with_card(
        &fifth,
        "Cnull out sense 1u\nVsense sense 0 0\nFnull 0 out Vsense 1",
    );
    // The same transfer through a 1 nA internal stage must be resolved
    // against its own load current, even with 8 mA at the ports.
    let internal = "High-impedance feedforward stage
P1 in 0 port=1 z0=125
P2 out 0 port=2 z0=125
Rmid mid 0 1g
B1 0 mid I=1e-9*v(in)+8e-11*v(in)*(16*pow(v(in),4)-20*v(in)*v(in)+5)*(v(in)-v(out))
Gout 0 out mid 0 0.008
.end";
    for deck in [&fifth, &copy, &split, &mirror, internal] {
        let err = refusal(deck, &[HOT_S, &["1"]].concat(), 4);
        assert!(
            err.contains("harmonic order") && err.contains("harmonic 4"),
            "{err}"
        );
        let csv = success(deck, &[HOT_S, &["31"]].concat());
        assert!((rows(&csv)[0][8] - 1.006430885).abs() < 1e-8, "{csv}");
    }
}

#[test]
fn a_sub_ulp_current_drive_cannot_hide_a_comparator_transition() {
    let err = refusal(
        COMPARATOR,
        &[
            "hb",
            "--fund",
            "1meg",
            "--harmonics",
            "3",
            "--probe",
            "v(out)",
        ],
        4,
    );
    assert!(err.contains("retained AC rounds"), "{err}");
}

#[test]
fn a_sub_ulp_mixer_output_cannot_hide_a_comparator_transition() {
    let deck = "Comparator driven at twice the pump frequency
Vpump p 0 SIN(0 1 1meg)
Ibias 0 input DC 1
Rin input 0 1
Bmix 0 input I=5e-19*(2*v(p)*v(p)-1)
Bcmp 0 out I=if(v(input)>1,1,0)
Rout out 0 1
.end";
    let err = refusal(
        deck,
        &[
            "hb",
            "--fund",
            "1meg",
            "--harmonics",
            "3",
            "--probe",
            "v(out)",
        ],
        4,
    );
    assert!(err.contains("retained AC rounds"), "{err}");
}

#[test]
fn envelope_checks_sub_ulp_comparator_input_after_zero_gain_startup() {
    let args = [
        "hb",
        "--envelope",
        "--fund",
        "1meg",
        "--harmonics",
        "3",
        "--probe",
        "v(out)",
        "--dtau",
        "2u",
        "--pwl",
        "0,0;2u,1;4u,1",
    ];
    for mode in [&["--points", "3"][..], &["--adaptive", "--stop", "4u"]] {
        let err = refusal(COMPARATOR, &[&args[..], mode].concat(), 3);
        assert!(err.contains("retained AC rounds"), "{err}");
    }
}

// Issue 2297. Later sweep points cannot revoke an intercept that is resolved.
#[test]
fn qphb_summary_keeps_intercepts_resolved_before_a_failed_point() {
    let sweep = |extra: &[&'static str]| {
        [
            &[
                "rf", "--engine", "qphb", "--f1", "1g", "--ip3", "1.01g", "--rs", "50", "--rl",
                "50",
            ],
            extra,
        ]
        .concat()
    };
    let full = success(DRIVER, &sweep(&["--report", "summary"]));
    let short = success(
        DRIVER,
        &sweep(&["--report", "summary", "--stop-dbm", "-44"]),
    );
    assert_eq!(full, short);
    let rows = rows(&full);
    assert_eq!(rows.len(), 2);
    for (row, iip3) in rows.iter().zip([-11.1133, -11.1983]) {
        assert!((row[5] - iip3).abs() < 1e-3, "{row:?}");
    }
    // A full report still needs every point, and names the one that failed.
    let err = refusal(DRIVER, &sweep(&["--report", "full"]), 4);
    assert!(err.contains("dBm") && err.contains("truncation"), "{err}");
}

// Issue 2265 for the W element, including its small-signal analyses.
#[test]
fn two_tone_hb_solves_a_matched_w_line_with_pac_and_pnoise() {
    let deck = "50 ohm W line with matched load
V1 in m dc 0.6 ac 1 SIN(0.6 0.2 1meg)
V2 m 0 SIN(0 0.2 1.1meg)
R1 in a 50
W1 a 0 out 0 N=1 L=1 RLGCMODEL=ww
R2 out 0 50
.model ww W MODELTYPE=RLGC N=1 Lo=250n Co=100p Ro=1
.end";
    let args = [
        "hb",
        "--tones",
        "1meg,1.1meg",
        "--harmonics",
        "3",
        "--probe",
        "v(out)",
    ];
    let csv = success(deck, &args);
    for key in ["1,0,1000000,", "0,1,1100000,"] {
        let line = csv.lines().find_map(|l| l.split(key).nth(1)).unwrap();
        let magnitude: f64 = line.split(',').nth(2).unwrap().parse().unwrap();
        assert!((magnitude - 0.2 * 50. / 101.).abs() < 1e-5, "{csv}");
    }
    success(deck, &[&args[..], &["--pac", "10k"]].concat());
    success(deck, &[&args[..], &["--pnoise", "10k"]].concat());
}

// Issue 2266 through the RF front end.
#[test]
fn rf_envelope_accepts_a_buffered_dc_divider() {
    let deck = "diode stage biased by a buffered divider
Vb vdd 0 3
R1 vdd a 10k
R2 a 0 10k
E1 bb 0 a 0 0.3
R3 bb out 1k
V1 in 0 SIN(0.1 10m 1meg)
Rin in out 1k
C1 out 0 1n
D1 out 0 dd
.model dd d is=1e-12
.end";
    let flags = [
        "--probe",
        "v(out)",
        "--fund",
        "1meg",
        "--harmonics",
        "9",
        "--dtau",
        "2u",
        "--points",
        "3",
    ];
    let constant = ["--pwl", "0,1;4u,1"];
    let csv = success(
        deck,
        &[&["rf", "--engine", "envlp"], &flags[..], &constant].concat(),
    );
    let amplitude: Vec<_> = csv
        .lines()
        .filter(|l| l.contains(",1,1000000,"))
        .map(|l| l.split(',').nth(8).unwrap().parse::<f64>().unwrap())
        .collect();
    assert_eq!(amplitude.len(), 3);
    assert!(amplitude.iter().all(|a| (a - 1.51646e-3).abs() < 1e-7));
    success(
        deck,
        &[&["hb", "--envelope"], &flags[..], &["--am", "0.5,62500"]].concat(),
    );
}

// Issue 2252 in every command that starts from the free-running orbit.
#[test]
fn autonomous_readouts_follow_the_deck_reltol() {
    let deck = "45 MHz BJT Colpitts oscillator
Vcc vcc 0 5
Rb1 vcc b 20k
Rb2 b 0 10k
Cb b 0 10n
L1 vcc c 1u
Rp vcc c 2k
C1 c e 15p
C2 e 0 60p
Re e 0 2k
Q1 c b e qn
.model qn npn(is=1e-15 bf=100 vaf=80 cje=1p cjc=0.5p tf=50p rb=50)
Ikick 0 c PWL(0 0 1n 2m 5n 2m 6n 0)
.tran 0.1n 2u
.end";
    let orbit = [
        "--autonomous",
        "--fund-band",
        "30meg,70meg",
        "--harmonics",
        "31",
        "--probe",
        "v(c)",
    ];
    let command = |head: &[&'static str], tail: &[&'static str]| [head, &orbit, tail].concat();
    let csv = success(deck, &command(&["hb"], &["--sens", "vcc"]));
    let field = |csv: &str, i: usize| -> f64 {
        csv.lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(i)
            .unwrap()
            .parse()
            .unwrap()
    };
    assert!((field(&csv, 0) / 45.464113e6 - 1.).abs() < 1e-4, "{csv}");
    let csv = success(deck, &command(&["hb"], &["--pnoise", "100k"]));
    assert!((field(&csv, 1) + 127.59).abs() < 0.05, "{csv}");
    success(deck, &command(&["pss"], &["--engine", "hb"]));

    // The 1 kohm orbit passes the loose grid check, but its omitted
    // probe harmonics exceed the bound on the refined basis.
    let strong = with_card(
        &deck.replace("Re e 0 2k", "Re e 0 1k"),
        ".options reltol=1e-3",
    );
    let err = refusal(&strong, &command(&["hb"], &[]), 3);
    assert!(err.contains("probe voltage tail"), "{err}");

    // A spectator MOS and a fixed negative terminal leave the same AC probe.
    let idle = with_card(
        &strong,
        "Moff vcc 0 0 0 idle\n.model idle nmos(level=1 vto=1)",
    );
    let mut differential = command(&["hb"], &[]);
    *differential.last_mut().unwrap() = "v(c, vcc)";
    let err = refusal(&idle, &differential, 3);
    assert!(err.contains("probe voltage tail"), "{err}");

    // With 1.4 kohm the spectrum resolves, but the PPV does not.
    let marginal = strong.replace("Re e 0 1k", "Re e 0 1400");
    let out = run(&marginal, &command(&["hb"], &[]));
    assert!(out.status.success(), "{out:?}");
    let err = String::from_utf8(out.stderr).unwrap();
    assert!(err.contains("stability unverified"), "{err}");
    let err = refusal(&marginal, &command(&["hb"], &["--pnoise", "100k"]), 3);
    assert!(err.contains("PPV normalization"), "{err}");
    let err = refusal(
        &deck.replace("Re e 0 2k", "Re e 0 1k"),
        &command(&["hb"], &[]),
        3,
    );
    assert!(err.contains("RELTOL"), "{err}");
}

// Issue 2295. The response to a small drive is linear, whatever the width.
#[test]
fn psp103_nqs_hb_resolves_microvolt_drives() {
    let root = osdi_dir::osdi_dir();
    let root = std::env::current_dir().unwrap().join(root);
    let model = root.join("pdk_models/ihp-sg13g2-models/models/cornerMOSlv.lib");
    let libraries = ["psp103.osdi", "psp103_nqs.osdi"].map(|f| root.join("osdi").join(f));
    if !model.is_file() || !libraries.iter().all(|f| f.is_file()) {
        eprintln!("SG13G2 test skipped, missing PSP103 or its models");
        return;
    }
    let osdi = libraries.map(|f| f.display().to_string()).join(",");
    let stage = |source: &str, width: &str| {
        format!(
            "SG13G2 RF NMOS, common source
.lib \"{}\" mos_tt
Vdd vdd 0 1.2
Rd vdd out 1k
Cl out 0 20f
{source}
Rg in g 200
X1 out g 0 0 sg13_lv_nmos w={width} l=0.13u ng=10 rfmode=1
.end",
            model.display()
        )
    };
    let gain = |drive: f64, width: &str, harmonics: &str| {
        let csv = success(
            &stage(&format!("Vg in 0 dc 0.55 sin(0.55 {drive:e} 1g)"), width),
            &[
                "hb",
                "--fund",
                "1g",
                "--harmonics",
                harmonics,
                "--probe",
                "v(out)",
                "--osdi",
                &osdi,
            ],
        );
        rows(&csv)[1][4] / drive
    };
    for (width, harmonics, expected) in [
        ("5u", "5", None),
        ("10u", "3", None),
        // Small-signal gain from .ac on the same deck.
        ("20u", "7", Some(2.755376)),
        ("40u", "5", None),
    ] {
        let reference = expected.unwrap_or_else(|| gain(1e-4, width, harmonics));
        for drive in [1e-6, 1e-5, 1e-4] {
            let a = gain(drive, width, harmonics);
            assert!((a / reference - 1.).abs() < 1e-5, "{width} {drive}: {a}");
        }
    }
    success(
        &stage("Vg in y sin(0.55 10u 1g)\nVy y 0 sin(0 10u 1.1g)", "20u"),
        &[
            "hb",
            "--tones",
            "1g,1.1g",
            "--harmonics",
            "3",
            "--probe",
            "v(out)",
            "--osdi",
            &osdi,
        ],
    );
}

#[test]
fn qphb_compression_and_ip3_use_separate_spectral_limits() {
    let deck = "Quintic compression
P1 in 0 port=1 z0=125
P2 out 0 port=2 z0=125
B1 0 out I=0.008*v(in)*(1-v(in)*v(in)+0.001*pow(v(in),4))
.end";
    let sweep = [
        "rf",
        "--engine",
        "qphb",
        "--f1",
        "1meg",
        "--rs",
        "125",
        "--rl",
        "125",
        "--start-dbm",
        "-16",
        "--step-db",
        "2",
    ];
    let compression = [
        &sweep[..],
        &[
            "--p1db",
            "--fund2",
            "1.01meg",
            "--harmonics",
            "3",
            "--stop-dbm",
            "-8",
        ],
    ]
    .concat();
    // The fifth order products exceed 1e-6 only with both tones on.
    let csv = success(deck, &compression);
    let output = rows(&csv);
    let last = output.last().unwrap();
    assert!((last[4] + 8.386).abs() < 0.002, "{csv}");
    assert!((last[6] + 13.157).abs() < 0.002, "{csv}");
    let err = refusal(&with_card(deck, ".options reltol=1e-9"), &compression, 4);
    assert!(
        err.contains("QP HB truncation") && err.contains("exceeds 1e-6"),
        "{err}"
    );

    // An explicit loose Newton tolerance cannot certify an unresolved IP3.
    let seventh = deck.replace("0.001*pow(v(in),4)", "pow(v(in),6)");
    let ip3 = [
        &sweep[..],
        &["--ip3", "1.01meg", "--harmonics", "5", "--stop-dbm", "-14"],
    ]
    .concat();
    let err = refusal(&with_card(&seventh, ".options reltol=1e-3"), &ip3, 4);
    assert!(
        err.contains("QP HB truncation") && err.contains("exceeds 1e-6"),
        "{err}"
    );
}
