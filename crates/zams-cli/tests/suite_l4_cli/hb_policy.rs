//! HB and RF analyses share one truncation policy and one roundoff model.
use super::test_dir;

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

    // At 1 kohm the defect needs RELTOL=1e-3. The accepted error then hides
    // the slow bias mode, which the spectrum reports as a warning only.
    let strong = with_card(
        &deck.replace("Re e 0 2k", "Re e 0 1k"),
        ".options reltol=1e-3",
    );
    let out = run(&strong, &command(&["hb"], &[]));
    assert!(out.status.success(), "{out:?}");
    let err = String::from_utf8(out.stderr).unwrap();
    assert!(err.contains("stability unverified"), "{err}");
    let err = refusal(
        &deck.replace("Re e 0 2k", "Re e 0 1k"),
        &command(&["hb"], &[]),
        3,
    );
    assert!(err.contains("RELTOL"), "{err}");
}
