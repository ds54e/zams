//! Exercise production sim and the independently replayable certificate on disk.
#[allow(dead_code)]
#[path = "support/cold_cli.rs"]
mod cold_cli;
#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;

use cold_cli::Bench;
use json::Json;
use std::fs::{self, File};
use zams_cli::{
    pdk_install::{hex, sha256_bytes},
    xwf2::Reader,
};
use zams_solve::determinism_cert::IsaTier;

const SWITCH: &str = "Vdd dd 0 1.2
Vgate in 0 PWL(0 0 100p 0 200p 1.2 600p 1.2 700p 0)
M1 out in 0 0 nsw W=4u L=180n
.model nsw nmos level=1 vto=0.35 kp=150u lambda=0.02
Rpull dd out 2k
Cout out 0 20f
Dload 0 out clamp
.model clamp D(is=1e-14 n=1.1)
.tran 10p 1n
.meas tran fall when v(out)=0.6 fall=1";

fn report(b: &Bench, args: &[&str], exit: i32) -> Json {
    let output = b.command(args).arg("--json").output().unwrap();
    assert_eq!(output.status.code(), Some(exit), "{args:?}: {output:?}");
    let doc = json::parse(std::str::from_utf8(&output.stdout).unwrap());
    assert_eq!(doc["schema"].string(), "zams.result/2");
    assert_eq!(doc["exit_code"].number(), f64::from(exit));
    let status = match exit {
        0 => "PASS",
        1 => "FAIL",
        _ => "ERROR",
    };
    assert_eq!(doc["status"].string(), status);
    if exit == 1 {
        assert!(doc["diagnostics"].array()[0]["message"]
            .string()
            .contains("mismatch"));
    }
    doc
}

#[test]
fn nonlinear_transient_certifies_real_print_samples_and_replays() {
    let b = Bench::new();
    b.deck(SWITCH);
    for preset in ["cx", "ax", "mx"] {
        let doc = report(
            &b,
            &[
                "cert",
                "case.sp",
                "--probe",
                "out",
                "--preset",
                preset,
                "--workers",
                "1,4",
                "--out",
                "proof.json",
            ],
            0,
        );
        let s = &doc["summary"];
        assert_eq!(s["preset"].string(), preset);
        assert_eq!(s["probe"].string(), "v(out)");
        assert_eq!(s["isa_tier"].string(), format!("{:?}", IsaTier::compiled()));
        assert_eq!(s["max_ulp_diff"].number(), 0.);
        assert_eq!(s["thread_set"].at(0), 1.);
        assert_eq!(s["thread_set"].at(1), 4.);
        assert_eq!(s["samples"].number(), 101.);
        assert!((1e-10..3e-10).contains(&s["timing_s"].number()));
        let checks = doc["checks"].array();
        assert_eq!(checks.len(), 2);
        for (i, class) in ["D0StrictZeroUlp", "D1SameBinaryCrossThread"]
            .iter()
            .enumerate()
        {
            assert_eq!(checks[i]["name"].string(), *class);
            assert_eq!(checks[i]["status"].string(), "PASS");
            assert_eq!(checks[i]["value"].number(), 0.);
        }

        // Recompute the certificate digests from a separate 4-worker sim.
        b.ok(&[
            "sim",
            "case.sp",
            "--preset",
            preset,
            "--threads",
            "4",
            "--probe",
            "v(out)",
            "--wave-out",
            "sim.zwf",
        ]);
        let mut wave = Reader::open(File::open(b.0.join("sim.zwf")).unwrap()).unwrap();
        let saved = json::parse(&b.text("proof.json"));
        assert_eq!(saved["status"].string(), "PASS");
        for (column, field, digest) in [
            (0, "time_bits", "grid_digest"),
            (1, "waveform_bits", "waveform_digest"),
        ] {
            let samples = wave.samples(column, 0..wave.rows()).unwrap();
            let bytes: Vec<_> = samples.iter().flat_map(|x| x.to_be_bytes()).collect();
            assert_eq!(saved[field].string(), hex(&bytes));
            assert_eq!(s[digest].string(), hex(&sha256_bytes(&bytes)));
        }
        let timing = s["timing_s"].number().to_be_bytes();
        assert_eq!(saved["timing_bits"].string(), hex(&timing));
        assert_eq!(s["timing_digest"].string(), hex(&sha256_bytes(&timing)));
        let replay = report(&b, &["cert", "case.sp", "--verify", "proof.json"], 0);
        assert_eq!(
            replay["summary"]["waveform_digest"].string(),
            s["waveform_digest"].string()
        );
        assert_eq!(replay["summary"]["max_ulp_diff"].number(), 0.);
        assert_eq!(replay["checks"].array()[2]["name"].string(), "verify");
    }
}

#[test]
fn check_alias_uses_custom_thread_set_and_prints_human_result() {
    let b = Bench::new();
    b.deck(SWITCH);
    let text = b.ok(&[
        "check",
        "--cert",
        "--netlist",
        "case.sp",
        "--probe",
        "v(out)",
        "--thread-set",
        "1,2,4",
        "--out",
        "proof.cert",
    ]);
    for expected in [
        "PASS",
        "D0StrictZeroUlp",
        "D1SameBinaryCrossThread",
        "max_ulp_diff=0",
        "workers=1,2,4",
        "isa_tier=",
        "preset=cx",
        "waveform_digest=",
        "timing_digest=",
    ] {
        assert!(text.contains(expected), "{text}");
    }
    let doc = report(
        &b,
        &["check", "--cert", "case.sp", "--verify", "proof.cert"],
        0,
    );
    assert_eq!(doc["summary"]["thread_set"].at(1), 2.);
    assert_eq!(doc["summary"]["thread_set"].array().len(), 3);
    assert_eq!(doc["provenance"]["threads"].number(), 4.);
    assert!(b
        .ok(&["cert", "case.sp", "--verify", "proof.cert"])
        .contains("verify=PASS"));
    // Every voltage still matches, but the original settings are binding.
    let changed = b.text("proof.cert").replace("[1,2,4]", "[1,2,5]");
    fs::write(b.0.join("proof.cert"), changed).unwrap();
    let mismatch = report(&b, &["cert", "case.sp", "--verify", "proof.cert"], 1);
    assert_eq!(mismatch["summary"]["max_ulp_diff"].number(), 0.);
    assert_eq!(mismatch["checks"].array()[2]["status"].string(), "FAIL");
}

#[test]
fn perturbation_or_single_bit_tampering_fails_closed() {
    let b = Bench::new();
    b.deck(SWITCH);
    let cert = &["cert", "case.sp", "--probe", "out", "--out", "proof.json"];
    let verify = &["cert", "case.sp", "--verify", "proof.json"];
    let original = report(&b, cert, 0);
    let proof = b.text("proof.json");
    b.deck(&SWITCH.replace("2k", "2.002k"));
    let changed = report(&b, verify, 1);
    assert_ne!(
        changed["summary"]["waveform_digest"].string(),
        original["summary"]["waveform_digest"].string()
    );
    assert!(changed["summary"]["max_ulp_diff"].number() > 0.);
    assert_eq!(b.text("proof.json"), proof);

    b.deck(SWITCH);
    for field in [
        "waveform_bits",
        "time_bits",
        "timing_bits",
        "waveform_digest",
        "timing_digest",
    ] {
        let mut changed = proof.clone();
        let key = format!(r#""{field}":""#);
        let start = proof.find(&key).unwrap() + key.len();
        let word = u64::from_str_radix(&proof[start..start + 16], 16).unwrap();
        changed.replace_range(start..start + 16, &format!("{:016x}", word ^ 1));
        fs::write(b.0.join("proof.json"), changed).unwrap();
        let failed = report(&b, verify, 1);
        if field.ends_with("_bits") {
            assert_eq!(failed["summary"]["max_ulp_diff"].number(), 1.);
        }
    }
}

#[test]
fn signed_zero_in_a_saved_voltage_is_one_ulp_away() {
    let b = Bench::new();
    b.deck("V1 out 0 0\nR1 out 0 1k\n.tran 1n 4n");
    b.ok(&["cert", "case.sp", "--probe", "out", "--out", "proof"]);
    let mut proof = b.text("proof");
    let field = r#""waveform_bits":""#;
    let offset = proof.find(field).unwrap() + field.len();
    let sign = match &proof[offset..offset + 16] {
        "0000000000000000" => "8",
        "8000000000000000" => "0",
        bits => panic!("expected zero, got {bits}"),
    };
    proof.replace_range(offset..offset + 1, sign);
    fs::write(b.0.join("proof"), proof).unwrap();
    let failed = report(&b, &["cert", "case.sp", "--verify", "proof"], 1);
    assert_eq!(failed["summary"]["max_ulp_diff"].number(), 1.);
    assert_eq!(failed["checks"].array()[2]["status"].string(), "FAIL");
}

#[test]
fn invalid_options_deck_and_certificate_do_not_publish() {
    let b = Bench::new();
    b.deck(SWITCH);
    for set in ["1", "2,4", "1,1", "1,4,4", "1,0", "1,257", "1,", "1,x"] {
        report(
            &b,
            &[
                "cert",
                "case.sp",
                "--probe",
                "out",
                "--workers",
                set,
                "--out",
                "bad.json",
            ],
            2,
        );
    }
    report(&b, &["cert", "case.sp"], 2);
    report(
        &b,
        &["cert", "case.sp", "--probe", "missing", "--out", "bad.json"],
        3,
    );
    report(
        &b,
        &["cert", "case.sp", "--probe", "out", "--out", "case.sp"],
        6,
    );
    assert!(b.text("case.sp").contains(SWITCH));
    for corrupt in [
        "{",
        "{}",
        r#"{"status":"PASS","status":"PASS"}"#,
        "{}trailing",
    ] {
        fs::write(b.0.join("proof.json"), corrupt).unwrap();
        report(&b, &["cert", "case.sp", "--verify", "proof.json"], 3);
    }
    b.deck("V1 out 0 1\nR1 out 0 1k\n.op");
    report(
        &b,
        &["cert", "case.sp", "--probe", "out", "--out", "bad.json"],
        3,
    );
    assert!(!b.0.join("bad.json").exists());
}
