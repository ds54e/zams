//! Exercise production sim and the independently replayable certificate on disk.
#[allow(dead_code)]
#[path = "support/cold_cli.rs"]
mod cold_cli;
#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;

use cold_cli::Bench;
use json::Json;
use std::{
    fmt::Write,
    fs::{self, File},
};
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
    assert_eq!(doc["schema"].string(), "zams.result/3");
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

// Compare the saved single-worker reference against an independent sim,
// byte for byte so that a change in the sign of zero cannot pass.
fn check_four_worker_sim(b: &Bench, summary: &Json, saved: &Json) {
    let sim = json::parse(&b.ok(&[
        "sim",
        "case.sp",
        "--preset",
        summary["preset"].string(),
        "--threads",
        "4",
        "--probe",
        summary["probe"].string(),
        "--wave-out",
        "sim.zwf",
        "--phase-counters",
        "--json",
    ]));
    let trial = &summary["trials"].array()[2];
    assert_eq!(
        trial["threads"].number(),
        sim["provenance"]["threads"].number()
    );
    assert_eq!(
        trial["structural_nnz"].number(),
        sim["runs"].array()[0]["phase_counters"]["structural_nnz"].number()
    );
    let mut wave = Reader::open(File::open(b.0.join("sim.zwf")).unwrap()).unwrap();
    for (column, field, digest) in [
        (0, "time_bits", "grid_digest"),
        (1, "waveform_bits", "waveform_digest"),
    ] {
        let samples = wave.samples(column, 0..wave.rows()).unwrap();
        let bytes: Vec<_> = samples.iter().flat_map(|x| x.to_be_bytes()).collect();
        assert_eq!(saved[field].string(), hex(&bytes));
        assert_eq!(summary[digest].string(), hex(&sha256_bytes(&bytes)));
    }
}

#[test]
fn nonlinear_transient_certifies_real_print_samples_and_replays() {
    let b = Bench::new();
    b.deck(SWITCH);
    for preset in ["mx", "vx"] {
        let doc = report(
            &b,
            &["cert", "case.sp", "--probe", "out", "--preset", preset],
            2,
        );
        assert!(doc["diagnostics"].array()[0]["message"]
            .string()
            .contains("--preset requires cx or ax"));
    }
    for preset in ["cx", "ax"] {
        let doc = report(
            &b,
            &[
                "cert",
                "case.sp",
                "--probe",
                "out",
                "--preset",
                preset,
                "--thread-set",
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

        let saved = json::parse(&b.text("proof.json"));
        assert_eq!(saved["status"].string(), "PASS");
        check_four_worker_sim(&b, s, &saved);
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
fn d1_parallel_mos1_mesh_is_bit_exact_and_replays() {
    // 640 coupled CMOS inverters give each of four workers at least 256
    // MOS1 channels. Source/drain resistance also grows the sparse system.
    const WIDTH: usize = 8;
    let mut mesh = String::from(
        "Vdd dd 0 1.2\n\
         Vgate in 0 PWL(0 1.2 20p 1.2 120p 0)\n\
         .model n nmos level=1 vto=0.4 kp=120u lambda=0.02 rd=12 rs=8\n\
         .model p pmos level=1 vto=-0.4 kp=60u lambda=0.02 rd=12 rs=8\n",
    );
    for i in 0..WIDTH * 80 {
        writeln!(mesh, "Mn{i} x{i} in 0 0 n w=2u l=180n").unwrap();
        writeln!(mesh, "Mp{i} x{i} in dd dd p w=4u l=180n").unwrap();
        writeln!(mesh, "C{i} x{i} 0 {}f", 10 + i % 7).unwrap();
        if i % WIDTH != 0 {
            writeln!(mesh, "Rh{i} x{i} x{} 23", i - 1).unwrap();
        }
        if i >= WIDTH {
            writeln!(mesh, "Rv{i} x{i} x{} 37", i - WIDTH).unwrap();
        }
    }
    let b = Bench::new();
    b.deck(&(mesh + ".tran 10p 160p 0 20p uic"));
    let doc = report(
        &b,
        &[
            "cert",
            "case.sp",
            "--probe",
            "x0",
            "--thread-set",
            "1,4",
            "--out",
            "proof.json",
        ],
        0,
    );
    let saved = json::parse(&b.text("proof.json"));
    let summary = &doc["summary"];
    assert_eq!(summary["samples"].number(), 17.);
    assert!(saved["waveform_bits"]
        .string()
        .starts_with("0000000000000000"));
    assert!((100e-12..130e-12).contains(&summary["timing_s"].number()));
    check_four_worker_sim(&b, summary, &saved);

    let replay = report(&b, &["cert", "case.sp", "--verify", "proof.json"], 0);
    for result in [summary, &saved, &replay["summary"]] {
        let trials = result["trials"].array();
        assert_eq!(trials.len(), 3);
        for (trial, threads) in trials.iter().zip([1., 1., 4.]) {
            assert_eq!(trial["threads"].number(), threads);
            assert!(trial["structural_nnz"].number() >= 16_384.);
        }
        assert_eq!(result["max_ulp_diff"].number(), 0.);
    }
    let d1 = &doc["checks"].array()[1];
    assert_eq!(d1["name"].string(), "D1SameBinaryCrossThread");
    assert_eq!(d1["status"].string(), "PASS");
    assert_eq!(d1["value"].number(), 0.);
    let verify = &replay["checks"].array()[2];
    assert_eq!(verify["name"].string(), "verify");
    assert_eq!(verify["status"].string(), "PASS");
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
    // Both the requested set and the child reports are binding even if
    // every voltage still matches.
    let proof = b.text("proof.cert");
    for changed in [
        proof.replace("[1,2,4]", "[1,2,5]"),
        proof.replace(r#""threads":4"#, r#""threads":1"#),
    ] {
        fs::write(b.0.join("proof.cert"), changed).unwrap();
        let mismatch = report(&b, &["cert", "case.sp", "--verify", "proof.cert"], 1);
        assert_eq!(mismatch["summary"]["max_ulp_diff"].number(), 0.);
        assert_eq!(mismatch["checks"].array()[2]["status"].string(), "FAIL");
    }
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
                "--thread-set",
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

#[test]
fn live_ax_verification_uses_the_same_evidence_as_sim() {
    use zams_api::result_v3::{ResultV3, VerificationVerdict};
    let b = Bench::new();
    b.deck(SWITCH);
    let common = ["case.sp", "--probe", "v(out)", "--preset", "ax", "--json"];
    let sim = b.ok(&[&["sim"][..], &common, &["--threads", "4"]].concat());
    let reference = ResultV3::from_json(&sim).unwrap();
    // Independently encoded provenance must agree with the manifest.
    for bad in [
        sim.replacen(r#""threads":4"#, r#""threads":1"#, 1),
        sim.replacen(r#""exit_code":0"#, r#""exit_code":2"#, 1),
        sim.replacen(r#""command":"sim","#, "", 1),
        sim.replacen(
            r#""command":"sim""#,
            r#""command":"sim","command":"sim""#,
            1,
        ),
    ] {
        assert!(ResultV3::from_json(&bad).is_err());
    }
    assert_eq!(
        reference,
        ResultV3::from_json(&reference.to_json().unwrap()).unwrap()
    );
    assert_eq!(reference.git_sha.as_deref(), Some(env!("BUILD_GIT_SHA")));
    assert!(reference
        .git_sha
        .as_ref()
        .unwrap()
        .bytes()
        .any(|b| b != b'0'));
    let policy = reference.resolved_policy.as_ref().unwrap();
    assert_eq!(policy.preset, "ax");
    let digest = policy.solvpol2_sha256.as_deref().unwrap();
    assert_eq!(digest.len(), 64);
    assert!(digest.bytes().any(|b| b != b'0'));
    assert_eq!(reference.determinism.thread_count, Some(4));
    let hash = reference.determinism.trajectory_hash.as_deref().unwrap();
    assert_ne!(hash, format!("{:016x}", zams_solve::FNV_OFFSET));
    for cmd in [&["check", "--netlist"][..], &["cert"][..]] {
        let text = b.ok(&[cmd, &common, &["--thread-set", "1,4"]].concat());
        let manifest = ResultV3::from_json(&text).unwrap();
        assert_eq!(manifest.verdict, VerificationVerdict::Pass, "{text}");
        assert_eq!(manifest.git_sha, reference.git_sha);
        assert_eq!(manifest.resolved_policy, reference.resolved_policy);
        assert_eq!(manifest.determinism, reference.determinism);
        assert!(ResultV3::from_json(&text.replace(r#""threads":4"#, r#""threads":1"#)).is_err());
        assert!(
            ResultV3::from_json(&text.replace(r#""exit_code":0"#, r#""exit_code":2"#)).is_err()
        );
    }
    let cached = [
        "check",
        "--netlist",
        "case.sp",
        "--probe",
        "v(out)",
        "--preset",
        "ax",
        "--thread-set",
        "1,4",
        "--incremental",
        "--cache-dir",
        "cache",
        "--json",
    ];
    let first = ResultV3::from_json(&b.ok(&cached)).unwrap();
    assert_eq!(first.verdict, VerificationVerdict::Pass);
    assert_eq!(first.resolved_policy.as_ref().unwrap().preset, "ax");
    assert_eq!(first, ResultV3::from_json(&b.ok(&cached)).unwrap());
}

#[test]
fn startup_failures_emit_one_incomplete_usage_report() {
    use zams_api::result_v3::{ResultV3, VerificationVerdict};
    let b = Bench::new();
    for (command, needle) in [
        (
            b.command(&["sim", "--json", "--accuracy", "fast"]),
            "--accuracy",
        ),
        (
            {
                let mut cmd = b.command(&["sim", "--json", "case.sp"]);
                cmd.env("ZAMS_BOGUS", "1");
                cmd
            },
            "ZAMS_BOGUS",
        ),
    ] {
        let mut command = command;
        let output = command.output().unwrap();
        assert_eq!(output.status.code(), Some(2), "{output:?}");
        let text = std::str::from_utf8(&output.stdout).unwrap();
        assert_eq!(text.lines().count(), 1);
        let manifest = ResultV3::from_json(text).unwrap();
        assert_eq!(manifest.verdict, VerificationVerdict::Incomplete);
        assert!(manifest.resolved_policy.is_none());
        assert_eq!(manifest.determinism.thread_count, None);
        assert!(manifest.determinism.trajectory_hash.is_none());
        let doc = json::parse(text);
        assert_eq!(doc["status"].string(), "ERROR");
        assert_eq!(doc["exit_code"].number(), 2.);
        assert_eq!(doc["diagnostics"].array().len(), 1);
        assert!(doc["diagnostics"].array()[0]["message"]
            .string()
            .contains(needle));
    }
}

#[test]
fn cx_observing_a_capacitor_leaf_preserves_every_accepted_sample() {
    use zams_api::result_v3::ResultV3;
    let b = Bench::new();
    let solve = |save: &str, probe: &str| {
        b.deck(&format!("V1 in 0 PULSE(0 1 1n 0.1n 0.1n 2n 5n)\nR1 in out 1k\nC1 out 0 1p\nCstub out leaf 2p\n.tran 0.1n 5n\n{save}"));
        let text = b.ok(&[
            "sim",
            "case.sp",
            "--preset",
            "cx",
            "--probe",
            probe,
            "--wave-grid",
            "accepted",
            "--wave-out",
            "run.zwf",
            "--json",
        ]);
        let manifest = ResultV3::from_json(&text).unwrap();
        assert_eq!(
            manifest
                .resolved_policy
                .as_ref()
                .unwrap()
                .pruned_floating_stubs,
            0
        );
        assert!(manifest.determinism.trajectory_hash.is_some());
        let mut wave = Reader::open(File::open(b.0.join("run.zwf")).unwrap()).unwrap();
        let col = wave
            .labels()
            .iter()
            .position(|label| label == "v(out)")
            .unwrap();
        assert!(wave.rows() > 2);
        let bits = [wave.time_column().unwrap(), col].map(|index| {
            wave.samples(index, 0..wave.rows())
                .unwrap()
                .into_iter()
                .map(f64::to_bits)
                .collect::<Vec<_>>()
        });
        (manifest, bits)
    };
    let reference = solve("", "v(out)");
    for save in ["", ".save v(leaf)"] {
        assert_eq!(reference, solve(save, "v(out)"));
        assert_eq!(reference, solve(save, "v(out),v(leaf)"));
    }
}

fn sim_json(b: &Bench, args: &[&str]) -> Json {
    let mut full = args.to_vec();
    full.push("--json");
    let out = b.run(&full, true);
    let doc = json::parse(&String::from_utf8(out.stdout).unwrap());
    assert_eq!(doc["schema"].string(), "zams.result/3");
    assert_eq!(doc["status"].string(), "COMPLETED");
    doc
}

#[test]
fn sim_policy_inputs_reflect_statistics_strict_dc_float_and_ngspice_compat() {
    let b = Bench::new();
    let plain = b.0.join("plain.sp");
    let stats_deck = b.0.join("stats.scs");
    std::fs::write(
        &plain,
        concat!(
            "* plain rc\n",
            "V1 in 0 PULSE(0 1 0 1n 1n 5n 10n)\n",
            "R1 in out 1k\n",
            "C1 out 0 1p\n",
            ".tran 1n 20n\n",
            ".end\n",
        ),
    )
    .unwrap();
    std::fs::write(
        &stats_deck,
        concat!(
            "simulator lang=spectre\n",
            "parameters rval=1k\n",
            "statistics {\n",
            "  process {\n",
            "    vary rval dist=gauss std=10\n",
            "  }\n",
            "}\n",
            "V1 (in 0) vsource type=pulse val0=0 val1=1 rise=1n fall=1n width=5n period=10n\n",
            "R1 (in out) resistor r=rval\n",
            "C1 (out 0) capacitor c=1p\n",
            "tr tran stop=20n step=1n\n",
        ),
    )
    .unwrap();
    let plain_s = plain.to_str().unwrap();
    let stats_s = stats_deck.to_str().unwrap();
    for preset in ["ax", "mx"] {
        let base = sim_json(
            &b,
            &["sim", plain_s, "--probe", "v(out)", "--preset", preset],
        );
        let base_run = &base["runs"].array()[0];
        let base_sha = base["resolved_policy"]["solvpol2_sha256"].string();
        assert!(matches!(base_run["fold"], Json::True), "{preset} base fold");
        assert!(
            matches!(base_run["prune_stubs"], Json::True),
            "{preset} base prune_stubs"
        );

        let stats = sim_json(
            &b,
            &["sim", stats_s, "--probe", "v(out)", "--preset", preset],
        );
        assert!(
            matches!(stats["runs"].array()[0]["prune_stubs"], Json::False),
            "{preset} statistics deck must record prune_stubs=false"
        );

        let strict = sim_json(
            &b,
            &[
                "sim",
                plain_s,
                "--probe",
                "v(out)",
                "--preset",
                preset,
                "--strict-dc-float",
            ],
        );
        let strict_run = &strict["runs"].array()[0];
        assert!(
            matches!(strict_run["fold"], Json::False),
            "{preset} strict fold"
        );
        assert!(
            matches!(strict_run["prune_stubs"], Json::False),
            "{preset} strict prune_stubs"
        );
        assert!(
            matches!(strict_run["rc_fmax"], Json::Null),
            "{preset} strict rc_fmax"
        );
        if preset == "mx" {
            assert!(
                base_run["rc_fmax"].number() > 0.,
                "mx baseline must record finite rc_fmax before --strict-dc-float clears it"
            );
        }
        assert_ne!(
            strict["resolved_policy"]["solvpol2_sha256"].string(),
            base_sha,
            "{preset} strict-dc-float must change solvpol2_sha256"
        );

        let compat = sim_json(
            &b,
            &[
                "sim",
                plain_s,
                "--probe",
                "v(out)",
                "--preset",
                preset,
                "--ngspice-compat",
            ],
        );
        assert_ne!(
            compat["resolved_policy"]["solvpol2_sha256"].string(),
            base_sha,
            "{preset} ngspice-compat must change solvpol2_sha256"
        );
    }
}

#[test]
fn analog_checkpoint_saved_with_more_than_20_workers_restarts_with_fewer() {
    let b = Bench::new();
    let deck = b.0.join("rc.sp");
    let ckpt = b.0.join("ckpt.bin");
    std::fs::write(
        &deck,
        concat!(
            "* checkpoint restart over 20 workers\n",
            "V1 in 0 PULSE(0 1 0 1n 1n 5n 10n)\n",
            "R1 in out 1k\n",
            "C1 out 0 1p\n",
            ".tran 1n 20n\n",
            ".end\n",
        ),
    )
    .unwrap();
    let deck_s = deck.to_str().unwrap();
    let ckpt_s = ckpt.to_str().unwrap();
    let full = b.run(
        &["sim", deck_s, "--probe", "v(out)", "--threads", "4"],
        true,
    );
    b.run(
        &[
            "sim",
            deck_s,
            "--probe",
            "v(out)",
            "--threads",
            "32",
            "--save-state",
            ckpt_s,
            "--save-at",
            "10n",
        ],
        true,
    );
    let raw_ckpt = std::fs::read(&ckpt).unwrap();
    assert!(raw_ckpt.starts_with(b"ZAMSCKP\0"));
    let saved_workers = u64::from_le_bytes(raw_ckpt[24..32].try_into().unwrap());
    assert_eq!(
        saved_workers, 32,
        "checkpoint header must preserve saved worker count > 20"
    );
    let resumed = b.run(
        &[
            "sim",
            deck_s,
            "--probe",
            "v(out)",
            "--threads",
            "4",
            "--restart",
            ckpt_s,
        ],
        true,
    );
    let full_text = String::from_utf8(full.stdout).unwrap();
    let resumed_text = String::from_utf8(resumed.stdout).unwrap();
    assert_eq!(
        full_text.lines().last(),
        resumed_text.lines().last(),
        "restarted final sample must match uninterrupted solve bit-for-bit"
    );
}

#[test]
fn clock_period_preserves_phase_counters_stale_lu_stats_and_trajectory_hash() {
    let b = Bench::new();
    let deck = b.0.join("clk.sp");
    let mut clk = String::from(
        "* periodic pulsed sparse ladder\n.model dmod d is=1e-14\nV1 n0 0 PULSE(0 1 0 1n 1n 4n 10n)\n",
    );
    for i in 0..70 {
        let next = if i == 69 {
            "out".to_string()
        } else {
            format!("n{}", i + 1)
        };
        clk.push_str(&format!("R{i} n{i} {next} 100\nC{i} {next} 0 0.1p\n"));
    }
    clk.push_str("Dout out 0 dmod\n.tran 1n 40n\n.end\n");
    std::fs::write(&deck, clk).unwrap();
    let deck_s = deck.to_str().unwrap();
    let serial = sim_json(
        &b,
        &[
            "sim",
            deck_s,
            "--probe",
            "v(out)",
            "--threads",
            "1",
            "--phase-counters",
            "--sparse-lu-mode",
            "stale-lu-gmres",
        ],
    );
    let windowed = sim_json(
        &b,
        &[
            "sim",
            deck_s,
            "--probe",
            "v(out)",
            "--threads",
            "2",
            "--clock-period",
            "10n",
            "--phase-counters",
            "--sparse-lu-mode",
            "stale-lu-gmres",
        ],
    );
    let s_run = &serial["runs"].array()[0];
    let w_run = &windowed["runs"].array()[0];
    assert_eq!(w_run["sparse_lu_mode"].string(), "stale-lu-gmres");
    assert!(
        w_run["factor_calls"].number() > 0.,
        "factor_calls must be nonzero"
    );
    assert_eq!(
        w_run["factor_calls"].number(),
        s_run["factor_calls"].number()
    );
    assert!(
        matches!(w_run["phase_counters"], Json::Object(_)),
        "phase_counters must be a non-null object"
    );
    assert_eq!(
        format!("{:?}", w_run["phase_counters"]),
        format!("{:?}", s_run["phase_counters"]),
        "phase_counters must match serial run"
    );
    assert_eq!(
        windowed["determinism"]["trajectory_hash"].string(),
        serial["determinism"]["trajectory_hash"].string(),
        "trajectory_hash must match serial run bit-for-bit"
    );
    let profiled = b.run(
        &[
            "sim",
            deck_s,
            "--probe",
            "v(out)",
            "--threads",
            "2",
            "--clock-period",
            "10n",
            "--sparse-lu-mode",
            "stale-lu-gmres",
            "--profile",
            "--json",
        ],
        true,
    );
    let prof_doc = json::parse(&String::from_utf8(profiled.stdout).unwrap());
    let prof_err = String::from_utf8(profiled.stderr).unwrap();
    let expected_hash = serial["determinism"]["trajectory_hash"].string();
    assert_eq!(
        prof_doc["determinism"]["trajectory_hash"].string(),
        expected_hash
    );
    assert!(
        prof_err.contains("profile ") && prof_err.contains(expected_hash),
        "clock-period --profile must emit live profile stats and trajectory hash: {prof_err}"
    );
}
