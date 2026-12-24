//! Isolate discovery from the host's PDKs and reference executables.
#![cfg(unix)]
#[path = "../support/executable.rs"]
mod executable;
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{fs, path::PathBuf, process::Command};

struct Bench(PathBuf);

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

impl Bench {
    fn new() -> Self {
        let bench = Self(test_dir::create("zams bench"));
        // As in executable::write, keep the writable descriptor in a child.
        // A concurrent fork could otherwise inherit it and cause ETXTBSY
        // when this test starts its copy of zams-bench.
        let status = Command::new("cp")
            .arg(env!("CARGO_BIN_EXE_zams-bench"))
            .arg(bench.0.join("zams-bench"))
            .status()
            .unwrap();
        assert!(status.success(), "copying zams-bench failed: {status}");
        // Exercise the real divider and native deck conversion. Stop before
        // running the unrelated Monte Carlo suite. The full gate must fail.
        bench.script(
            "zams",
            r#"case "$1" in
            dc) echo "$5" >> "$HOME/threads" ;;
            __bench-vacask) ;;
            *) exit 1 ;;
        esac
        exec "$REAL_ZAMS" "$@""#,
        );
        bench
    }

    fn script(&self, name: &str, body: &str) {
        executable::write(&self.0.join(name), &format!("#!/bin/sh\n{body}\n")).unwrap();
    }

    fn command(&self) -> Command {
        let mut cmd = Command::new(self.0.join("zams-bench"));
        cmd.current_dir(&self.0)
            .env("REAL_ZAMS", env!("CARGO_BIN_EXE_zams"))
            .env("HOME", &self.0)
            .env("PATH", &self.0)
            .env_remove("ZAMS_OSDI_DIR")
            .env_remove("NGSPICE")
            .env_remove("VACASK")
            .args(["--out", "results"]);
        cmd
    }

    fn read(&self, file: &str) -> String {
        fs::read_to_string(self.0.join("results").join(file)).unwrap()
    }
}

#[test]
fn published_benchmark_instructions_match_template_and_verify() {
    let instructions = include_str!("../../src/bin/bench/status.md.in")
        .lines()
        .find(|line| line.contains("zams-bench.sh --verify"))
        .unwrap();
    let report = include_str!("../../../../docs/status.md");
    assert!(
        report.lines().any(|line| line == instructions),
        "{instructions}"
    );

    let output = Command::new(env!("CARGO_BIN_EXE_zams-bench"))
        .current_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/../.."))
        .arg("--verify")
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn predictive_phase_counters_follow_the_benchmark_flag() {
    let bench = Bench::new();
    bench.script(
        "zams",
        r#"case "$1" in
            dc|sim) exec "$REAL_ZAMS" "$@" ;;
            *) exit 1 ;;
        esac"#,
    );
    for enabled in [false, true] {
        let mut command = bench.command();
        if enabled {
            command.arg("--phase-counters");
        }
        let out = command
            .args(["--tier-b", "--format", "json"])
            .output()
            .unwrap();
        // The missing references still fail the public gate.
        assert_eq!(out.status.code(), Some(1));
        assert_eq!(out.stdout, bench.read("status.json").as_bytes());
        let results = bench.read("tier-b/predictive.json");
        assert_eq!(results.contains("\"phase_counters\""), enabled);
        let report = json::parse(&results);
        assert_eq!(report["schema_version"].number(), 1.);
        let cases = report["cases"].array();
        assert_eq!(cases.len(), 2);
        for case in cases {
            assert_eq!(
                case["state"].string(),
                "pass",
                "{}",
                String::from_utf8_lossy(&out.stderr)
            );
            if enabled {
                let counters = &case["phase_counters"];
                assert!(counters["factor_nnz"].number() > 0.);
                assert_eq!(
                    counters["solver_phases"]["lu"]["factor_nnz"].number(),
                    counters["factor_nnz"].number()
                );
            }
        }
    }
}

#[test]
fn invalid_measurement_options_fail_before_running_engines() {
    let bench = Bench::new();
    let max = usize::MAX.to_string();
    for args in [
        &["--warmup"][..],
        &["--repeats"],
        &["--warmup", "-1"],
        &["--repeats", "1.5"],
        &["--repeats", "0"],
        &["--warmup", &max],
        &["--warmup", "0", "--warmup", "1"],
        &["--repeats", "2", "--repeats", "2"],
        &["--format", "unknown"],
    ] {
        let out = bench.command().args(args).output().unwrap();
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(1), "{args:?}");
        assert!(
            out.stdout.is_empty() && err.contains(args[0]),
            "{args:?}: {err}"
        );
    }
    assert!(!bench.0.join("threads").exists());
    assert!(!bench.0.join("results").exists());
}

#[test]
fn missing_references_skip_only_vacask_and_explicit_errors_name_the_binary() {
    let bench = Bench::new();
    let out = bench.command().args(["--format", "json"]).output().unwrap();
    let err = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(1));
    assert!(
        err.contains("skipping VACASK") && err.contains("set NGSPICE"),
        "{err}"
    );
    assert_eq!(out.stdout, bench.read("status.json").as_bytes());
    let status = json::parse(&bench.read("status.json"));
    let divider = status["cases"].array();
    assert_eq!(divider[0]["name"].string(), "zams");
    assert_eq!(divider[0]["state"].string(), "pass");
    assert_eq!(divider[1]["state"].string(), "fail");
    assert_eq!(divider[2]["state"].string(), "skip");
    assert_eq!(status["three_way"]["counts"]["skip"].number(), 1.);
    assert_eq!(status["tier_a"]["threads"].at(1), 20.);
    assert!(bench.read("status.md").contains("--warmup 0 --repeats 1"));
    bench.script("broken", "echo probe-failure >&2; exit 23");
    bench.script("unpinned", "echo 'ngspice-470 VACASK 0.3.40'");
    for key in ["NGSPICE", "VACASK"] {
        bench.script(&key.to_lowercase(), "echo should-not-run >&2; exit 2");
        for path in ["./missing", "./broken", "./unpinned"] {
            let out = bench.command().env(key, path).output().unwrap();
            let err = String::from_utf8_lossy(&out.stderr);
            assert_eq!(out.status.code(), Some(1));
            assert!(
                out.stdout.is_empty()
                    && err.contains(&path[2..])
                    && err.to_ascii_uppercase().contains(key),
                "{err}"
            );
            if path == "./broken" {
                assert!(err.contains("23") && err.contains("probe-failure"), "{err}");
            }
        }
    }
}

#[test]
fn divider_uses_both_references_and_times_only_measured_runs() {
    let bench = Bench::new();
    let mut wave = String::new();
    let mut raw = b"Flags: real\nNo. Variables: 2\nNo. Points: 1001\nVariables:\n 0 bias voltage\n 1 out voltage\nBinary:\n".to_vec();
    for i in 0..=1000 {
        let x = f64::from(i) / 1000.;
        wave.push_str(&format!("{x} {}\n", x / 2.));
        raw.extend(x.to_ne_bytes());
        raw.extend((x / 2.).to_ne_bytes());
    }
    fs::write(bench.0.join("wave"), wave).unwrap();
    fs::write(bench.0.join("raw"), raw).unwrap();
    bench.script(
        "ngspice-47",
        r#"if [ "$1" = --version ]; then echo ngspice-47; exit; fi
        echo 'Using KLU as Direct Linear Solver'
        /bin/cat "$HOME/wave" > wave.dat"#,
    );
    bench.script(
        "vacask",
        r#"if [ "$1" = -h ]; then echo 'VACASK 0.3.4' >&2; exit; fi
        /bin/cat "$HOME/raw" > trace.raw"#,
    );
    let out = bench
        .command()
        .args(["--format", "csv", "--warmup", "1", "--repeats", "2"])
        .output()
        .unwrap();
    let err = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(1));
    assert!(err.contains("benchmark gate failed"), "{err}");
    assert_eq!(
        fs::read_to_string(bench.0.join("threads")).unwrap(),
        "1\n20\n".repeat(3)
    );
    let csv = String::from_utf8(out.stdout).unwrap();
    assert!(csv.contains("cases,DC divider,zams,pass,"), "{err}");
    assert!(csv.contains("three_way,divider,DC divider,pass,"), "{err}");
    let timings = json::parse(&bench.read("timings.json"));
    let pairs = timings.array();
    assert_eq!(pairs.len(), 2, "{err}");
    let timed: Vec<_> = csv
        .lines()
        .skip(1)
        .map(|line| {
            let fields = line.split(',').collect::<Vec<_>>();
            assert_eq!(fields.len(), 16);
            fields
        })
        .filter(|fields| !fields[12].is_empty())
        .collect();
    assert_eq!(timed.len(), 2);
    for ((pair, row), reference) in pairs
        .iter()
        .zip(timed)
        .zip(["ngspice-47 KLU", "VACASK 0.3.4"])
    {
        assert_eq!(pair["reference"].string(), reference);
        assert_eq!(row[12], reference);
        assert_eq!(pair["runs_ns"].array().len(), 2);
        assert!(pair["zams_ns"].number() > 0.);
        for (cell, key) in row[13..].iter().zip(["zams_ns", "reference_ns", "speedup"]) {
            assert_eq!(cell.parse::<f64>().unwrap(), pair[key].number());
        }
    }
    assert_eq!(pairs[0]["zams_ns"].number(), pairs[1]["zams_ns"].number());
    assert!(bench
        .command()
        .arg("--verify")
        .output()
        .unwrap()
        .status
        .success());
}

#[test]
fn simulation_failures_are_diagnostic_and_never_reported_as_skips() {
    let bench = Bench::new();
    bench.script(
        "ng",
        r#"if [ "$1" = --version ]; then echo ngspice-47; exit; fi
        echo 'Using KLU as Direct Linear Solver'
        echo 'analysis ABORTED' >&2"#,
    );
    bench.script(
        "vac",
        r#"if [ "$1" = -h ]; then echo 'VACASK 0.3.4'; exit; fi
        echo 'simulation diagnostic' >&2
        exit 17"#,
    );
    let out = bench
        .command()
        .env("NGSPICE", "./ng")
        .env("VACASK", "./vac")
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(1));
    let err = String::from_utf8_lossy(&out.stderr);
    for marker in [
        "ngspice KLU failed",
        "analysis ABORTED",
        "VACASK failed",
        "17",
        "simulation diagnostic",
    ] {
        assert!(err.contains(marker), "{err}");
    }
    let md = bench.read("status.md");
    assert_eq!(out.stdout, md.as_bytes());
    let data = bench.read("status.json");
    let status = json::parse(&data);
    assert_eq!(status["counts"]["DC divider"]["fail"].number(), 2.);
    assert_eq!(status["three_way"]["counts"]["fail"].number(), 1.);
    assert_eq!(status["three_way"]["counts"]["skip"].number(), 0.);
    assert!(!data.contains("simulation diagnostic") && !md.contains("simulation diagnostic"));
    assert!(json::parse(&bench.read("timings.json")).array().is_empty());
}

#[test]
fn successful_ngspice_exit_still_requires_klu_and_wave_data() {
    let bench = Bench::new();
    for (body, diagnostic) in [
        ("echo 'different solver'", "did not confirm KLU"),
        (
            "echo 'Using KLU as Direct Linear Solver'",
            "empty ngspice wrdata",
        ),
        (
            "echo 'Using KLU as Direct Linear Solver'; echo '1 NaN' > wave.dat",
            "invalid ngspice wrdata",
        ),
    ] {
        bench.script(
            "ngspice",
            &format!("if [ \"$1\" = --version ]; then echo ngspice-47; exit; fi\n{body}"),
        );
        let out = bench.command().output().unwrap();
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(1));
        assert!(err.contains(diagnostic), "{err}");
        assert_eq!(
            json::parse(&bench.read("status.json"))["cases"].array()[1]["state"].string(),
            "fail"
        );
    }
}

#[test]
fn small_decks_cannot_overwrite_the_seal() {
    let bench = Bench::new();
    for arg in ["--tier-b", "--verify", "--repeats", "--warmup"] {
        let mut cmd = bench.command();
        cmd.args(["--small-decks", arg]);
        if matches!(arg, "--repeats" | "--warmup") {
            cmd.arg("2");
        }
        assert!(!cmd.status().unwrap().success());
        assert!(!bench.0.join("results").exists());
    }
}
