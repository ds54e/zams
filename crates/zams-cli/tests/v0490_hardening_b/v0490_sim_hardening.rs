//! CLI contracts at transient clock seams, checkpoint cuts and frozen snapshots.

use crate::wave_a::{json, Bench};
use std::{fs, str};

// Binary-exact clock edges and a partial final window.
const PERIOD: &str = "119.20928955078125n";
const PULSE: &str = "Clocked RC
.param t=119.20928955078125n
V1 in 0 PULSE(0 1 0 {t/8} {t/8} {t/4} {t})
R1 in out 1k
C1 out 0 1p
.tran {t/8} {4.25*t} 0 {t/32}
.end
";

const LOOP: &str = "Settled three-pole loop
Iref 0 p dc 1m ac 1
Vprobe p n 0
Rp p 0 1k
Rn n 0 1k
Gx 0 x n 0 1m
Rx x 0 1k
Cx x 0 1n
Gy 0 y x 0 1m
Ry y 0 1k
Cy y 0 1n
Gz 0 z y 0 1m
Rz z 0 1k
Cz z 0 1n
Greturn p 0 z 0 8m
.tran 1n 20n
.stb Vprobe dec 17 100 10meg
.ac lin 2 1 10
.end
";

fn report(b: &Bench, args: &[&str], exit: i32) -> json::Json {
    let args = [&["sim", "d.sp", "--json"][..], args].concat();
    let run = b.run(&args, exit);
    let doc = json::parse(str::from_utf8(&run.stdout).unwrap());
    assert_eq!(doc["exit_code"].number(), f64::from(exit));
    if exit != 0 {
        assert_eq!(doc["status"].string(), "ERROR");
        assert!(doc["runs"].array().is_empty());
        assert!(doc["artifacts"].array().is_empty());
    }
    doc
}

#[test]
fn clock_and_worker_errors_do_not_publish() {
    let b = Bench::new();
    b.put("w.zwf", "original");
    for spec in [
        "0", "-0", "-1p", "NaN", "inf", "-inf", "1e999", "1e-300", "bad",
    ] {
        let doc = report(&b, &["--wave-out", "w.zwf", "--clock-period", spec], 3);
        let error = &doc["diagnostics"].array()[0];
        assert_eq!(error["code"].string(), "INPUT");
        assert!(error["message"].string().contains("--clock-period"));
    }
    for other in ["--clock-period", "--checkpoint-in", "--checkpoint-out"] {
        report(&b, &["--clock-period", "2p", other, "w.zwf"], 3);
    }
    report(&b, &["--clock-period"], 3);
    for extra in [&[][..], &["--clock-period", "2p"], &["--stbtimes", "0"]] {
        let args = [&["--threads", "0"][..], extra].concat();
        let doc = report(&b, &args, 2);
        assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "USAGE");
    }
    assert_eq!(b.read("w.zwf"), b"original");
}

#[test]
fn accepted_clock_rows_and_artifacts_match_serial_at_one_and_four_threads() {
    let b = Bench::new();
    b.put("d.sp", PULSE);
    let run = |extra: &[&str]| {
        let base = ["sim", "d.sp", "--json", "--probe", "v(in),v(out),i(v1)"];
        let grid = ["--wave-grid", "accepted"];
        let files = ["-o", "w.csv", "-o", "w.zwf", "-o", "w.raw"];
        b.run(&[&base[..], &grid, &files, extra].concat(), 0)
    };
    let files = || ["w.csv", "w.zwf", "w.raw"].map(|file| b.read(file));
    let serial = run(&["--threads", "1"]).stdout;
    let reference = files();
    let csv = str::from_utf8(&reference[0]).unwrap();
    let times: Vec<f64> = csv
        .lines()
        .skip(1)
        .map(|row| row.split_once(',').unwrap().0.parse().unwrap())
        .collect();
    let period = 2_f64.powi(-23);
    assert!(times.windows(2).all(|pair| pair[0] < pair[1]));
    for i in 0..=4 {
        assert!(times.contains(&(f64::from(i) * period)));
    }
    assert_eq!(times.last().copied(), Some(4.25 * period));

    // Cross-check every timestamp, including the initial state, in all three writers.
    let mut wave =
        zams_cli::xwf2::Reader::open(fs::File::open(b.0.join("w.zwf")).unwrap()).unwrap();
    let rows = wave.run_rows(0).unwrap();
    assert_eq!(wave.samples(0, rows).unwrap(), times);
    drop(wave);
    let marker = b"Binary:\n";
    let raw = &reference[2];
    let start = raw.windows(marker.len()).position(|v| v == marker).unwrap() + marker.len();
    let (rows, remainder) = raw[start..].as_chunks::<32>();
    assert!(remainder.is_empty());
    assert_eq!(rows.len(), times.len());
    for (row, t) in rows.iter().zip(&times) {
        assert_eq!(&row[..8], &t.to_le_bytes());
    }

    // Plain sim reports the actual solver budget in provenance.
    let four = String::from_utf8(run(&["--threads", "4"]).stdout).unwrap();
    assert_eq!(json::parse(&four)["provenance"]["threads"].number(), 4.);
    assert_eq!(
        four.replacen(r#""threads":4"#, r#""threads":1"#, 1)
            .as_bytes(),
        serial
    );
    assert!(files() == reference);
    for threads in ["1", "4"] {
        for clock in [PERIOD, "70n"] {
            let result = run(&["--clock-period", clock, "--threads", threads, "--verbose"]);
            let log = str::from_utf8(&result.stderr).unwrap();
            if clock == PERIOD {
                assert!(
                    log.contains(&format!("clock windows=4 workers={threads}")),
                    "{log}"
                );
                assert!(!log.contains("fallback=serial"), "{log}");
            } else {
                assert!(
                    log.contains("fallback=serial reason=clock off the source grid"),
                    "{log}"
                );
            }
            // A clock window always uses one solver worker. Compare the entire envelope.
            assert_eq!(result.stdout, serial);
            assert!(files() == reference, "{clock} {threads}T");
        }
    }
    // The first stop is off grid. A quiet run can reject the entire plan
    // before allocating any speculative windows.
    let quiet = run(&["--clock-period", "70n", "--threads", "4"]);
    assert_eq!(quiet.stdout, serial);
    assert!(files() == reference);
}

#[test]
fn snapshot_times_are_strict_and_include_both_endpoints() {
    let b = Bench::new();
    b.put("d.sp", LOOP);
    for (flag, probe) in [("--actimes", "v(x)"), ("--stbtimes", "Vprobe")] {
        let run = |spec: &str, exit| report(&b, &[flag, spec, "--probe", probe], exit);
        for spec in ["2n,1n", "1n,1n", "1n,1000p", "-1p", "0,21n"] {
            let doc = run(spec, 3);
            let error = &doc["diagnostics"].array()[0];
            assert_eq!(error["code"].string(), "ACTIMES_INVALID_RANGE");
            assert_eq!(error["object"].string(), flag);
        }
        for spec in ["NaN", "inf", "1n,,2n", &["0"; 65].join(",")] {
            run(spec, 2);
        }
        let doc = run("0,10n,20n", 0);
        let snapshots = doc["summary"][&flag[2..]]["snapshots"].array();
        let times: Vec<_> = snapshots.iter().map(|s| s["time_s"].number()).collect();
        assert_eq!(times, [0., 1e-8, 2e-8]);
    }
}

#[test]
fn explicit_solver_settings_override_every_preset_in_either_order() {
    let b = Bench::new();
    b.put("d.sp", LOOP);
    for (preset, reduced, tral) in [
        ("cx", "on", "on"),
        ("ax", "off", "on"),
        ("mx", "off", "off"),
    ] {
        let base = ["sim", "d.sp", "--probe", "v(x)", "--profile"];
        let choose = ["--preset", preset];
        let method = [
            "--method",
            "be",
            "--errpreset",
            "conservative",
            "--reltol",
            "1e-6",
        ];
        let steps = ["--reduced-newton", reduced, "--step-ladder", "sqrt2"];
        let devices = ["--chord-depth", "4", "--tral", tral, "--rc-fmax", "2G"];
        let options = [&method[..], &steps, &devices].concat();
        let run = |a: &[&str], c: &[&str]| {
            let result = b.run(&[&base[..], a, c].concat(), 0);
            let log = str::from_utf8(&result.stderr).unwrap();
            let solver = log
                .lines()
                .find(|line| line.starts_with("profile solver "))
                .unwrap();
            assert!(solver.contains("step_ladder=sqrt2 chord_depth=4"), "{log}");
            assert_eq!(solver.contains("reduced_newton=true"), reduced == "on");
            assert!(solver.contains(&format!("tral_enabled={}", tral == "on")));
            assert!(
                log.contains("reltol=1e-6 method=BackwardEuler errpreset=Conservative"),
                "{log}"
            );
            assert!(log.contains("ticer fmax=2e9 "), "{log}");
            result.stdout
        };
        assert_eq!(run(&choose, &options), run(&options, &choose));
    }
}

#[test]
fn missing_corrupt_and_truncated_checkpoints_leave_outputs_untouched() {
    let b = Bench::new();
    b.put("d.sp", PULSE);
    report(&b, &["--save-state", "good", "--save-at", "200n"], 0);
    let mut image = b.read("good");
    let middle = image.len() / 2;
    fs::write(b.0.join("short"), &image[..middle]).unwrap();
    image[middle] ^= 1;
    fs::write(b.0.join("corrupt"), image).unwrap();
    b.put("invalid", "not a checkpoint");
    let files = ["next", "w.csv", "w.raw", "w.zwf", "trace.zfr"];
    for path in files {
        b.put(path, "keep");
    }
    for path in ["missing", "short", "corrupt", "invalid", "."] {
        let state = ["--checkpoint-in", path, "--checkpoint-out", "next"];
        let trace = ["--flight-record", "trace.zfr", "--probe", "v(out)"];
        let wave = ["-o", "w.csv", "-o", "w.raw", "-o", "w.zwf"];
        let doc = report(&b, &[&state[..], &trace, &wave].concat(), 3);
        let error = &doc["diagnostics"].array()[0];
        assert_eq!(error["code"].string(), "INPUT");
        if path == "missing" {
            assert!(error["message"].string().contains(path));
        }
        for file in files {
            assert_eq!(b.read(file), b"keep");
        }
    }
    for at in ["-1p", "NaN", "1u"] {
        report(&b, &["--checkpoint-out", "next", "--save-at", at], 3);
        assert_eq!(b.read("next"), b"keep");
    }
}

#[test]
fn checkpoint_paths_cannot_alias_inputs_or_other_outputs() {
    let b = Bench::new();
    b.put("d.sp", PULSE);
    report(&b, &["--checkpoint-out", "state", "--save-at", "200n"], 0);
    let saved = b.read("state");
    for input in ["--checkpoint-in", "--restart", "--restore"] {
        for output in [
            "--checkpoint-out",
            "--save-state",
            "--flight-record",
            "--wave-out",
            "--raw-out",
        ] {
            let doc = report(
                &b,
                &[input, "state", output, "./state", "--probe", "v(out)"],
                6,
            );
            assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "OUTPUT");
            assert_eq!(b.read("state"), saved);
        }
    }
    report(&b, &["--checkpoint-out", "./d.sp"], 6);
    assert_eq!(b.read("d.sp"), PULSE.as_bytes());
    report(
        &b,
        &[
            "--checkpoint-in",
            "missing.json",
            "--json-out",
            "./missing.json",
        ],
        6,
    );
    assert!(!b.0.join("missing.json").exists());
    report(
        &b,
        &["--checkpoint-out", "new", "--flight-record", "./new"],
        6,
    );
    assert!(!b.0.join("new").exists());
    for other in ["--restart", "--restore", "--checkpoint-in"] {
        report(&b, &["--checkpoint-in", "state", other, "second"], 2);
    }
    report(&b, &["--checkpoint-out", "new", "--save-state", "state"], 2);
    assert_eq!(b.read("state"), saved);
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink("state", b.0.join("link")).unwrap();
        fs::hard_link(b.0.join("state"), b.0.join("hard")).unwrap();
        for alias in ["link", "hard"] {
            for output in ["--checkpoint-out", "--flight-record"] {
                report(&b, &["--checkpoint-in", "state", output, alias], 6);
                assert_eq!(b.read(alias), saved);
                assert_eq!(b.read("state"), saved);
            }
        }
    }
}

#[test]
fn restart_restores_the_reader_budget_and_records_only_the_suffix() {
    let b = Bench::new();
    b.put("d.sp", PULSE);
    let run = |args: &[&str]| {
        let base = [
            "sim",
            "d.sp",
            "--probe",
            "v(out)",
            "--flight-record",
            "run.zfr",
        ];
        b.run(&[&base[..], args].concat(), 0).stdout
    };
    let full = run(&[]);
    let trace = b.read("run.zfr");
    let mut reference = None;
    for writers in ["1", "4", "21", "256"] {
        let save = [
            "--threads",
            writers,
            "--save-at",
            "200n",
            "--checkpoint-out",
            "mid",
        ];
        assert_eq!(run(&save), full);
        assert!(b.read("run.zfr") == trace);
        let resume = [
            "--checkpoint-in",
            "mid",
            "--threads",
            "4",
            "--save-state",
            "last",
        ];
        let suffix = run(&resume);
        let end = b.read("run.zfr");
        let header = b"time_s,v(out)\n";
        let body = suffix.strip_prefix(header).unwrap();
        assert!(!body.is_empty() && suffix.len() < full.len() && full.ends_with(body));
        assert!(!end.is_empty() && end.len() < trace.len() && trace.ends_with(&end));
        // A subsequent checkpoint must use the reader's budget.
        let actual = (suffix, end, b.read("last"));
        assert!(
            reference.get_or_insert_with(|| actual.clone()) == &actual,
            "{writers}T"
        );
    }
}

#[test]
fn accepted_restart_excludes_both_limits_at_the_cut() {
    let b = Bench::new();
    b.put(
        "d.sp",
        "Current jump
Vd in 0 PULSE(0 1 0 1n 1n 2n 8n)
C1 in 0 1p
.tran 1n 16n
.end
",
    );
    let rows = |args: &[&str]| {
        let base = ["--probe", "i(vd)", "--wave-grid", "accepted"];
        let wave = ["-o", "a.csv", "-o", "a.zwf"];
        report(&b, &[&base[..], &wave, args].concat(), 0);
        String::from_utf8(b.read("a.csv")).unwrap()
    };
    let full = rows(&[]);
    let time = |row: &str| row.split_once(',').unwrap().0.parse::<f64>().unwrap();
    for (spec, cut) in [("0", 0.), ("1n", 1e-9)] {
        assert_eq!(
            rows(&["--checkpoint-out", "state", "--save-at", spec]),
            full
        );
        let data: Vec<_> = full.lines().skip(1).collect();
        assert_eq!(data.iter().filter(|row| time(row) == cut).count(), 2);
        let expected = &data[data.partition_point(|row| time(row) <= cut)..];
        assert!(!expected.is_empty());
        for flag in ["--restart", "--restore", "--checkpoint-in"] {
            let suffix = rows(&[flag, "state", "--threads", "4"]);
            assert_eq!(suffix.lines().skip(1).collect::<Vec<_>>(), expected);
        }
    }
}

#[test]
fn issue_1311_trap_displacement_current_is_distinct_from_real_drift() {
    let b = Bench::new();
    let amp = include_str!("../../../../tests/fixtures/issues/1311/amp.sp");
    b.put("d.sp", amp);
    let ac = |times, workers, code| {
        b.run(
            &[
                "sim",
                "d.sp",
                "--probe",
                "v(d)",
                "--actimes",
                times,
                "--threads",
                workers,
            ],
            code,
        )
        .stdout
    };
    let transient = ac("1.25n", "1", 5);
    assert!(str::from_utf8(&transient)
        .unwrap()
        .contains("ACTIMES_UNSETTLED"));
    let times = "50n,100n,200n,390n";
    let settled = ac(times, "1", 0);
    assert_eq!(settled, ac(times, "4", 0));
    let out = str::from_utf8(&settled).unwrap();
    assert_eq!(out.matches("reason_code=PASS").count(), 4);
    let gains: Vec<f64> = out
        .lines()
        .filter(|row| row.starts_with("1e6,"))
        .map(|row| row.split(',').nth(1).unwrap().parse().unwrap())
        .collect();
    assert_eq!(gains.len(), 4);
    assert!(gains.iter().all(|g| (g - 4.107480581006905).abs() < 1e-12));
    let stage = amp.split_once(".ac").unwrap().0;
    b.put(
        "d.sp",
        &LOOP
            .replace("Iref 0 p dc 1m ac 1", stage)
            .replace(".tran 1n 20n", ""),
    );
    let stb = |workers| {
        b.run(
            &[
                "sim",
                "d.sp",
                "--stbtimes",
                "50n,390n",
                "--threads",
                workers,
            ],
            0,
        )
        .stdout
    };
    let rows = stb("1");
    assert_eq!(rows, stb("4"));
    assert_eq!(
        str::from_utf8(&rows)
            .unwrap()
            .matches("settled=true status=PASS")
            .count(),
        2
    );
}
