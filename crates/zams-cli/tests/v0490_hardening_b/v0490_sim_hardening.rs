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

const DIODE: &str = "D1 b 0 dm\n.model dm d is=1e-14 cjo=0.2p";
const STEP: &str = "PWL(0 0 0.5n 0 0.6n 1)";
const TIMES: &str = "20n,50n,100n,200n,390n";

fn delayed_channel(reverse: f64) -> Bench {
    use std::fmt::Write as _;
    use zams_solve::Complex64;

    let b = Bench::new();
    let mut data = String::from("# Hz S RI R 50\n");
    for k in 0..=1000 {
        let hz = f64::from(k) * 2e7;
        let w = std::f64::consts::TAU * hz;
        let (im, re) = (-w * 0.31e-9).sin_cos();
        let h = Complex64::new(re, im) / Complex64::new(1., w * 25e-12);
        writeln!(
            data,
            "{hz} 0 0 {} {} {} {} 0 0",
            h.re,
            h.im,
            reverse * h.re,
            reverse * h.im
        )
        .unwrap();
    }
    b.put("ch.s2p", &data);
    b
}

fn receiver(print: &str, load: &str) -> String {
    format!(
        "Channel and receiver
V1 in 0 {STEP} AC 1
R1 in a 40
Y1 a 0 b 0 nport file=\"ch.s2p\"
R2 b 0 100
C2 b 0 1p
{load}
.ac dec 1 1e9 1e9
.tran {print} 400n
.end
"
    )
}

#[test]
fn actimes_delayed_touchstone_matches_final_bias() {
    let b = delayed_channel(1.);
    for (print, load) in [
        ("20p", DIODE),
        ("20p", &format!("{DIODE}\n.options reltol=1e-6")),
        ("1n", DIODE),
        ("10n", ""),
    ] {
        let deck = receiver(print, load);
        b.put("d.sp", &deck);
        b.put("dc.sp", &deck.replace(STEP, "DC 1"));
        let ac = b.run(&["ac", "dc.sp", "--probe", "v(b)"], 0);
        let row = str::from_utf8(&ac.stdout).unwrap().lines().nth(1).unwrap();
        let reference: f64 = row.split(',').nth(3).unwrap().parse().unwrap();
        if !load.is_empty() {
            assert_eq!(format!("{reference:.7}"), "0.2271832");
        }
        let run = |times, threads| {
            let args = [
                "sim",
                "d.sp",
                "--probe",
                "v(b)",
                "--actimes",
                times,
                "--threads",
                threads,
            ];
            let text = String::from_utf8(b.run(&args, 0).stdout).unwrap();
            let count = times.split(',').count();
            assert_eq!(text.matches("reason_code=PASS").count(), count, "{text}");
            let rows = text.lines().filter_map(|s| s.strip_prefix("1e9,"));
            assert_eq!(rows.clone().count(), count, "{text}");
            for row in rows {
                let gain: f64 = row.split_once(',').unwrap().0.parse().unwrap();
                assert!((gain - reference).abs() < 1e-12, "{row} vs {reference}");
            }
            text
        };
        for time in TIMES.split(',') {
            run(time, "1");
        }
        if print == "10n" {
            // Projecting a one-ULP difference across this 1 fs landing
            // would exceed 1 nV over the print interval.
            run("20n,20.000001n", "1");
        }
        let full = run(TIMES, "1");
        assert!(full.starts_with(&run("20n,50n", "1")));
        assert_eq!(full, run(TIMES, "4"));
        assert_eq!(full, run(TIMES, "8"));
    }
}

#[test]
fn actimes_filters_delayed_history_roundoff_before_projection() {
    // Break exact reciprocity by one ULP to exercise the general delayed
    // convolution even when the matched two-port takes a shorter path.
    let b = delayed_channel(1f64.next_down());
    for (print, load, gain) in [("20p", DIODE, "0.2271832"), ("10n", "", "0.7079893")] {
        b.put("d.sp", &receiver(print, load));
        let args = ["--probe", "v(b)", "--actimes", TIMES];
        let doc = report(&b, &args, 0);
        let snapshots = doc["summary"]["actimes"]["snapshots"].array();
        assert_eq!(snapshots.len(), 5);
        for s in snapshots {
            assert_eq!(s["reason_code"].string(), "PASS");
            assert_eq!(s["settlement"]["g2_growth"].number(), 0.);
            let row = &s["ac"]["rows"].array()[0];
            assert_eq!(row.at(0), 1e9);
            assert_eq!(format!("{:.7}", row.at(1)), gain);
        }
    }
}

#[test]
fn actimes_delayed_channel_still_rejects_real_motion() {
    let b = delayed_channel(1.);
    let reject = |print, load, time| {
        b.put("d.sp", &receiver(print, load));
        let args = [
            "sim",
            "d.sp",
            "--probe",
            "v(b)",
            "--actimes",
            time,
            "--json",
        ];
        let out = b.run(&args, 5);
        let doc = json::parse(str::from_utf8(&out.stdout).unwrap());
        let snapshots = doc["summary"]["actimes"]["snapshots"].array();
        let last = snapshots.last().unwrap();
        assert_eq!(last["reason_code"].string(), "ACTIMES_UNSETTLED");
        assert!(matches!(last["ac"], json::Json::Null));
        doc
    };
    // A 0.8 pA change per print interval from rest trips only growth.
    let onset = reject(
        "20p",
        "Vpin pin 0 0\nIpin 0 pin PWL(0 0.01 20n 0.01 21n 0.01000000004)",
        "20n,20.0002n",
    );
    let snapshots = onset["summary"]["actimes"]["snapshots"].array();
    assert_eq!(snapshots[0]["reason_code"].string(), "PASS");
    let s = &snapshots[1]["settlement"];
    assert!(s["dv"].number() < 1e-9 && s["di"].number() < 1e-12);
    assert!(s["equilibrium_distance"].number() < 1e-6);

    reject(
        "10n",
        "Vslow x 0 PWL(0 1 400n 1.00000008)",
        "20n,20.000001n",
    );
    reject("20p", "Lring in ring 10n\nCring ring 0 1p", "20n");
    reject(
        "20p",
        "Cgrow g 0 1p\nGgrow 0 g g 0 1m\nIg 0 g PWL(0 0 19n 0 19.1n 1u 19.2n 0)",
        "20n",
    );
    // After the pulse, negative conductance amplifies a few pV
    // around 1 V. Only the projected drift exceeds its limit.
    let grow = "Vref ref 0 1\nCgrow g 0 1p\nGgrow 0 g g ref 30m\n\
                Ig 0 g PWL(0 0 99.9n 0 100n 3f 100.1n 0)";
    reject("10n", grow, "100.11n");
    // Five landings 1 fs apart leave only 2 fs to measure the prior trend.
    let clustered = reject(
        "10n",
        grow,
        "100.11n,100.110001n,100.110002n,100.110003n,100.110004n",
    );
    let snapshots = clustered["summary"]["actimes"]["snapshots"].array();
    assert_eq!(snapshots.len(), 5);
    assert!(snapshots[4]["settlement"]["dv"].number() > 1e-9);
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

// Compare the entire report, including the digest of every accepted binary
// sample for waveform runs. Only the worker count may differ.
fn sim_one_and_four(b: &Bench, args: &[&str], exit: i32) -> json::Json {
    let run = |workers: &str| {
        let o = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&b.0)
            .env("RAYON_NUM_THREADS", workers)
            .args(["sim", "d.sp", "--json", "--threads", workers])
            .args(args)
            .output()
            .unwrap();
        assert_eq!(o.status.code(), Some(exit), "{o:?}");
        String::from_utf8(o.stdout).unwrap()
    };
    let one = run("1");
    assert_eq!(
        one,
        run("4").replacen(r#""threads":4"#, r#""threads":1"#, 1)
    );
    json::parse(&one)
}

fn accepted_ab(b: &Bench) -> Vec<[f64; 3]> {
    sim_one_and_four(
        b,
        &[
            "--probe",
            "v(a),v(b)",
            "--wave-grid",
            "accepted",
            "--raw-out",
            "w.raw",
        ],
        0,
    );
    let raw = b.read("w.raw");
    let marker = b"Binary:\n";
    let start = raw.windows(marker.len()).position(|v| v == marker).unwrap() + marker.len();
    let (rows, rest) = raw[start..].as_chunks::<24>();
    assert!(rest.is_empty());
    rows.iter()
        .map(|r| {
            let (values, _) = r.as_chunks::<8>();
            std::array::from_fn(|i| f64::from_le_bytes(values[i]))
        })
        .collect()
}

#[test]
fn issue_1880_resting_varactors_keep_the_dc_divider_and_grow_the_step() {
    let b = Bench::new();
    let caps = "C1 a 0 C='1.95p*(1+0.1*v(a))'\nC2 a b C='0.65p*(1+0.1*v(a,b))'";
    let ddt =
        "B1 a 0 I='1.95p*(1+0.1*v(a))*ddt(v(a))'\nB2 a b I='0.65p*(1+0.1*v(a,b))*ddt(v(a,b))'";
    // At 10 ohms the 0.49 mV difference inherits rounding from two ~1.3 V nodes.
    for (r2, elements) in [(10960., caps), (10960., ddt), (10., caps), (10., ddt)] {
        b.put(
            "d.sp",
            &format!(
                "resting varactors
V1 in 0 1.39
R1 in a 1.81k
R2 a b {r2}
R3 b 0 26.39k
{elements}
C3 b 0 2.94p
.tran 0.1n 0.1n
.end
"
            ),
        );
        // A short stop bounds even a regression (formerly 6,671 steps).
        let rows = accepted_ab(&b);
        assert!(rows.len() < 64, "R2={r2}: {} samples", rows.len());
        assert_eq!(rows.last().unwrap()[0], 1e-10);
        let current = 1.39 / (1810. + r2 + 26390.);
        for [_, a, b] in rows {
            assert!((a - current * (r2 + 26390.)).abs() < 1e-12);
            assert!((b - current * 26390.).abs() < 1e-12);
        }
    }
}

#[test]
fn issue_1880_resting_current_dependent_inductor_keeps_the_dc_bias() {
    let b = Bench::new();
    b.put(
        "d.sp",
        "resting nonlinear inductor
V1 in 0 1.39
R1 in a 1.81k
L1 a b L='1u*(1+1000*i(L1))'
R2 b 0 26.39k
.tran 0.1n 0.1n
.end
",
    );
    let rows = accepted_ab(&b);
    assert!(rows.len() < 64, "{} samples", rows.len());
    assert_eq!(rows.last().unwrap()[0], 1e-10);
    let bias = 1.39 * 26.39 / (1.81 + 26.39);
    for [_, a, b] in rows {
        assert!((a - bias).abs() < 1e-12 && (b - bias).abs() < 1e-12);
    }
}

#[test]
fn issue_1881_voltage_table_tracks_linear_segments_in_both_directions() {
    use std::fmt::Write;
    let b = Bench::new();
    for n in [41, 81] {
        let mut deck = "measured curve\nV1 a 0 SIN(0 1 1meg)\nE1 b 0 TABLE {v(a)} =".to_owned();
        let h = 4. / f64::from(n - 1);
        for i in 0..n {
            let x = -2. + h * f64::from(i);
            write!(deck, " ({x:.6},{:.9})", x.tanh()).unwrap();
        }
        deck.push_str("\nR1 b 0 1k\n.tran 1n 2u\n.end\n");
        b.put("d.sp", &deck);
        let mut checked = 0;
        for [_, x, v] in accepted_ab(&b) {
            let lo = (x / h).floor() * h;
            let u = (x - lo) / h;
            // Leave the ten-percent rounded corners to the TABLE model.
            if (0.1..=0.9).contains(&u) {
                let y = |x: f64| (x.tanh() * 1e9).round() / 1e9;
                let expected = (1. - u) * y(lo) + u * y(lo + h);
                assert!(
                    (v - expected).abs() < 1e-13,
                    "{n} points at {x}: {v} vs {expected}"
                );
                checked += 1;
            }
        }
        assert!(checked > 1000);
    }
}

#[test]
fn issue_1884_frozen_buffer_residual_removes_only_trap_displacement_current() {
    let b = Bench::new();
    // Unity followers preserve the pin waveforms while leaving the branch
    // ripple visible to settlement, outside independent-rail damping.
    let buffer = "two-stage CMOS buffer
.model mn nmos level=54 vth0=.5 k1=.53 k2=-.0186
.model mp pmos level=54 vth0=-.5 k1=.53 k2=-.0186
Vdd supply 0 1.8
Edd dd 0 supply 0 1
Vin src 0 PWL(0 0 10p 0 50p 1.8) AC 1
Ein in 0 src 0 1
Mp1 a in dd dd mp l=160n w=2.2u
Mn1 a in 0 0 mn l=160n w=1.1u
Mp2 out a dd dd mp l=160n w=8.8u
Mn2 out a 0 0 mn l=160n w=4.4u
Cout out 0 20f
.tran 10p 20n
.ac dec 1 1meg 1meg
.end
";
    for deck in [
        buffer.to_owned(),
        buffer.replace(".tran", ".options reltol=1e-6\n.tran"),
    ] {
        b.put("d.sp", &deck);
        let doc = sim_one_and_four(&b, &["--probe", "v(out)", "--actimes", "5n,19n"], 0);
        let snaps = doc["summary"]["actimes"]["snapshots"].array();
        assert_eq!(snaps.len(), 2);
        for s in snaps {
            assert_eq!(s["reason_code"].string(), "PASS");
            assert!(s["settlement"]["equilibrium_distance"].number() < 1e-12);
            let gain = s["ac"]["rows"].array()[0].at(1);
            // Plain AC at the final 1.8 V bias.
            assert!((gain / 2.515691830575389e-10 - 1.).abs() < 1e-9);
        }
    }
    let moving = b.run(&["sim", "d.sp", "--probe", "v(out)", "--actimes", "30p"], 5);
    assert!(str::from_utf8(&moving.stdout)
        .unwrap()
        .contains("ACTIMES_UNSETTLED"));

    // The same ringing followers, plus a 100 ns pole. Only voltage drift
    // exceeds its limit after centering the followers' branch currents.
    let slow = "Vslow ramp 0 PWL(0 0 10p 0 50p 1u)\nRslow ramp slow 10meg\nCslow slow 0 10f";
    b.put("d.sp", &buffer.replace(".tran", &format!("{slow}\n.tran")));
    let doc = sim_one_and_four(&b, &["--probe", "v(out)", "--actimes", "5n"], 5);
    let snapshot = &doc["summary"]["actimes"]["snapshots"].array()[0];
    assert_eq!(snapshot["reason_code"].string(), "ACTIMES_UNSETTLED");
    assert!(matches!(snapshot["ac"], json::Json::Null));
    let s = &snapshot["settlement"];
    assert!(s["dv"].number() > 1e-9);
    assert!(s["di"].number() < 1e-12 && s["equilibrium_distance"].number() < 1e-12);
}
