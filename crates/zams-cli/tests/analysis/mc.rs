use super::{json, success};
use crate::test_dir;
use std::{fs, path::PathBuf, process::Command};

#[path = "mc/high_sigma.rs"]
mod high_sigma;
#[path = "mc/sampling.rs"]
mod sampling;

struct Deck(PathBuf);

impl Deck {
    fn new() -> Self {
        Self(test_dir::create("zams-mc"))
    }

    fn write(&self, text: &str) {
        fs::write(self.0.join("dut.sp"), text).unwrap();
    }

    fn run(&self, command: &str, args: &[&str]) -> String {
        self.report(command, args, success)
    }

    fn report(
        &self,
        command: &str,
        args: &[&str],
        check: fn(std::process::Output) -> String,
    ) -> String {
        check(self.command(command, args).output().unwrap())
    }

    fn command(&self, command: &str, args: &[&str]) -> Command {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0)
            .args(matches!(command, "four" | "fft").then_some("wave"))
            .args([command, "--netlist", "dut.sp"])
            .args(args);
        cmd
    }

    fn full(&self, command: &str, args: &[&str]) -> String {
        success(crate::full_report(&mut self.command(command, args)))
    }

    fn mc(&self, analysis: &str, args: &[&str]) -> String {
        self.mc_report(analysis, args, success)
    }

    fn mc_report(
        &self,
        analysis: &str,
        args: &[&str],
        check: fn(std::process::Output) -> String,
    ) -> String {
        self.compare_mc(analysis, args, "20", check)
    }

    fn compare_mc(
        &self,
        analysis: &str,
        args: &[&str],
        threads: &str,
        check: fn(std::process::Output) -> String,
    ) -> String {
        let run = |threads| {
            self.report(
                "mc",
                &[
                    &["--analysis", analysis, "--runs", "8", "--threads", threads][..],
                    args,
                ]
                .concat(),
                check,
            )
        };
        let serial = run("1");
        assert_eq!(serial, run(threads));
        serial
    }
}

fn unresolved_report(output: std::process::Output) -> String {
    assert_eq!(output.status.code(), Some(5), "{output:?}");
    String::from_utf8(output.stdout).unwrap()
}

fn failed_report(output: std::process::Output) -> String {
    assert_eq!(output.status.code(), Some(4), "{output:?}");
    assert!(
        String::from_utf8_lossy(&output.stderr).contains("MC solver failures:"),
        "{output:?}"
    );
    String::from_utf8(output.stdout).unwrap()
}

impl Drop for Deck {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn scalar_mc_chunks_replay_draws_noise_and_measurements_bit_for_bit() {
    let d = Deck::new();
    d.write(
        "simulator lang=spectre
parameters x=1 y=2 z=3
statistics {
  process { vary x dist=gauss std=.2 vary y dist=lnorm std=.1 vary z dist=unif N=.5 }
  correlate param=[x y] cc=.6
  truncate tr=1.5
}
simulator lang=spice
Vx x 0 {x}
Vy y 0 {y}
Vz z 0 {z}
Vbias in 0 1
R1 in out {1000*x}
R2 out 0 {1000*y}
C1 out 0 {z*1p}
.tran .25n 2n
.meas tran average avg v(out)
.end",
    );
    let sample = |seed: &str, threads: &str, first: u64, runs: u64| {
        let csv = d.run(
            "mc",
            &[
                "--analysis",
                "tran",
                "--probe",
                "v(x),v(y),v(z),v(out)",
                "--source",
                "Vbias",
                "--mean",
                "1",
                "--sigma",
                ".1",
                "--noise-fmax",
                "500meg",
                "--noise-seed",
                "19",
                "--seed",
                seed,
                "--threads",
                threads,
                "--firstrun",
                &first.to_string(),
                "--numruns",
                &runs.to_string(),
                "--raw-out",
                "trials.raw",
            ],
        );
        let mut lines = csv.lines();
        assert_eq!(
            lines.next(),
            Some("run,source_value,status,v(x),v(y),v(z),v(out),average")
        );
        let rows: Vec<_> = lines
            .enumerate()
            .map(|(i, line)| {
                let fields: Vec<_> = line.split(',').collect();
                assert_eq!(fields[0].parse::<u64>().unwrap(), first - 1 + i as u64);
                assert_eq!(fields[2], "ok");
                [1, 3, 4, 5, 6, 7].map(|j| fields[j].parse::<f64>().unwrap().to_bits())
            })
            .collect();
        assert_eq!(rows.len() as u64, runs);
        (rows, fs::read(d.0.join("trials.raw")).unwrap())
    };
    let (reference, raw) = sample("42", "1", 1, 200);
    for threads in ["1", "4", "8"] {
        let (full, full_raw) = sample("42", threads, 1, 200);
        assert_eq!(full, reference);
        assert!(full_raw == raw, "RAW differs at {threads} threads");
        let mut chunks = Vec::new();
        let mut chunk_raw = Vec::new();
        for first in [1, 51, 101, 151] {
            let (rows, plots) = sample("42", threads, first, 50);
            chunks.extend(rows);
            chunk_raw.extend(plots);
        }
        assert_eq!(chunks, reference);
        assert!(chunk_raw == raw, "chunked RAW differs at {threads} threads");
    }
    let (other, _) = sample("43", "4", 1, 200);
    for col in 0..6 {
        assert!(reference.iter().zip(&other).any(|(a, b)| a[col] != b[col]));
    }
}

#[test]
fn scalar_mc_validates_one_based_runs_without_rounding_or_wrapping() {
    let d = Deck::new();
    d.write("scalar MC\n.param p=agauss(1,.1,1)\nV1 out 0 {p}\n.end");
    let args = ["--probe", "v(out)", "--runs", "1"];
    let default = d.run("mc", &args);
    let explicit = d.run(
        "mc",
        &[&args[..], &["--firstrun", "1", "--seed", "0"]].concat(),
    );
    assert_eq!(default, explicit);
    let max = u64::MAX.to_string();
    let last = d.run("mc", &[&args[..], &["--firstrun", &max]].concat());
    assert!(last.starts_with("run,v(out)\n18446744073709551614,"));
    for (first, runs) in [("0", "1"), ("-1", "1"), ("1.5", "1"), (&max, "2")] {
        d.report(
            "mc",
            &["--probe", "v(out)", "--runs", runs, "--firstrun", first],
            |out| {
                assert_eq!(out.status.code(), Some(2), "{out:?}");
                assert!(out.stdout.is_empty());
                assert!(String::from_utf8_lossy(&out.stderr).contains("--firstrun"));
                String::new()
            },
        );
    }
}

#[test]
fn probe_and_measurement_cannot_share_an_mc_column() {
    let d = Deck::new();
    d.write("collision\nV1 out 0 1\n.tran 1n 10n\n.meas tran v(out) avg v(out)\n.end");
    for format in ["csv", "json"] {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&d.0).args([
            "mc",
            "--netlist",
            "dut.sp",
            "--analysis",
            "tran",
            "--runs",
            "1",
            "--probe",
            "V(OUT)",
        ]);
        let output = if format == "json" {
            crate::full_report(&mut cmd)
        } else {
            cmd.output().unwrap()
        };
        assert!(
            !output.status.success() && output.stdout.is_empty(),
            "{output:?}"
        );
        let err = String::from_utf8(output.stderr).unwrap();
        assert!(err.contains("duplicate") && err.contains("v(out)"), "{err}");
    }
}

#[test]
fn stepped_rc_frozen_replay() {
    let d = Deck::new();
    let body = |r, c, step| {
        format!(
            "random RC
.param r={r} cap={c}
{step}
Vin in 0 PWL(0 0 1p 1)
R1 in out {{r}}
C1 out 0 {{cap}}
Vdraw draw 0 {{r}}
.tran 2n 4u 0 1n
.meas tran half when v(out)=0.5 rise=1
.end"
        )
    };
    d.write(&body(
        "agauss(1000,50,1)",
        "1n",
        ".step param cap list 0.5n 1n",
    ));
    let csv = d.mc("tran", &["--probe", "v(draw)"]);
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some("cap,run,status,v(draw),half"));
    let ngspice =
        zams_cli::env_compat::bundled_ngspice(&zams_cli::env_compat::osdi_dir(None).unwrap());
    let live = zams_cli::env_compat::OSDI_DIR.get().is_some() || ngspice.exists();
    if live {
        assert!(
            success(Command::new(&ngspice).arg("--version").output().unwrap())
                .contains("ngspice-47")
        );
    }
    let mut max_analytic = 0_f64;
    let mut max_ng = 0_f64;
    let mut draws = Vec::new();
    for (i, row) in lines.enumerate() {
        let f: Vec<_> = row.split(',').collect();
        assert_eq!(f[0].parse::<f64>().unwrap(), [0.5e-9, 1e-9][i / 8]);
        assert_eq!(f[1], (i % 8).to_string());
        assert_eq!(f[2], "ok");
        let r: f64 = f[3].parse().unwrap();
        let c: f64 = f[0].parse().unwrap();
        let time: f64 = f[4].parse().unwrap();
        let expected = r * c * std::f64::consts::LN_2;
        assert!((time / expected - 1.).abs() < 1e-4, "{row}");
        d.write(&body(f[3], f[0], ""));
        let sim = json::parse(&d.run("sim", &["--json"]));
        assert_eq!(
            time.to_bits(),
            sim["runs"].array()[0]["measurements"]["half"]
                .number()
                .to_bits()
        );
        max_analytic = max_analytic.max((time / expected - 1.).abs());
        if live {
            let stdout = success(
                Command::new(&ngspice)
                    .current_dir(&d.0)
                    .args(["-b", "dut.sp"])
                    .output()
                    .unwrap(),
            );
            let ng = stdout
                .lines()
                .find_map(|line| {
                    let (name, value) = line.split_once('=')?;
                    (name.trim() == "half").then(|| {
                        value
                            .split_whitespace()
                            .next()
                            .unwrap()
                            .parse::<f64>()
                            .unwrap()
                    })
                })
                .unwrap();
            let error = (time / ng - 1.).abs();
            assert!(error <= 0.01, "{row} vs ngspice {ng}");
            max_ng = max_ng.max(error);
        }
        draws.push(r);
    }
    assert_eq!(draws.len(), 16);
    eprintln!("16 frozen RC replays, sim 0 ULP, max analytic relative error {max_analytic:.3e}");
    if live {
        eprintln!("max RC ngspice relative error {max_ng:.3e}");
    }
    assert!(draws[..8].windows(2).any(|rs| rs[0] != rs[1]));
}

#[test]
fn sampled_measurement_binding_errors_only_fail_the_affected_trials() {
    let d = Deck::new();
    let deck = "conditional measurement node
.param z=agauss(0,1,1)
Vdraw draw 0 {z}
.if z >= 0
Vtap tap 0 2
.endif
.meas dc pick find v(tap) at=0
.end";
    d.write(&deck.replace("v(tap)", "v(draw)"));
    let reference = d.mc("dc", &[]);
    let mut expected = String::from("run,status,v(draw),pick\n");
    let mut failures = Vec::new();
    for (i, row) in reference.lines().skip(1).enumerate() {
        let draw = row.rsplit(',').next().unwrap();
        if draw.parse::<f64>().unwrap() < 0. {
            failures.push(i);
            expected.push_str(&format!("{i},failed,,\n"));
        } else {
            expected.push_str(&format!("{i},ok,{draw},2\n"));
        }
    }
    assert!(!failures.is_empty() && failures.len() < 8);
    d.write(deck);
    for threads in ["1", "3"] {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&d.0)
            .args([
                "mc",
                "--netlist",
                "dut.sp",
                "--analysis",
                "dc",
                "--probe",
                "v(draw)",
                "--runs",
                "8",
                "--threads",
                threads,
            ])
            .output()
            .unwrap();
        let errors = String::from_utf8_lossy(&output.stderr);
        let runs = errors
            .lines()
            .filter_map(|line| {
                let (run, detail) = line.strip_prefix("MC run ")?.split_once(": ")?;
                assert!(detail.contains("tap"), "{detail}");
                Some(run.parse::<usize>().unwrap())
            })
            .collect::<Vec<_>>();
        assert_eq!(runs, failures, "{errors}");
        assert_eq!(success(output), expected);
    }
    let json = d.mc("dc", &["--probe", "v(draw)", "--json"]);
    assert_eq!(
        json.matches("\"failed\",null,null]").count(),
        failures.len()
    );
}

#[test]
fn invalid_measurement_on_every_topology_is_a_request_error() {
    let d = Deck::new();
    d.write("missing node\nV1 x 0 {agauss(0,1,1)}\n.meas dc pick find v(absent) at=0\n.end");
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&d.0)
        .args([
            "mc",
            "--netlist",
            "dut.sp",
            "--analysis",
            "dc",
            "--runs",
            "4",
        ])
        .output()
        .unwrap();
    assert!(
        !output.status.success() && output.stdout.is_empty(),
        "{output:?}"
    );
    assert!(String::from_utf8_lossy(&output.stderr).contains("absent"));
}

#[test]
fn failed_trials_keep_sampled_step_coordinates() {
    let d = Deck::new();
    let deck = "stepped rail
.param rail=agauss(1,0.1,1)
.step param vdd list {rail} {rail+0.1}
V1 out 0 {vdd}
R1 out 0 {sqrt(rail-0.98)}
.tran 1n 5n
.end";
    let args = ["--probe", "v(out)"];
    d.write(&deck.replace("{sqrt(rail-0.98)}", "1k"));
    let reference = d.mc("tran", &args);
    d.write(deck);
    let actual = d.mc_report("tran", &args, failed_report);
    assert!(actual.contains(",failed,") && actual.contains(",ok,"));
    fn coordinates(csv: &str) -> Vec<Vec<&str>> {
        csv.lines()
            .skip(1)
            .map(|row| row.split(',').take(2).collect())
            .collect()
    }
    assert_eq!(coordinates(&actual), coordinates(&reference));
}

#[test]
fn zero_duration_average_keeps_other_trial_measurements() {
    let d = Deck::new();
    d.write(
        "end of transient
Vin in 0 1
R1 in 0 1k
.tran 1n 10n
.meas tran endavg avg v(in) from=10n
.meas tran peak max v(in)
.end",
    );
    let json = d.mc_report("tran", &["--json"], unresolved_report);
    assert_eq!(json.matches("\"unresolved\",null,1]").count(), 8, "{json}");
}

#[test]
fn initial_condition_draws_are_independent_and_replay_by_node() {
    let d = Deck::new();
    let simulate = |cards| {
        d.write(&format!(
            "independent initial voltages
Ra a 0 1k
Rb b 0 1k
Ca a 0 1n
Cb b 0 1n
{cards}
.tran 1n 2n
.meas tran va find v(a) at=0
.meas tran vb find v(b) at=0
.end"
        ));
        d.mc("tran", &[])
    };
    let a = "V(a)={agauss(1,0.1,1)}";
    let b = "V(b)={agauss(1,0.1,1)}";
    let csv = simulate(format!(".ic {a}\n.ic {b}"));
    assert_eq!(csv, simulate(format!(".ic {b} {a}")));
    assert_eq!(
        csv,
        simulate(".ic v (A) = {agauss(1,0.1,1)} v(b) {agauss(1,0.1,1)}".into())
    );
    assert_eq!(csv.lines().count(), 9);
    for row in csv.lines().skip(1) {
        let fields: Vec<_> = row.split(',').collect();
        assert_eq!(fields[1], "ok");
        assert_ne!(fields[2], fields[3]);
    }
}

#[test]
fn unresolved_and_failed_trials_keep_their_places() {
    let d = Deck::new();
    d.write(
        "three outcomes
Vdraw draw 0 1
Vin in 0 PWL(0 0 1u 1)
Bproduct scaled 0 V=v(in)*v(draw)
Rcheck draw draw r='1k*(v(draw)-0.25)'
.meas tran hit when v(in)=0.5 rise=1
.meas tran selected when v(scaled)=1 rise=1
.tran 10n 1u
.end",
    );
    let args = [
        "--source", "Vdraw", "--mean", "0.5", "--sigma", "1", "--seed", "123",
    ];
    let csv = d.mc_report("tran", &args, failed_report);
    assert_eq!(
        csv.lines().next().unwrap(),
        "run,source_value,status,hit,selected"
    );
    let mut counts = [0; 3];
    for (i, row) in csv.lines().skip(1).enumerate() {
        let f: Vec<_> = row.split(',').collect();
        assert_eq!(f[0], i.to_string());
        let draw: f64 = f[1].parse().unwrap();
        if draw <= 0.25 {
            assert_eq!(&f[2..], ["failed", "", ""]);
            counts[2] += 1;
        } else {
            assert!((f[3].parse::<f64>().unwrap() - 0.5e-6).abs() < 1e-16);
            if draw < 1. {
                assert_eq!((f[2], f[4]), ("unresolved", ""));
                counts[1] += 1;
            } else {
                assert_eq!(f[2], "ok");
                assert!((f[4].parse::<f64>().unwrap() - 1e-6 / draw).abs() < 1e-14);
                counts[0] += 1;
            }
        }
    }
    assert_eq!(counts.iter().sum::<usize>(), 8);
    assert!(counts.iter().all(|v| *v > 0), "{csv}");
    let json = d.mc_report("tran", &[&args[..], &["--json"]].concat(), failed_report);
    assert!(json.contains("\"failed\",null,null") && json.contains("\"unresolved\","));

    d.write("inconsistent ideal sources\nVa out 0 0\nVb out 0 1\n.tran 1n 10n\n.end");
    let singular = d.mc_report("tran", &["--probe", "v(out)"], failed_report);
    assert_eq!(singular.lines().count(), 9);
    for (i, row) in singular.lines().skip(1).enumerate() {
        assert_eq!(row, format!("{i},failed,"));
    }
}

#[test]
fn dc_and_ac_reduce_sweeps_across_batch_boundaries() {
    let d = Deck::new();
    d.write(
        "RC response
Vin in 0 DC 1 AC 1
R1 in out 1k
C1 out 0 1u
.dc Vin 1 -1 -0.01
.ac lin 65 0 1000
.meas dc zero when v(out)=0 fall=1
.meas ac mid find vm(out) at=500
.end",
    );
    for (analysis, expected, measured) in [
        ("dc", -1., 0.),
        (
            "ac",
            1. / 1_f64.hypot(std::f64::consts::TAU),
            1. / 1_f64.hypot(std::f64::consts::PI),
        ),
    ] {
        let csv = d.mc(analysis, &["--probe", "v(out)"]);
        let rows: Vec<_> = csv.lines().skip(1).collect();
        assert_eq!(rows.len(), 8);
        for row in rows {
            let f: Vec<_> = row.split(',').collect();
            assert_eq!(f[1], "ok");
            assert!((f[2].parse::<f64>().unwrap() - expected).abs() < 1e-12);
            assert!((f[3].parse::<f64>().unwrap() - measured).abs() < 1e-12);
        }
    }
}

#[test]
fn ac_db_at_a_transmission_zero_only_fails_if_selected() {
    let d = Deck::new();
    for frequency in [0, 500] {
        d.write(&format!(
            "high-pass RC
Vin in 0 AC 1
C1 in out 1u
R1 out 0 1k
.ac lin 65 0 1000
.meas ac db find vdb(out) at={frequency}
.end"
        ));
        let csv = d.mc_report(
            "ac",
            &[],
            if frequency == 0 {
                failed_report
            } else {
                success
            },
        );
        assert_eq!(csv.lines().count(), 9);
        for (i, row) in csv.lines().skip(1).enumerate() {
            if frequency == 0 {
                assert_eq!(row, format!("{i},failed,"));
            } else {
                let db: f64 = row
                    .strip_prefix(&format!("{i},ok,"))
                    .unwrap()
                    .parse()
                    .unwrap();
                let omega_rc = std::f64::consts::PI;
                let expected = 20. * (omega_rc / omega_rc.hypot(1.)).log10();
                assert!((db - expected).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn stb_reduces_first_crossing_and_preserves_missing_margin() {
    let d = Deck::new();
    let deck = "buffered feedback pole
Rp p 0 1k
Rn n 0 1k
E1 a 0 n 0 1
R1 a b 1k
C1 b 0 1u
Gforward p 0 b 0 8m
Vprobe p n 0
.stb Vprobe dec 100 1 100k
.end";
    d.write(deck);
    let csv = d.mc("stb", &[]);
    let reference = d.run("stb", &["--threads", "1"]);
    let expected = reference
        .lines()
        .skip(1)
        .map(|row| row.split(',').nth(6).unwrap())
        .find(|pm| !pm.is_empty())
        .unwrap();
    assert_eq!(csv.lines().next(), Some("run,status,phase_margin_deg"));
    assert_eq!(csv.lines().count(), 9);
    for (i, row) in csv.lines().skip(1).enumerate() {
        assert_eq!(row, format!("{i},ok,{expected}"));
    }
    let gm = d.mc_report("stb", &["--probe", "gain_margin_db"], unresolved_report);
    for (i, row) in gm.lines().skip(1).enumerate() {
        assert_eq!(row, format!("{i},unresolved,"));
    }
}

#[test]
fn stb_mc_warns_once_and_rejects_reversed_margins_for_yield() {
    let d = Deck::new();
    let deck = "three equal poles
.param g=agauss(25,0.25,1)
E1 a 0 0 fb {g}
R1 a b 1k
C1 b 0 1n
E2 c 0 b 0 1
R2 c d 1k
C2 d 0 1n
E3 e 0 d 0 1
R3 e out 1k
C3 out 0 1n
Vp out fb 0
Rfb fb 0 1meg
.stb Vp dec 50 1k 100meg
.end";
    let args = [
        "--probe",
        "gain_margin_db",
        "--spec",
        "gain_margin_db > 3",
        "--min-yield",
        "90",
        "--json",
    ];
    let grade = |deck: &str, nominal_gain: Option<f64>, warning_hz: Option<u32>| {
        let margin = nominal_gain.map(|g| 20. * (8. / g).log10());
        let passes = margin.is_some_and(|db| db > 3.);
        d.write(deck);
        let mut serial = None;
        for threads in ["1", "4"] {
            let mc = ["--analysis", "stb", "--runs", "8", "--threads", threads];
            let out = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&d.0)
                .args(["mc", "dut.sp"])
                .args(mc)
                .args(args)
                .output()
                .unwrap();
            assert_eq!(out.status.code(), Some(i32::from(!passes)), "{out:?}");
            let err = String::from_utf8(out.stderr).unwrap();
            let text = String::from_utf8(out.stdout).unwrap();
            let count = usize::from(warning_hz.is_some());
            assert_eq!(err.matches("negative real loop gain").count(), count);
            let doc = json::parse(&text);
            let warnings: Vec<_> = doc["diagnostics"]
                .array()
                .iter()
                .filter(|d| d["severity"].string() == "warning")
                .collect();
            assert_eq!(warnings.len(), count);
            if let Some(hz) = warning_hz {
                assert!(err.contains(&format!("negative real loop gain at {hz} Hz")));
                assert!(warnings[0]["message"]
                    .string()
                    .contains("reversed probe vp"));
            }
            let check = doc["checks"]
                .array()
                .iter()
                .find(|c| c["name"].string() == "joint yield")
                .unwrap();
            assert_eq!(
                check["status"].string(),
                if passes { "PASS" } else { "FAIL" }
            );
            assert_eq!(check["value"].number(), if passes { 100. } else { 0. });
            let table = &doc["runs"].array()[0]["table"];
            let field = |key| {
                let col = table["columns"]
                    .array()
                    .iter()
                    .position(|c| c["name"].string() == key)
                    .unwrap();
                table["rows"].array()[0].at(col)
            };
            if let Some(db) = margin {
                assert_eq!(field("unresolved"), 0.);
                assert!((field("gain_margin_db_mean") - db).abs() < 0.3);
            } else {
                assert_eq!(field("unresolved"), 8.);
            }
            let normalized = text.replace(r#""threads":4"#, r#""threads":1"#);
            assert_eq!(
                serial.get_or_insert_with(|| normalized.clone()),
                &normalized
            );
        }
    };
    grade(deck, Some(25.), None);
    grade(&deck.replace("Vp out fb", "Vp fb out"), None, Some(1000));

    // The correctly oriented loop already lags by 96° at 100 kHz.
    // Both crossings are in band and the nominal gain margin is 6 dB.
    let lagging = deck
        .replace("agauss(25,0.25,1)", "agauss(4,0.04,1)")
        .replace("50 1k", "50 100k");
    grade(&lagging, Some(4.), Some(100_000));
}

#[test]
fn stb_mc_grades_the_lowest_signed_margin_across_batches() {
    let d = Deck::new();
    let deck = include_str!("../../../../tests/fixtures/issues/934/loop.sp")
        .replace("0 fb 1000", "0 q 1000\nVp fb q 0")
        .replace(".end", ".stb Vp dec 50 1 1meg\n.end");
    d.write(&deck);
    let trace = d.run("stb", &["--threads", "1"]);
    let crossings: Vec<_> = trace
        .lines()
        .skip(1)
        .filter_map(|row| {
            let mut fields = row.split(',').skip(5);
            let hz = fields.next().unwrap();
            let pm = fields.next().unwrap();
            (!pm.is_empty()).then_some((hz, pm))
        })
        .collect();
    assert_eq!(crossings.len(), 2);
    assert!(crossings[0].1.parse::<f64>().unwrap() > 90.);
    assert!(crossings[1].1.parse::<f64>().unwrap() < -53.);
    let (hz, pm) = crossings[1];
    for threads in ["1", "4", "8"] {
        let args = ["--analysis", "stb", "--runs", "8", "--threads", threads];
        for (extra, expected) in [
            (&[][..], pm),
            (&["--probe", "phase_margin_deg"], pm),
            (&["--probe", "unity_gain_hz"], hz),
        ] {
            let csv = d.run("mc", &[&args[..], extra].concat());
            assert_eq!(csv.lines().count(), 9);
            for (i, row) in csv.lines().skip(1).enumerate() {
                assert_eq!(row, format!("{i},ok,{expected}"));
            }
        }
        d.report(
            "mc",
            &[
                &args[..],
                &["--spec", "phase_margin_deg > 0", "--min-yield", "100"],
            ]
            .concat(),
            |out| {
                assert_eq!(out.status.code(), Some(1), "{out:?}");
                String::from_utf8(out.stdout).unwrap()
            },
        );
    }
    // With a second high-pass stage the rising crossing is the limiting
    // one (+22.9 degrees), followed by a larger positive margin (+24.3).
    d.write(&deck.replace("R2 b c 1k\nC2 c 0 159.155n", "C2 b c 20n\nR2 c 0 1k"));
    let stable = d.mc("stb", &[]);
    for row in stable.lines().skip(1) {
        let pm = row.split(',').nth(2).unwrap().parse::<f64>().unwrap();
        assert!((22.9..23.).contains(&pm));
    }
}

#[test]
fn transient_noise_varies_by_trial_with_default_and_explicit_seeds() {
    let d = Deck::new();
    d.write(
        "Noise-only Monte Carlo
.options temp=27
R1 out 0 1k
.tran 1n 10n
.meas tran early find v(out) at=2.5n
.meas tran middle find v(out) at=5.5n
.end",
    );
    let args = ["--noise-fmax", "500meg", "--probe", "v(out)"];
    let default = d.mc("tran", &args);
    let seeded = d.mc("tran", &[&args[..], &["--noise-seed", "1"]].concat());
    assert_ne!(default, seeded);
    for csv in [default, seeded] {
        let rows: Vec<_> = csv
            .lines()
            .skip(1)
            .map(|row| {
                let fields: Vec<_> = row.split(',').collect();
                assert_eq!(fields[1], "ok");
                fields
            })
            .collect();
        assert_eq!(rows.len(), 8);
        for column in 2..=4 {
            let values: std::collections::BTreeSet<_> =
                rows.iter().map(|row| row[column]).collect();
            assert_eq!(values.len(), rows.len(), "{csv}");
        }
    }
}

#[test]
fn noisy_rc_replays_frozen_trials_and_fourier_spectra() {
    let d = Deck::new();
    let deck = |r, seed| {
        format!("thermal RC\n.param r={r}\nR1 out 0 {{r}}\nC1 out 0 1p\nVdraw draw 0 {{r}}\n.tran 0.25n 8n\n.trannoise fmax=500meg seed={seed} scale=2\n.meas tran power rms v(out)\n.four 125meg v(out)\n.end")
    };
    // Reconstruct each standalone sim seed from the documented MC stream.
    let mix = |mut z: u64| {
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    };
    let base = 57_u64;
    d.write(&deck("agauss(1000,20,1)", base));
    let csv = d.mc("tran", &["--probe", "v(draw),v(out)"]);
    for row in csv.lines().skip(1) {
        let fields: Vec<_> = row.split(',').collect();
        assert_eq!(fields[1], "ok");
        let run = fields[0].parse::<u64>().unwrap();
        let state = base.wrapping_add(run.wrapping_mul(0x9e3779b97f4a7c15));
        d.write(&deck(fields[2], base ^ mix(base) ^ mix(state)));
        let report = json::parse(&d.run("sim", &["--json"]));
        let rms = report["runs"].array()[0]["measurements"]["power"].number();
        assert!(rms > 0.);
        assert_eq!(rms, fields[4].parse::<f64>().unwrap());
        let trace = d.run("sim", &["--probe", "v(out)"]);
        let last: f64 = trace
            .lines()
            .last()
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse()
            .unwrap();
        assert_eq!(last, fields[3].parse::<f64>().unwrap());
        if fields[0] == "0" {
            let expected = report["runs"].array()[0]["four"].array()[0]["harmonics"].array()[1]
                ["amplitude"]
                .number();
            for (cmd, tolerance) in [("four", 1e-14), ("fft", 1e-3)] {
                let table = crate::table(&d.full(cmd, &[]));
                let amplitude = table["rows"].array()[1].at(4);
                assert!(
                    (amplitude / expected - 1.).abs() < tolerance,
                    "{cmd} {amplitude} vs {expected}"
                );
            }
        }
    }
}

#[test]
fn clamped_current_find_rms_and_crossing_follow_held_cells() {
    let d = Deck::new();
    let base =
        "clamped current\nVs out 0 0\nR1 out 0 1k\n.tran 0.25n 4n\n.trannoise fmax=500meg seed=93";
    d.write(base);
    let trace = d.run("sim", &["--probe", "i(vs)"]);
    let cells: Vec<f64> = trace
        .lines()
        .skip(1)
        .step_by(4)
        .map(|row| row.split_once(',').unwrap().1.parse().unwrap())
        .collect();
    assert_eq!(cells.len(), 4);
    assert_ne!(cells[0], cells[1]);
    let level = (cells[0] + cells[1]) / 2.;
    d.write(&format!("{base}\n.meas tran inside find i(vs) at=1.000000001n\n.meas tran boundary find i(vs) at=1n\n.meas tran rmsval rms i(vs)\n.meas tran hit when i(vs)={level:e} td=0.9n\n.end"));
    let report = json::parse(&d.run("sim", &["--json"]));
    let m = &report["runs"].array()[0]["measurements"];
    assert_eq!(m["inside"].number(), cells[1]);
    assert_eq!(m["boundary"].number(), cells[0]);
    assert_eq!(m["hit"].number(), 1e-9);
    let rms = (cells.iter().map(|i| i * i).sum::<f64>() / 4.).sqrt();
    assert!((m["rmsval"].number() / rms - 1.).abs() < 1e-14);
}

#[test]
fn dc_axis_cannot_also_be_the_sampled_source() {
    let out = super::run(
        "mc",
        "divider.sp",
        "v(out)",
        &[
            "--analysis",
            "dc",
            "--source",
            "VBIAS",
            "--mean",
            "2",
            "--sigma",
            "1",
            "--runs",
            "2",
        ],
    );
    assert!(!out.status.success() && out.stdout.is_empty());
    assert!(String::from_utf8_lossy(&out.stderr).contains(".dc sweep axis"));
}

#[test]
fn streamed_json_rows_remain_ordered_across_worker_buffers() {
    let d = Deck::new();
    d.write("linear\nV1 out 0 2\nR1 out 0 1k\n.end");
    let output = d.full(
        "mc",
        &[
            "--analysis",
            "dc",
            "--probe",
            "v(out)",
            "--runs",
            "3000",
            "--threads",
            "2",
        ],
    );
    let json = crate::table(&output);
    let rows = json["rows"].array();
    assert_eq!(rows.len(), 3000);
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(row.at(0), i as f64);
        assert_eq!(row.array()[1].string(), "ok");
        assert_eq!(row.at(2), 2.);
    }
}

#[test]
fn invalid_draws_keep_rows_and_fail_full_and_summary_reports() {
    let d = Deck::new();
    d.write(
        "sampled resistor
.param x=agauss(1,1,1)
V1 a 0 1
R1 a b {1k*sqrt(x)}
R2 b 0 1k
.tran 1n 5n
.end",
    );
    for analysis in ["dc", "tran"] {
        let run = |args: &[&str]| {
            d.report(
                "mc",
                &[&["--analysis", analysis, "--probe", "v(b)"][..], args].concat(),
                failed_report,
            )
        };
        let full = run(&["--runs", "40", "--report", "full"]);
        assert_eq!(full.lines().count(), 41);
        assert_eq!(full.matches(",failed,").count(), 6);
        let summary = run(&["--runs", "40", "--report", "summary"]);
        assert!(summary.lines().nth(1).unwrap().ends_with(",40,34,0,6,0.85"));
        let doc = json::parse(&run(&["--runs", "1", "--seed", "6", "--json"]));
        assert_eq!(doc["status"].string(), "ERROR");
        assert_eq!(doc["exit_code"].number(), 4.);
        assert_eq!(
            doc["diagnostics"].array()[0]["message"].string(),
            "MC solver failures: 1"
        );
        let rows = doc["runs"].array()[0]["table"]["rows"].array();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].array()[1].string(), "failed");
        assert!(matches!(rows[0].array()[2], json::Json::Null));
    }
}

#[test]
fn invalid_initial_parameter_draw_keeps_later_trials_and_indices() {
    let d = Deck::new();
    let deck = "sampled source
.param offset=agauss(0.5,0.2,1)
Vdie die 0 {offset}
.end";
    let args = ["--param-seed", "2", "--probe", "v(die)"];
    d.write(deck);
    let draws = d.mc("dc", &args);
    // With the lower limit the mean is invalid as well. Run 2 is
    // the first usable deck and must still appear in its original slot.
    for limit in [0.6, 0.45] {
        d.write(&deck.replace("{offset}", &format!("{{sqrt({limit}-offset)}}")));
        let result = d.mc_report("dc", &args, failed_report);
        assert_eq!(result.lines().count(), 9);
        assert_eq!(result.lines().nth(1), Some("0,failed,"));
        assert!(result.lines().nth(3).unwrap().starts_with("2,ok,"));
        for (i, (raw, row)) in draws.lines().zip(result.lines()).skip(1).enumerate() {
            let offset: f64 = raw.rsplit(',').next().unwrap().parse().unwrap();
            if offset > limit {
                assert_eq!(row, format!("{i},failed,"));
            } else {
                assert_eq!(row, format!("{i},ok,{}", (limit - offset).sqrt()));
            }
        }
    }
}

#[test]
fn scalar_dc_uses_the_same_last_point_as_dc() {
    let d = Deck::new();
    for (start, stop, step, expected) in [
        ("1.1", "1.2", "0.05", "1.2"),
        ("1.2", "1.1", "-0.05", "1.1"),
        (
            "1000000000000.1",
            "1000000000000.2",
            "0.05",
            "1000000000000.2",
        ),
        ("1.1", "1.19", "0.05", "1.1500000000000001"),
    ] {
        d.write(&format!("sweep\nVin in 0 0\n.dc Vin {start} {stop} {step}"));
        let dc = d.run("dc", &["--probe", "v(in)"]);
        assert_eq!(dc.lines().last().unwrap(), format!("{expected},{expected}"));
        let mc = d.mc("dc", &["--probe", "v(in)"]);
        assert_eq!(mc.lines().count(), 9);
        for (i, row) in mc.lines().skip(1).enumerate() {
            assert_eq!(row, format!("{i},ok,{expected}"));
        }
    }
}

#[test]
fn inline_pwl_supply_is_replaced_for_the_whole_transient() {
    let d = Deck::new();
    d.write("supply\nVdd out 0 PWL(0 0 1n 1 5n 2)\nR1 out 0 1k\n.tran 1n 5n\n.meas tran supply avg v(out)");
    let csv = d.mc(
        "tran",
        &[
            "--source", "VDD", "--mean", "1", "--sigma", "0.1", "--probe", "v(out)",
        ],
    );
    for row in csv.lines().skip(1) {
        let fields: Vec<_> = row.split(',').collect();
        assert_eq!(fields[2], "ok");
        let draw: f64 = fields[1].parse().unwrap();
        for value in &fields[3..] {
            assert!(
                (value.parse::<f64>().unwrap() - draw).abs() < 1e-12,
                "{row}"
            );
        }
    }
}

fn refused_hb_offset(out: std::process::Output) -> String {
    assert_eq!(out.status.code(), Some(3), "{out:?}");
    assert!(out.stdout.is_empty(), "{out:?}");
    String::from_utf8(out.stderr).unwrap()
}

#[test]
fn mc_hb_port_bias_matches_an_explicit_series_resistor() {
    let d = Deck::new();
    let run = |source| {
        d.write(&format!(
            "diode mixer
{source}
Vlo lo 0 sin(0 0.1 10meg)
Rlo lo b 1k
R1 a b 50
D1 b 0 dm
R2 b 0 1k
.model dm d is=1e-14
.end"
        ));
        let csv = d.run(
            "mc",
            &[
                "--analysis",
                "hb",
                "--fund",
                "10meg",
                "--harmonics",
                "5",
                "--runs",
                "3",
                "--source",
                "V1",
                "--mean",
                "0.6",
                "--sigma",
                "0.05",
                "--probe",
                "v(b)",
            ],
        );
        csv.lines()
            .skip(1)
            .map(|row| {
                let fields: Vec<_> = row.split(',').collect();
                assert_eq!(fields[2], "ok");
                [1, 5].map(|i| fields[i].parse::<f64>().unwrap())
            })
            .collect::<Vec<_>>()
    };
    let port = run("V1 a 0 dc 0.6 portnum 1 z0 50");
    let plain = run("V1 s 0 dc 0.6\nR0 s a 50");
    assert_eq!(port.len(), 3);
    for ([draw, h1], [bias, reference]) in port.into_iter().zip(plain) {
        assert_eq!(draw, bias);
        assert!((h1 - reference).abs() < 1e-12);
    }
}

#[test]
fn sampled_waveform_becomes_dc_without_changing_other_hb_drives() {
    let d = Deck::new();
    for source in ["SIN(4 2 1k)", "PWL(0 1 1m 2)", "DC 4"] {
        d.write(&format!("sampled bias\nVbias bias 0 {source}\nVin in bias SIN(0 1 1k)\nR1 in 0 1k\n.tran 10u 250u\n.hb fund=1k harmonics=3"));
        let args = [
            "--source", "Vbias", "--mean", "1", "--sigma", "0.1", "--probe", "v(in)",
        ];
        for analysis in ["tran", "hb"] {
            let mut flags = args.to_vec();
            if analysis == "hb" {
                flags.extend(["--harmonic", "0,1"]);
                if source.starts_with("PWL") {
                    let error = d.mc_report(analysis, &flags, refused_hb_offset);
                    assert!(
                        error.contains("cannot sample DC offset of pwl source Vbias in HB"),
                        "{error}"
                    );
                    continue;
                }
            }
            let csv = d.mc(analysis, &flags);
            for row in csv.lines().skip(1) {
                let f: Vec<_> = row.split(',').collect();
                assert_eq!(f[2], "ok", "{row}");
                let number = |i: usize| f[i].parse::<f64>().unwrap();
                let expected = number(1) + f64::from(analysis == "tran");
                assert!((number(3) - expected).abs() < 1e-12, "{row}");
                if analysis == "hb" {
                    // The two in-phase SIN drives add. A scalar bias leaves Vin alone.
                    let h1 = if source.starts_with("SIN") { 1.5 } else { 0.5 };
                    assert!((number(8) - h1).abs() < 1e-12, "{row}");
                }
            }
        }
    }
}

#[test]
fn hb_rejects_unsupported_source_offsets_before_grading_yield() {
    let d = Deck::new();
    fs::write(d.0.join("input.pwl"), "0 0\n0.5e-6 1\n1e-6 0\n").unwrap();
    let grid = ["--fund", "1meg", "--harmonics", "31", "--probe", "v(b)"];
    let draw = ["--seed", "42", "--mean", "0", "--sigma", "0.1"];
    let reject = |wave| {
        let limits = ["--spec", "h1_mag < 0.1", "--min-yield", "99"];
        for extra in [&[][..], &limits] {
            let args = [&grid[..], &draw, &["--source", "V1"], extra].concat();
            let error = d.compare_mc("hb", &args, "4", refused_hb_offset);
            let expected = format!("cannot sample DC offset of {wave} source V1 in HB");
            assert!(error.contains(&expected), "{error}");
        }
    };
    for (wave, card) in [
        ("pulse", "PULSE(0 1 0 100n 100n 400n 1u)"),
        ("pwl", "PWL(0 0 0.5u 1 1u 0) R=0"),
        ("pwl", r#"PWL FILE="input.pwl" R=0"#),
        ("exp", "EXP(0 1 1n 1n 3n 1n)"),
        ("sffm", "SFFM(0 1 1meg 0.5 1meg)"),
        ("am", "AM(0 1 0.5 1meg 1meg)"),
    ] {
        for dc in ["", "DC 0 "] {
            d.write(&format!(
                "RC with two drives
V1 a m {dc}{card}
V2 m 0 SIN(0 0.2 1meg)
R1 a b 1k
R2 b 0 1k
C1 b 0 10p
.end"
            ));
            reject(wave);
            if matches!(wave, "pulse" | "pwl") {
                // Sampling the sine offset keeps both drives. V2 alone gives only 0.049975 V.
                let args = [&grid[..], &draw, &["--source", "V2", "--harmonic", "0,1"]].concat();
                let csv = d.compare_mc("hb", &args, "4", success);
                assert_eq!(csv.lines().count(), 9);
                let expected = if wave == "pulse" { 0.204586 } else { 0.112931 };
                for row in csv.lines().skip(1) {
                    let h1 = row.rsplit(',').next().unwrap().parse::<f64>().unwrap();
                    assert!((h1 - expected).abs() < 5e-7, "{row}");
                }
            }
        }
    }
    for (wave, card) in [
        (
            "pulse",
            "type=pulse val0=0 val1=1 rise=100n fall=100n width=400n period=1u",
        ),
        ("pwl", "type=pwl wave=[0 0 0.5u 1 1u 0]"),
        ("pwl", r#"type=pwl file="input.pwl""#),
    ] {
        for dc in ["", "dc=0 "] {
            d.write(&format!(
                "simulator lang=spectre
V1 (a m) vsource {dc}{card}
V2 (m 0) vsource type=sine ampl=0.2 freq=1M
R1 (a b) resistor r=1k
R2 (b 0) resistor r=1k
C1 (b 0) capacitor c=10p"
            ));
            reject(wave);
        }
    }
}

#[test]
fn spectre_hb_sampling_changes_only_the_sine_offset() {
    let d = Deck::new();
    let source = [
        "--source", "bias", "--mean", "1", "--sigma", ".1", "--probe", "v(c)",
    ];
    let flags = [&source[..], &["--harmonic", "0,1"]].concat();
    for (device, resistance, scale) in [
        ("(a 0) vsource", "r1 (a c) resistor r=1", 1.),
        ("(0 c) isource m=2", "r1 (c 0) resistor r=1", 2.),
    ] {
        for bias in ["sinedc=3", "dc=2 sinedc=3"] {
            d.write(&format!(
                "simulator lang=spectre
bias {device} type=sine {bias} ampl=1 freq=1M
aux (b 0) vsource type=sine ampl=0.1 freq=1M
{resistance}
r2 (b c) resistor r=1
r3 (c 0) resistor r=1
h1 hb fund=1M harms=3"
            ));
            let csv = d.mc("hb", &flags);
            for row in csv.lines().skip(1) {
                let f = row.split(',').collect::<Vec<_>>();
                let number = |i: usize| f[i].parse::<f64>().unwrap();
                assert_eq!(f[2], "ok");
                assert!((number(3) - scale * number(1) / 3.).abs() < 1e-12, "{row}");
                assert!((number(8) - (scale + 0.1) / 6.).abs() < 1e-12, "{row}");
            }
        }
    }
    let deck = include_str!("../../../../tests/fixtures/issues/1257/sine.scs");
    d.write(&deck.replace("type=sine ampl=0.1 freq=1M", "dc=0"));
    let single = d.mc("hb", &source);
    for row in single.lines().skip(1) {
        let h1 = row.rsplit(',').next().unwrap().parse::<f64>().unwrap();
        assert!((h1 - 1. / 6.).abs() < 1e-12, "{row}");
    }
    d.write(deck);
    let limits = [
        &source[..],
        &["--spec", "h1_mag < 0.1", "--min-yield", "99"],
    ]
    .concat();
    d.mc_report("hb", &limits, |out| {
        assert_eq!(out.status.code(), Some(1), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    });
}

#[test]
fn spectre_hb_rejects_sampling_a_pulse_with_a_dc_bias() {
    let d = Deck::new();
    d.write(
        "simulator lang=spectre
bias (a 0) vsource type=pulse dc=1 val0=0 val1=1 rise=1n fall=1n width=0.4u period=1u
r (a 0) resistor r=1k
h1 hb fund=1M harms=3",
    );
    let error = d.mc_report(
        "hb",
        &[
            "--source", "bias", "--mean", "1", "--sigma", ".1", "--probe", "v(a)",
        ],
        refused_hb_offset,
    );
    assert!(
        error.contains("cannot sample DC offset of pulse source"),
        "{error}"
    );
}

#[test]
fn sampling_the_only_hb_tone_leaves_just_the_dc_bin() {
    let d = Deck::new();
    d.write("single source\nV1 in 0 SIN(2 3 1k)\nR1 in 0 1k\n.hb fund=1k harmonics=2");
    let csv = d.mc(
        "hb",
        &[
            "--source",
            "V1",
            "--mean",
            "1",
            "--sigma",
            ".1",
            "--probe",
            "v(in)",
            "--harmonic",
            "0,1",
        ],
    );
    for row in csv.lines().skip(1) {
        let f: Vec<_> = row.split(',').collect();
        assert_eq!(f[2], "ok", "{row}");
        assert_eq!(f[1], f[3]);
        // Sampling changes only the DC bin. The 3 V tone remains.
        assert!((f[8].parse::<f64>().unwrap() - 1.5).abs() < 1e-12, "{row}");
    }
}

#[test]
fn sampled_current_keeps_its_multiplier_and_does_not_replace_siblings() {
    let d = Deck::new();
    for (name, deck) in [
        (
            "x1.i1",
            "native
.subckt cell out
I1 0 out DC 4 AC 2 SIN(0 1 1k) m=2
.ends
X1 x cell
X2 y cell
R1 x 0 1
R2 y 0 1
.tran 10u 250u",
        ),
        (
            "a.Supply",
            "simulator lang=spectre
subckt cell (out)
supply (0 out) isource type=sine ampl=1 freq=1k m=2
ends cell
a (x) cell
b (y) cell
rx (x 0) resistor r=1
ry (y 0) resistor r=1
time tran stop=250u step=10u",
        ),
    ] {
        d.write(deck);
        let csv = d.mc(
            "tran",
            &[
                "--source",
                name,
                "--mean",
                "1",
                "--sigma",
                ".1",
                "--probe",
                "v(x),v(y)",
            ],
        );
        for row in csv.lines().skip(1) {
            let f: Vec<_> = row.split(',').collect();
            assert_eq!(f[2], "ok", "{row}");
            let number = |i: usize| f[i].parse::<f64>().unwrap();
            assert!((number(3) - 2. * number(1)).abs() < 1e-12, "{row}");
            assert!((number(4) - 2.).abs() < 1e-12, "{row}");
        }
    }
}

#[test]
fn trial_and_corner_reports_are_bit_exact_at_one_and_twenty_threads() {
    let deck = Deck::new();
    let run = |report, format, threads| {
        let args = &[
            "--analysis",
            "dc",
            "--source",
            "Vsrc",
            "--mean",
            "1",
            "--sigma",
            ".2",
            "--seed",
            "18446744073709551615",
            "--param-seed",
            "73",
            "--runs",
            "43",
            "--probe",
            "v(die),v(out)",
            "--threads",
            threads,
            "--phase-counters",
            "--report",
            report,
        ];
        if format == "json" {
            deck.full("mc", args)
        } else {
            deck.run("mc", args)
        }
    };
    // First parallelize uneven trial ranges, then 21 corners. The same
    // realization of both the source and the process must repeat at each point.
    for grid in [
        "",
        ".step param supply list 1 2 3 4 5 6 7\n.temp -40 27 125",
    ] {
        deck.write(&format!(
            "PVT draws
.param supply=1 z=agauss(0,1,1)
{grid}
Vsrc in 0 0
Vdie die 0 {{z}}
R1 in out {{1000*supply}}
R2 out 0 1k
.end"
        ));
        let points = if grid.is_empty() { 1 } else { 21 };
        let axes = if grid.is_empty() { 0 } else { 2 };
        for report in ["full", "summary"] {
            let csv = run(report, "csv", "1");
            assert_eq!(csv, run(report, "csv", "20"));
            let serial = run(report, "json", "1");
            let parallel = run(report, "json", "20");
            assert_eq!(serial, crate::result::serial_provenance(&parallel));
            let table = crate::table(&parallel);
            let rows = table["rows"].array();
            let stride = if report == "full" { 43 } else { 1 };
            assert_eq!(rows.len(), points * stride);
            for (i, row) in rows.iter().enumerate() {
                let point = i / stride;
                if axes != 0 {
                    assert_eq!(row.at(0), (1 + point / 3) as f64);
                    assert_eq!(row.at(1), [-40., 27., 125.][point % 3]);
                }
                if report == "full" {
                    assert_eq!(row.at(axes), (i % stride) as f64);
                    assert_eq!(row.array()[axes + 2].string(), "ok");
                    for field in [axes + 1, axes + 3] {
                        assert_eq!(
                            row.at(field).to_bits(),
                            rows[i % stride].at(field).to_bits()
                        );
                    }
                } else {
                    // All seven fields, including interpolated quantiles, of
                    // the first two distributions must replay across corners.
                    assert_eq!(row.at(axes), 43.);
                    assert!(row.at(axes + 2) > 0.);
                    assert_eq!(row.at(axes + 6), 1.);
                    for field in axes..axes + 14 {
                        assert_eq!(row.at(field).to_bits(), rows[0].at(field).to_bits());
                    }
                }
            }
        }
    }
}

#[test]
fn summary_counts_partial_yield_and_preserves_negative_zero() {
    let deck = Deck::new();
    deck.write(
        "conditional tap
.param z=agauss(0,1,1)
Vsrc in 0 1
.if z >= 0
Vtap tap 0 2
.endif
.end",
    );
    let run = |report, threads| {
        deck.report(
            "mc",
            &[
                "--analysis",
                "dc",
                "--source",
                "Vsrc",
                "--mean",
                "-0",
                "--sigma",
                "0",
                "--runs",
                "47",
                "--probe",
                "v(tap)",
                "--threads",
                threads,
                "--report",
                report,
            ],
            if report == "summary" {
                failed_report
            } else {
                success
            },
        )
    };
    let rows = run("full", "1");
    assert_eq!(rows, run("full", "20"));
    let mut valid = 0;
    for row in rows.lines().skip(1) {
        let fields: Vec<_> = row.split(',').collect();
        assert_eq!(
            fields[1].parse::<f64>().unwrap().to_bits(),
            (-0_f64).to_bits()
        );
        valid += usize::from(fields[2] == "ok");
    }
    assert!((1..47).contains(&valid));
    let summary = run("summary", "1");
    assert_eq!(summary, run("summary", "20"));
    assert!(summary.contains("v(tap)_finite_fraction"));
    assert!(!summary.contains("yield"));
    let bits: Vec<_> = summary
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|x| x.parse::<f64>().unwrap().to_bits())
        .collect();
    let n = valid as f64;
    assert_eq!(
        bits,
        [
            47.,
            -0.,
            0.,
            -0.,
            -0.,
            -0.,
            1.,
            n,
            2.,
            0.,
            2.,
            2.,
            2.,
            n / 47.,
            47.,
            n,
            0.,
            47. - n,
            n / 47.,
        ]
        .map(f64::to_bits)
    );
}

#[test]
fn scalar_mc_chunks_keep_the_run_zero_sweep_shape() {
    let d = Deck::new();
    let write = |stop| {
        d.write(&format!(
            "sampled levels
.param offset=agauss(0.5,0.2,1)
.step param level 0 {{{stop}}} 1
V1 out 0 {{level}}
.end"
        ))
    };
    write("1+(offset<0.45)");
    // Run 2 requests three points. It must fail against the two-point
    // schedule even when it is the first draw in a chunk.
    let sample = |first, runs| {
        d.report(
            "mc",
            &[
                "--analysis",
                "dc",
                "--probe",
                "v(out)",
                "--seed",
                "2",
                "--firstrun",
                first,
                "--runs",
                runs,
                "--threads",
                "4",
            ],
            failed_report,
        )
    };
    let full = sample("1", "4");
    let chunk = sample("3", "2");
    assert_eq!(
        chunk,
        "level,run,status,v(out)\n0,2,failed,\n0,3,ok,0\n1,2,failed,\n1,3,ok,1\n"
    );
    let subset = |csv: &str, first: u64| {
        csv.lines()
            .skip(1)
            .filter(|row| row.split(',').nth(1).unwrap().parse::<u64>().unwrap() >= first)
            .collect::<Vec<_>>()
            .join("\n")
    };
    assert_eq!(subset(&full, 2), subset(&chunk, 2));

    // Neither the mean nor any draw in this chunk has run zero's shape.
    // Retain every failed row, including the last scheduled coordinate.
    write("1+(offset>0.6)");
    let chunk = sample("2", "3");
    assert_eq!(subset(&sample("1", "4"), 1), subset(&chunk, 1));
    assert_eq!(chunk.lines().count(), 10);
    assert!(chunk.ends_with("2,3,failed,\n"));

    // If both run zero and the mean are invalid, run 2 supplies the
    // schedule even for a chunk beginning with a different valid shape.
    write("1+(offset<0.35)+0*sqrt(0.45-offset)");
    let chunk = sample("7", "1");
    assert_eq!(subset(&sample("1", "7"), 6), subset(&chunk, 6));
    assert_eq!(chunk.lines().count(), 4);
}

#[test]
fn invalid_initial_step_draw_keeps_later_trials_and_indices() {
    let d = Deck::new();
    let deck = "sampled test levels
.param offset=agauss(0.5,0.2,1)
.step param level list 0 {sqrt(0.6-offset)}
V1 out 0 {level}
.end";
    // With the lower limit the mean also fails, so trial two supplies the schedule.
    for (limit, first_ok) in [("0.6", 1), ("0.45", 2)] {
        d.write(&deck.replace("0.6", limit));
        let csv = d.mc_report(
            "dc",
            &["--param-seed", "2", "--probe", "v(out)"],
            failed_report,
        );
        let rows: Vec<_> = csv.lines().skip(1).collect();
        assert_eq!(rows.len(), 16);
        assert_eq!(rows[0], "0,0,failed,");
        assert_eq!(rows[first_ok], format!("0,{first_ok},ok,0"));
        assert!(rows[8].ends_with(",0,failed,"));
        let (level, value) = rows[8 + first_ok]
            .split_once(&format!(",{first_ok},ok,"))
            .unwrap();
        assert!(level.parse::<f64>().unwrap() > 0.);
        assert_eq!(level, value);
    }
}

#[test]
fn issue_1687_process_excludes_local_spice_draws_in_mixed_decks() {
    let d = Deck::new();
    d.write(
        "simulator lang=spectre
parameters p=1
statistics { process { vary p dist=gauss std=0.1 } }
simulator lang=spice
.subckt cell o
.param dr=agauss(0,0.1,1)
R1 vdd o '1k*p'
R2 o 0 '1k*p*(1+dr)'
V1 vdd 0 1
.ends
X1 a cell
X2 b cell
E1 d 0 a b 1
simulator lang=spectre
Vproc (proc 0) vsource dc=p
op1 dc",
    );
    let run = |mode, threads| {
        d.run(
            "mc",
            &[
                "--probe",
                "v(d),v(proc)",
                "--runs",
                "16",
                "--seed",
                "7",
                "--variation",
                mode,
                "--threads",
                threads,
            ],
        )
    };
    for mode in ["process", "mismatch", "all"] {
        let csv = run(mode, "1");
        assert_eq!(csv, run(mode, "4"));
        assert_eq!(csv, run(mode, "8"));
        let mut varied = [false; 2];
        for row in csv.lines().skip(1) {
            let mut fields = row.split(',').skip(1);
            let mut value = || fields.next().unwrap().parse::<f64>().unwrap();
            varied[0] |= value() != 0.;
            varied[1] |= value() != 1.;
        }
        assert_eq!(varied, [mode != "process", mode != "mismatch"], "{csv}");
    }
    let qmc = |threads| {
        d.run(
            "mc",
            &[
                "--method",
                "qmc",
                "--variation",
                "process",
                "--runs",
                "64",
                "--seed",
                "7",
                "--probe",
                "v(d)",
                "--spec",
                "v(d) < 20m",
                "--threads",
                threads,
            ],
        )
    };
    let csv = qmc("1");
    assert_eq!(csv, qmc("4"));
    assert_eq!(csv, qmc("8"));
    let mut lines = csv.lines();
    let failure = lines
        .next()
        .unwrap()
        .split(',')
        .position(|k| k == "p_fail")
        .unwrap();
    assert_eq!(lines.next().unwrap().split(',').nth(failure), Some("0"));
}

const RESONANT_LOOP: &str = "loop with parasitic resonance at 10 MHz
.param k=1000 a=27
E1 a 0 0 fb {k}
R1 a b 1k
C1 b 0 159.155n
E2 c 0 b 0 1
R2 c d 1k
C2 d 0 53.0516p
E3 e 0 d 0 1
R3 e f 1k
C3 f 0 53.0516p
G5 0 h1 d 0 {a/5k}
R5 h1 0 5k
L5 h1 0 795.775n
C5 h1 0 318.31p
E6 out x f 0 1
E7 x 0 h1 0 1
Vp out fb 0
Rl fb 0 1k
.stb Vp dec 4000 100k 100meg
.end";

#[test]
fn issue_1688_mc_grades_lowest_gain_margin_and_its_frequency() {
    let d = Deck::new();
    d.write(RESONANT_LOOP);
    let grade = |threads| {
        d.report(
            "mc",
            &[
                "--analysis",
                "stb",
                "--runs",
                "2",
                "--threads",
                threads,
                "--probe",
                "gain_margin_db",
                "--spec",
                "gain_margin_db > 10",
                "--min-yield",
                "90",
            ],
            |out| {
                assert_eq!(out.status.code(), Some(1), "{out:?}");
                String::from_utf8(out.stdout).unwrap()
            },
        )
    };
    let csv = grade("1");
    assert_eq!(csv, grade("4"));
    assert_eq!(csv, grade("8"));
    let hz = d.run(
        "mc",
        &[
            "--analysis",
            "stb",
            "--runs",
            "1",
            "--probe",
            "phase_crossing_hz",
        ],
    );
    let f = hz
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .next_back()
        .unwrap()
        .parse::<f64>()
        .unwrap();
    assert!((f - 10.01e6).abs() < 1e4, "{hz}");
}

#[test]
fn issue_1688_design_uses_limiting_crossings_and_their_derivatives() {
    let d = Deck::new();
    let design = |param, probes, threads| {
        d.run(
            "sens",
            &[
                "--design",
                param,
                "--analysis",
                "stb",
                "--probe",
                probes,
                "--threads",
                threads,
            ],
        )
        .replace(&format!(r#""threads":{threads}"#), r#""threads":1"#)
    };
    d.write(RESONANT_LOOP);
    let gm = design("k", "gm", "1");
    assert_eq!(gm, design("k", "gm", "4"));
    assert_eq!(gm, design("k", "gm", "8"));
    assert!(
        (json::parse(&gm)["payload"]["values"].at(0) - 2.53).abs() < 0.02,
        "{gm}"
    );
    let deck = include_str!("../../../../tests/fixtures/issues/934/loop.sp")
        .replace("0 fb 1000", "0 q 1000\nVp fb q 0")
        .replace("R2 b c 1k", ".param r2=1k\nR2 b c {r2}")
        .replace(".end", ".stb Vp dec 100 1 1meg\n.end");
    d.write(&deck);
    let raw = design("r2", "ugbw;pm", "1");
    assert_eq!(raw, design("r2", "ugbw;pm", "4"));
    assert_eq!(raw, design("r2", "ugbw;pm", "8"));
    let report = &json::parse(&raw)["payload"];
    assert!((report["values"].at(0) - 9761.).abs() < 2., "{raw}");
    assert!((report["values"].at(1) + 53.32).abs() < 0.02, "{raw}");
    let shifted = [999.9, 1000.1].map(|r| {
        d.write(&deck.replace("r2=1k", &format!("r2={r}")));
        json::parse(&design("r2", "ugbw;pm", "1"))
    });
    for i in 0..2 {
        let fd =
            (shifted[1]["payload"]["values"].at(i) - shifted[0]["payload"]["values"].at(i)) / 0.2;
        let adjoint = report["parameters"].array()[0]["derivatives"].at(i);
        assert!((adjoint / fd - 1.).abs() < 1e-4, "{adjoint} vs {fd}");
    }
}
