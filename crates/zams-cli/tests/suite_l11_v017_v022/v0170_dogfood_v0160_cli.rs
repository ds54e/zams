//! Post-release CLI regressions using the public executable and on-disk formats.
#![forbid(unsafe_code)]
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;
#[path = "../support/xezim.rs"]
mod xezim;

use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

struct Case(PathBuf);

impl Case {
    fn new(deck: &str) -> Self {
        let case = Self(test_dir::create("v0170-cli"));
        case.write("dut.sp", deck);
        case
    }

    fn write(&self, file: &str, text: &str) {
        fs::write(self.0.join(file), text).unwrap();
    }

    fn read(&self, file: &str) -> String {
        fs::read_to_string(self.0.join(file)).unwrap()
    }

    fn run(&self, args: &[&str], code: i32) -> Output {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(code), "{args:?} {output:?}");
        output
    }

    fn ok(&self, args: &[&str]) -> String {
        String::from_utf8(self.run(args, 0).stdout).unwrap()
    }

    // Compare the full precision output and any exported samples byte for byte.
    fn at_one_and_four_threads(&self, args: &[&str], file: Option<&str>) -> String {
        let run = |threads: &str| {
            let out = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&self.0)
                .env("RAYON_NUM_THREADS", threads)
                .args(args)
                .args(["--threads", threads])
                .output()
                .unwrap();
            assert!(out.status.success(), "{args:?} {out:?}");
            (
                out.stdout,
                file.map(|name| fs::read(self.0.join(name)).unwrap()),
            )
        };
        let one = run("1");
        if let Some(name) = file {
            fs::remove_file(self.0.join(name)).unwrap();
        }
        assert_eq!(one, run("4"));
        String::from_utf8(one.0).unwrap()
    }

    fn record(&self) {
        self.ok(&["sim", "--netlist", "dut.sp", "--wave-out", "trace.zwf"]);
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn astra_01_data_rows_belong_only_to_their_analysis() {
    let c = Case::new(
        "Load table
.param r=1k
Vin in 0 1
R1 in out 1k
R2 out 0 {r}
.data loads r
1k
3k
.enddata
.op
.dc Vin 0 2 1 sweep data=loads
.meas dc last find v(out) at=2
.end",
    );
    let report = json::parse(&c.ok(&["dut.sp", "--json"]));
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 3);
    assert_eq!(runs[0]["analysis"].string(), "op");
    for (run, last) in runs[1..].iter().zip([1., 1.5]) {
        assert_eq!(run["analysis"].string(), "dc");
        assert_eq!(run["points"].number(), 3.);
        assert_eq!(run["measurements"]["last"].number(), last);
    }
}

#[test]
fn periodic_tables_keep_constant_supply_and_following_transient() {
    let c = Case::new("");
    let deck = include_str!("../fixtures/issues/1029/amp.scs");
    for analysis in ["hb", "pss"] {
        c.write("amp.scs", &deck.replace("h1 hb", &format!("h1 {analysis}")));
        let report = json::parse(&c.ok(&["amp.scs", "--json"]));
        let runs = report["runs"].array();
        assert_eq!(runs.len(), 2);
        assert_eq!(runs[0]["analysis"].string(), analysis);
        assert_eq!(runs[1]["analysis"].string(), "tran");
        assert!(runs[1]["points"].number() > 1.);
        let rows = runs[0]["table"]["rows"].array();
        let bins = |name: &str| {
            rows.iter()
                .map(|r| r.array())
                .filter(|r| r[0].string() == name)
                .collect::<Vec<_>>()
        };
        let rail = bins("v(vdd)");
        assert_eq!(rail.len(), 5);
        for (h, row) in rail.iter().enumerate() {
            assert_eq!(row[2].number(), h as f64);
            assert_eq!(row[4].number(), if h == 0 { 3. } else { 0. });
            assert!(matches!(row[6], json::Json::Null));
        }
        let out = bins("v(out)");
        assert!((out[0][4].number() - 2.3 / 1.1).abs() < 1e-12);
        assert!((out[1][4].number() - 1e-3 / 1.1).abs() < 1e-12);
    }
}

#[test]
fn astra_02_period_restart_is_a_jump() {
    let c = Case::new(
        "Pulse restart
V1 x 0 PULSE(0 1 0 1n 1n 4n 2n)
R1 x 0 1k
.tran 0.5n 5n
.meas tran before FIND v(x) AT=1.9n
.meas tran tdown WHEN v(x)=0.5 FALL=1
.end",
    );
    let report = json::parse(&c.ok(&["dut.sp", "--json"]));
    let m = &report["runs"].array()[0]["measurements"];
    assert_eq!(m["before"].number(), 1.);
    assert_eq!(m["tdown"].number(), 2e-9);
}

#[test]
fn pulse_restart_find_and_print_agree_across_cycles_and_delays() {
    for (delay, first_fall) in [(0, 2e-9), (3, 2.3e-9), (5, 2.5e-9), (7, 2.7e-9)] {
        // Parse decimal AT times independently of the solver's cycle arithmetic.
        let restarts = [2, 4, 6, 8, 10, 12].map(|ns| format!("{ns}.{delay}"));
        let finds = restarts
            .iter()
            .enumerate()
            .map(|(i, at)| format!(".meas tran reset{i} FIND v(x) AT={at}n\n"))
            .collect::<String>();
        for tran in [format!("0.5n 13n 0.{delay}n"), format!("0.1n 12.{delay}n")] {
            let c = Case::new(&format!(
                "Pulse restart
V1 x 0 PULSE(0 1 0.{delay}n 1n 1n 4n 2n)
R1 x 0 1k
.tran {tran}
.print tran v(x)
.meas tran before FIND v(x) AT=1.9n
.meas tran tdown WHEN v(x)=0.5 FALL=1
{finds}.end"
            ));
            let report = json::parse(&c.ok(&["dut.sp", "--json"]));
            let m = &report["runs"].array()[0]["measurements"];
            assert_eq!(m["before"].number(), 1.);
            assert_eq!(m["tdown"].number(), first_fall);
            let csv = c.ok(&["sim", "--netlist", "dut.sp"]);
            let mut rows = csv.lines().skip(1).map(|row| {
                let (time, value) = row.split_once(',').unwrap();
                (time.parse::<f64>().unwrap(), value.parse::<f64>().unwrap())
            });
            for (i, at) in restarts.iter().enumerate() {
                let t = format!("{at}e-9").parse::<f64>().unwrap();
                let (_, printed) = rows.find(|(time, _)| (time - t).abs() < 1e-21).unwrap();
                assert_eq!(
                    m[&format!("reset{i}")].number(),
                    0.,
                    "FIND at {at}n, .tran {tran}"
                );
                assert_eq!(printed, 0., ".print at {at}n, .tran {tran}");
            }
        }
    }
}

#[test]
fn astra_03_live_checks_each_active_dc() {
    let c = Case::new(
        "Two DC sweeps
V1 x 0 0
R1 x 0 1k
.dc Vmissing 0 2 1
.dc V1 3 4 1
.end",
    );
    let out = c.run(&["why", "dut.sp", "--live", "--json"], 4);
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    assert_eq!(report["summary"]["status"].string(), "fail");
    let cause = &report["summary"]["causes"].array()[0];
    assert_eq!(cause["category"].string(), "missing_source");
    assert_eq!(cause["location"]["line"].number(), 4.);
    c.write(
        "dut.sp",
        &c.read("dut.sp")
            .replace(".dc Vmissing 0 2 1", ".if 0\n.dc Vmissing 0 2 1\n.endif"),
    );
    c.ok(&["why", "dut.sp", "--live", "--json"]);
}

#[test]
fn astra_03_live_checks_nested_dc_before_later_source_sweep() {
    let c = Case::new(
        "Nested DC sweep
V1 x 0 0
R1 x 0 1k
.dc Vmissing 0 2 1 temp 25 75 25
.dc V1 3 4 1
.end",
    );
    let out = c.run(&["why", "dut.sp", "--live", "--json"], 4);
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let cause = &report["summary"]["causes"].array()[0];
    assert_eq!(cause["category"].string(), "missing_source");
    assert_eq!(cause["location"]["line"].number(), 4.);
    assert!(cause["summary"].string().contains("vmissing"));
}

#[test]
fn astra_03_live_checks_interior_temperature_before_later_source_sweep() {
    let c = Case::new(
        "Temperature-dependent conflict
V1 x 0 1
R1 x 0 1k
.if temper == 50
Vhot x 0 2
.endif
.dc temp 25 75 25
.dc V1 3 4 1
.end",
    );
    let out = c.run(&["why", "dut.sp", "--live", "--json"], 4);
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let cause = &report["summary"]["causes"].array()[0];
    assert_eq!(cause["category"].string(), "voltage_conflict");
    assert!(cause["summary"].string().contains("temp=50"));
}

#[test]
fn astra_04_mc_initial_stamp_failures_keep_rows_and_fail() {
    let c = Case::new(
        "Undefined behavioral output
V1 x 0 1
B1 y 0 V=1/(v(x)-1)
.end",
    );
    for report in ["full", "summary"] {
        let out = c.run(
            &[
                "mc",
                "--netlist",
                "dut.sp",
                "--analysis",
                "dc",
                "--runs",
                "2",
                "--probe",
                "v(y)",
                "--json",
                "--report",
                report,
            ],
            4,
        );
        let rows = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert!(String::from_utf8_lossy(&out.stderr).contains("MC solver failures: 2"));
        if report == "full" {
            let rows = &rows["runs"].array()[0]["table"];
            assert_eq!(rows["rows"].array().len(), 2);
            for row in rows["rows"].array() {
                assert_eq!(row.array()[1].string(), "failed");
                assert!(matches!(row.array()[2], json::Json::Null));
            }
        }
    }
}

#[test]
fn astra_05_temperature_measurement_uses_the_curve_once() {
    let c = Case::new(
        "Temperature sweep
Vt x 0 'temper'
R1 x 0 1k
.dc temp 25 75 25
.meas dc at50 FIND v(x) AT=50
.end",
    );
    let out = c.run(&["dc", "--netlist", "dut.sp", "--probe", "v(x)"], 0);
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        "temp,v(x)\n25,25\n50,50\n75,75\n"
    );
    let err = String::from_utf8(out.stderr).unwrap();
    assert_eq!(err.matches("at50").count(), 1, "{err}");
    let report = json::parse(&c.ok(&["dc", "--netlist", "dut.sp", "--probe", "v(x)", "--json"]));
    assert_eq!(
        report["runs"].array()[0]["measurements"]["at50"].number(),
        50.
    );
}

#[test]
fn astra_06_resistance_is_an_inner_curve_for_mc_and_campaigns() {
    let c = Case::new(
        "Resistance sweep
Vin in 0 1
R1 in out 1k
R2 out 0 1k
.dc R1 1k 3k 1k
.meas dc first find v(out) at=1k
.end",
    );
    c.ok(&["why", "dut.sp", "--live", "--json"]);
    let args = [
        "mc",
        "--netlist",
        "dut.sp",
        "--analysis",
        "dc",
        "--runs",
        "1",
        "--seed",
        "1",
        "--probe",
        "v(out)",
    ];
    let csv = c.ok(&args);
    assert_eq!(csv, "run,status,v(out),first\n0,ok,0.25,0.5\n");
    c.ok(&[&["study"][..], &args, &["--campaign", "results"]].concat());
    let report = json::parse(&c.read("results/report.json"));
    let points = report["points"].array();
    assert_eq!(points.len(), 1);
    let metrics = points[0]["metrics"].array();
    assert_eq!(metrics[0]["mean"].number(), 0.25);
    assert_eq!(metrics[1]["mean"].number(), 0.5);
}

#[test]
fn astra_07_absent_alter_coordinate_round_trips_but_missing_probe_fails() {
    let c = Case::new(
        "Stepped alternate
.param k=1
V1 x 0 {k}
R1 x 0 1k
.tran 1n 2n
.alter
.step param k list 2 3
.end",
    );
    let csv = c.ok(&["sim", "--netlist", "dut.sp", "--probe", "v(x)"]);
    assert!(csv.contains("0,,"));
    c.write("golden.csv", &csv);
    let args = [
        "check",
        "--netlist",
        "dut.sp",
        "--probe",
        "v(x)",
        "--golden-csv",
        "golden.csv",
        "--json",
    ];
    let report = json::parse(&c.ok(&args));
    let result = &report["summary"]["cases"].array()[0];
    assert_eq!(result["status"].string(), "PASS");
    assert_eq!(result["max_abs_error"].number(), 0.);
    c.write(
        "golden.csv",
        &csv.replacen(",1.00000000000000000e0\n", ",\n", 1),
    );
    c.run(&args, 5);
    c.write("golden.csv", &csv.replacen("0,,", "0,0,", 1));
    c.run(&args, 5);
}

#[test]
fn astra_08_spectre_conflict_lists_original_ic_and_driver() {
    let c = Case::new("");
    c.write(
        "ic.scs",
        "simulator lang=spectre
// first
// second
V1 (x 0) vsource dc=1
R1 (x 0) resistor r=1k

ic x=2
tr tran stop=5n step=1n",
    );
    let out = c.run(&["why", "ic.scs", "--live", "--json"], 4);
    let text = String::from_utf8(out.stdout).unwrap();
    assert!(!text.contains("translated-spectre"), "{text}");
    let report = json::parse(&text);
    let causes = report["summary"]["causes"].array();
    assert_eq!(causes.len(), 2);
    for (cause, line) in causes.iter().zip([7., 4.]) {
        assert!(cause["location"]["file"].string().ends_with("ic.scs"));
        assert_eq!(cause["location"]["line"].number(), line);
    }
}

#[test]
fn neon_01_control_keeps_all_sweep_measurements_plots_and_rows() {
    for (step, alter) in [
        (".step param rbot list 1k 3k", ""),
        ("", ".alter\n.param rbot=3k"),
    ] {
        let c = Case::new(&format!(
            "Control sweep
.param rbot=1k
V1 in 0 1
R1 in out 1k
R2 out 0 {{rbot}}
{step}
.tran 1n 5n
.save v(out)
.control
run
meas tran v2 FIND v(out) AT=2n
write out.raw v(out)
wrdata out.dat v(out)
.endc
{alter}
.end"
        ));
        let report = json::parse(&c.ok(&["dut.sp", "--json"]));
        let runs = report["runs"].array();
        assert_eq!(runs.len(), 2);
        let raw = fs::read(c.0.join("out.raw")).unwrap();
        let raw = String::from_utf8_lossy(&raw);
        assert_eq!(raw.matches("Plotname:").count(), 2, "{raw}");
        let data = c.read("out.dat");
        let values: Vec<_> = data
            .lines()
            .map(|s| s.split_whitespace().last().unwrap().parse::<f64>().unwrap())
            .collect();
        assert_eq!(values.len(), 12);
        for (i, expected) in [0.5, 0.75].into_iter().enumerate() {
            assert_eq!(runs[i]["measurements"]["v2"].number(), expected);
            assert!(raw.contains(&format!("Zams run {i}")));
            assert_eq!(values[6 * i..6 * i + 6], [expected; 6]);
        }
    }
}

#[test]
fn neon_01_control_let_vectors_follow_each_step_and_alter_plot() {
    for (step, alter) in [
        (".step param level list 1 3", ""),
        ("", ".alter\n.param level=3"),
    ] {
        let c = Case::new(&format!(
            "Derived vectors
.param level=1
V1 out 0 {{level}}
R1 out 0 1k
{step}
.tran 1n 2n
.save v(out)
.control
run
let p=v(out)*2
wrdata out.dat p
set filetype=ascii
write out.raw p
.endc
{alter}
.end"
        ));
        c.ok(&["dut.sp", "--json"]);
        let data = c.read("out.dat");
        let values: Vec<_> = data
            .lines()
            .map(|line| {
                line.split_whitespace()
                    .nth(1)
                    .unwrap()
                    .parse::<f64>()
                    .unwrap()
            })
            .collect();
        assert_eq!(values, [2., 2., 2., 6., 6., 6.]);
        let raw = c.read("out.raw");
        let plots: Vec<_> = raw.split("Plotname:").skip(1).collect();
        assert_eq!(plots.len(), 2, "{raw}");
        for (plot, expected) in plots.iter().zip([2., 6.]) {
            assert!(plot.contains("\t1\tp\tnotype"), "{plot}");
            let (_, rows) = plot.split_once("Values:\n").unwrap();
            let values: Vec<_> = rows
                .lines()
                .filter_map(|line| line.strip_prefix('\t'))
                .map(|v| v.parse::<f64>().unwrap())
                .collect();
            assert_eq!(values, [expected; 3]);
        }
    }
}

#[test]
fn neon_01_control_expands_local_values_per_plot_and_updates_shared_values_once() {
    let c = Case::new(
        "Plot selection
V1 out 0 1
R1 out 0 1k
.step V1 list 1 3
.tran 1n 2n
.control
let count=0
run
let count=count+1
let tran1.extra=count
let tran1.extra=tran1.extra+1
let val=v(out)[0]
let p=$&val*2
setplot tran1
let p=p+extra
echo $&count $&extra $&p $&tran2.p > check.txt
.endc
.end",
    );
    c.ok(&["dut.sp", "--json"]);
    assert_eq!(c.read("check.txt").trim(), "1 2 4 6");
}

#[test]
fn neon_02_norton_constructor_arity_is_checked_before_backend_launch() {
    let c = Case::new("Norton load\nVdd vdd 0 1.2\nR0 pad 0 1k\n.tran 1p 10p\n.end");
    // Xezim must pass discovery and its RTL probe before any design is
    // inspected. Both peers must report the frontend error before compiling.
    let mut peers = vec![("icarus", PathBuf::from("./absent-runner"))];
    peers.extend(xezim::binary().map(|bin| ("xezim", bin)));
    c.write(
        "pins.json",
        r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","node":"pad"}]}},"observe":{"probes":["pad"]}}"#,
    );
    for (name, args) in [
        ("norton_isrc", "1, 1e-3, 1000.0"),
        ("norton_thv", "1, f(a,b), 1000.0, 0"),
    ] {
        c.write(
            "dut.sv",
            &format!(
                "\x60timescale 1ps/1fs
import zams_norton_pkg::*;
module dut(inout norton_net pad);
assign pad = {name}({args});
endmodule"
            ),
        );
        for (backend, bin) in &peers {
            let out = c.run(
                &[
                    "cosim",
                    "dut.sp",
                    "dut.sv",
                    "--top",
                    "dut",
                    "--connect",
                    "pins.json",
                    "--digital-backend",
                    backend,
                    "--digital-bin",
                    bin.to_str().unwrap(),
                    "--probe",
                    "v(pad)",
                    "--no-wave",
                ],
                3,
            );
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                err.contains(&format!("COSIM-UDN-DRIVER: {name} expects"))
                    && err.contains("arguments"),
                "{err}"
            );
        }
    }
}

#[test]
fn neon_03_direct_transient_source_steps_fail_closed() {
    for source in ["V1", "I1"] {
        for wave in [
            "PULSE(0 1 0 1n 1n 5n 10n)",
            "SIN(0 1 1meg)",
            "PWL(0 0 1n 1)",
            "EXP(0 1 1n 1n 3n 1n)",
            "SFFM(0 1 100meg 0.5 10meg)",
            "AM(0 1 0.5 10meg 100meg)",
            "PWL FILE=wave.txt",
        ] {
            let c = Case::new(&format!(
                "Waveform step
{source} x 0 {wave}
R1 x 0 1k
.step {source} 1 3 1
.tran 1n 5n
.end"
            ));
            c.write("wave.txt", "0 1\n2n 3\n");
            let out = c.run(&["dut.sp", "--json"], 3);
            let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
            assert!(report["runs"].array().is_empty(), "{out:?}");
            let message = report["diagnostics"].array()[0]["message"].string();
            assert!(
                message.contains("waveform") && message.contains(".step param"),
                "{out:?}"
            );
            let compat = c.run(&["compat", "dut.sp", "--json"], 3);
            let report = json::parse(std::str::from_utf8(&compat.stdout).unwrap());
            assert_eq!(report["summary"]["status"].string(), "unsupported");
        }
    }
    let c = Case::new(
        "Stepped amplitude
.param amp=1
V1 x 0 PULSE(0 {amp} 0 1n 1n 5n 10n)
R1 x 0 1k
.step param amp list 1 3
.tran 1n 5n
.meas tran high FIND v(x) AT=3n
.end",
    );
    let report = json::parse(&c.ok(&["dut.sp", "--json"]));
    let runs = report["runs"].array();
    assert_eq!(runs[0]["measurements"]["high"].number(), 1.);
    assert_eq!(runs[1]["measurements"]["high"].number(), 3.);
    c.write("wave.txt", "0 1\n2n 3\n");
    c.write(
        "dut.sp",
        "File bias\nV1 x 0 PWL FILE=wave.txt\nR1 x 0 1k\n.step V1 list 1 2\n.tran 1n 2n\n.end",
    );
    let out = c.run(&["sim", "--netlist", "dut.sp", "--probe", "v(x)"], 3);
    assert!(out.stdout.is_empty());
    assert!(String::from_utf8_lossy(&out.stderr).contains("cannot .step waveform"));
}

#[test]
fn neon_04_single_recorded_differential_column_uses_midpoint() {
    for probes in ["v(a,b)", "v(a) v(b) v(a,b)"] {
        let c = Case::new(&format!(
            "Unipolar recorded differential voltage
Va a 0 PULSE(1.2 2.0 0 10n 10n 90n 200n)
Vb b 0 1.0
Ra a 0 1k
Rb b 0 1k
.tran 10n 2u
.print tran {probes}
.end"
        ));
        c.record();
        let eye = json::parse(&c.ok(&[
            "wave",
            "eye",
            "trace.zwf",
            "--probe",
            "v(a,b)",
            "--ui",
            "100n",
        ]));
        assert_eq!(eye["threshold"].number(), 0.6);
        assert_eq!(eye["crossings"].number(), 20.);
        assert_eq!(eye["eye_height"].number(), 0.8);
    }
}

#[test]
fn neon_05_corrupted_block_publishes_no_stdout() {
    let c = Case::new(
        "Minimal divider
V1 a 0 PWL(0 0 1u 2)
R1 a b 1k
R2 b 0 1k
.tran 200n 1u
.print tran v(b)
.end",
    );
    c.record();
    let file = c.0.join("trace.zwf");
    let mut bytes = fs::read(&file).unwrap();
    let mid = bytes.len() / 2;
    bytes[mid] ^= 255;
    fs::write(file, bytes).unwrap();
    for args in [
        &["query", "trace.zwf", "--probe", "v(b)", "--json"][..],
        &["query", "trace.zwf", "--probe", "v(b)", "--format", "csv"],
        &["query", "trace.zwf", "--probe", "v(b)"],
        &["export", "trace.zwf", "--format", "csv"],
    ] {
        let out = c.run(&[&["wave"], args].concat(), 3);
        assert!(String::from_utf8_lossy(&out.stderr).contains("invalid XWF2"));
        if args.contains(&"--json") {
            let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
            assert_eq!(doc["exit_code"].number(), 3.);
            assert!(doc["runs"].array().is_empty());
        } else {
            assert!(out.stdout.is_empty(), "{out:?}");
        }
    }
}

#[test]
fn neon_06_direct_nested_csv_matches_dc_outer_first() {
    let c = Case::new(
        "Nested DC sweep
V1 a 0 1
V2 b 0 1
R1 a out 1k
R2 b out 1k
.dc V1 0 2 1 V2 0 4 2
.print dc v(out)
.end",
    );
    c.ok(&["dut.sp", "-o", "out.csv"]);
    let csv = c.read("out.csv");
    assert!(
        csv.starts_with("outer_value,inner_value,v(out)\n0,0,0\n0,1,0.5\n"),
        "{csv}"
    );
    assert_eq!(
        csv,
        c.ok(&["dc", "--netlist", "dut.sp", "--probe", "v(out)"])
    );
}

#[test]
fn neon_07_spectre_trailing_directives_apply_to_all_epochs() {
    let c = Case::new("");
    c.write(
        "dut.scs",
        "simulator lang=spectre
parameters rval=1k
V1 (in 0) vsource dc=1
R1 (in out) resistor r=1k
R2 (out 0) resistor r=rval
dc1 dc
a1 alter param=rval value=3k
dc2 dc
save out
ic in=1
nodeset out=0.5
opts options temp=27",
    );
    c.ok(&["dut.scs", "-o", "out.csv"]);
    assert_eq!(c.read("out.csv"), "alter,v(out)\n0,0.5\n1,0.75\n");
    c.ok(&["compat", "dut.scs", "--json"]);
}

#[test]
fn neon_08_control_write_errors_exit_five_in_direct_and_batch_modes() {
    for command in ["write", "wrdata"] {
        let c = Case::new(&format!(
            "Missing directory
V1 x 0 1
R1 x 0 1k
.tran 1n 5n
.control
run
{command} missing/out.raw v(x)
.endc
.end"
        ));
        for args in [&["dut.sp"][..], &["-b", "dut.sp"]] {
            let out = c.run(args, 6);
            assert!(String::from_utf8_lossy(&out.stderr).contains("missing/out.raw"));
        }
    }
}

#[test]
fn issue_1901_tf_open_port_survives_print_write_and_let() {
    let deck = "Common source
Vdd dd 0 3
Vin g 0 1
Rd dd d 10k
M1 d g 0 0 nm W=10u L=1u
.model nm nmos level=1 vto=0.7 kp=100u lambda=0.02
.control
tf v(d) vin
print all
print rin
let r=rin
print r
set filetype=ascii
write tf.raw
echo continued
.endc
.end";
    let c = Case::new(deck);
    let text = c.at_one_and_four_threads(&["dut.sp"], Some("tf.raw"));
    assert_eq!(text.lines().filter(|s| *s == "rin = inf").count(), 2);
    assert!(text.contains("r = inf\ncontinued\n"), "{text}");
    let raw = c.read("tf.raw");
    let (header, row) = raw.split_once("Values:\n").unwrap();
    assert!(
        header.contains("\t1\trin\tnotype") && header.contains("\t3\tr\tnotype"),
        "{raw}"
    );
    let values: Vec<f64> = row
        .split_whitespace()
        .skip(1)
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(values.len(), 4);
    assert!(values[0].is_finite() && values[2].is_finite());
    assert_eq!([values[1], values[3]], [f64::INFINITY; 2]);

    for command in ["let bad=rin-rin", "print gain/0", "write bad.raw gain/0"] {
        c.write("bad.sp", &deck.replace("print all", command));
        let bad = c.run(&["bad.sp"], 3);
        assert!(String::from_utf8_lossy(&bad.stderr).contains("non-finite control expression"));
        assert!(!c.0.join("bad.raw").exists());
    }
}

#[test]
fn issue_1902_control_set_accepts_literal_assignments_and_validates_options() {
    let deck = "User variables
V1 in 0 1
R1 in out 1k
R2 out 0 1k
.control
set k = 3
set corner = corner_tt
op
echo k=$k corner=$corner
let scaled=$k*v(out)
set k=4
set result = $&scaled
echo k=$k scaled=$result
.endc
.end";
    let c = Case::new(deck);
    c.ok(&["compat", "dut.sp"]);
    let text = c.at_one_and_four_threads(&["dut.sp"], None);
    assert!(
        text.contains("k=3 corner=corner_tt\nk=4 scaled=1.5\n"),
        "{text}"
    );
    for bad in [
        "set k =",
        "set k",
        "set k=3 filetype=bad",
        "set units=bad",
        "option k=3",
    ] {
        c.write("bad.sp", &deck.replace("set k = 3", bad));
        let out = c.run(&["bad.sp"], 3);
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(bad),
            "{out:?}"
        );
    }
}

#[test]
fn issue_1908_compat_uses_saved_device_and_branch_aliases() {
    let circuit = "Hierarchical probes
.model nm nmos(level=1 vto=0.5 kp=100u)
V1 g 0 1.5
X1 g cell
.subckt cell g
M1 d g 0 0 nm w=10u l=1u
Vd d 0 1
.ends";
    let c = Case::new(&format!("{circuit}\n.save @m.x1.m1[id]\n.op\n.end"));
    c.ok(&["compat", "dut.sp"]);
    c.at_one_and_four_threads(&["dut.sp", "-o", "id.csv"], Some("id.csv"));
    let csv = c.read("id.csv");
    let id: f64 = csv.lines().nth(1).unwrap().parse().unwrap();
    assert!((id - 0.0005).abs() < 2e-12);

    let script = format!(
        "{circuit}
.control
op
let a=i(v.x1.vd)
wrdata currents.txt op1.i(v.x1.vd) v.x1.vd#branch a
.endc
.end"
    );
    c.write("dut.sp", &script);
    c.ok(&["compat", "dut.sp"]);
    assert!(!c.0.join("currents.txt").exists());
    c.at_one_and_four_threads(&["dut.sp"], Some("currents.txt"));
    let data = c.read("currents.txt");
    let values: Vec<f64> = data
        .split_whitespace()
        .skip(1)
        .step_by(2)
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(values, [-id; 3]);
    for bad in [
        format!("{circuit}\n.save @q.x1.m1[id]\n.op\n.end"),
        script.replace("a=i(v.x1.vd)", "a=i(i.x1.vd)"),
        script.replace(".control", ".save v(g)\n.control"),
    ] {
        c.write("bad.sp", &bad);
        c.run(&["compat", "bad.sp"], 3);
    }
}

#[test]
fn issue_1909_op_alter_aligns_added_and_removed_signals_by_name() {
    let deck = "Independent load cases
V1 in 0 2
R1 in out 1k
R2 out 0 3k
.op
.alter
Rb out x 1k
R3 x 0 1k
.alter
V2 y 0 1
R3 y 0 1k
.end";
    let c = Case::new(deck);
    c.ok(&["dut.sp", "-o", "direct.csv"]);
    let csv = c.at_one_and_four_threads(&["op", "dut.sp"], None);
    assert_eq!(csv, c.read("direct.csv"));
    assert!(csv.starts_with("alter,v(in),v(out),i(v1),v(x),v(y),i(v2)\n0,2,1.5,-0.0005,,,\n"));
    c.ok(&["op", "dut.sp", "-o", "op.csv"]);
    assert_eq!(csv, c.read("op.csv"));

    let doc = json::parse(&c.ok(&["op", "dut.sp", "--json"]));
    let table = &doc["runs"].array()[0]["table"];
    let rows = table["rows"].array();
    assert_eq!(rows.len(), 3);
    assert!((rows[1].at(2) - 12. / 11.).abs() < 1e-14);
    assert!((rows[1].at(4) - 6. / 11.).abs() < 1e-14);
    assert_eq!(rows[2].at(6), -0.001);
    for (row, line) in rows.iter().zip(csv.lines().skip(1)) {
        assert_eq!(row.array().len(), 7);
        for (value, field) in row.array().iter().zip(line.split(',')) {
            if field.is_empty() {
                assert!(matches!(value, json::Json::Null));
            } else {
                assert_eq!(
                    value.number().to_bits(),
                    field.parse::<f64>().unwrap().to_bits()
                );
            }
        }
    }

    c.write("dut.sp", &deck.replace(".op", ".op\n.save v(out)"));
    assert_eq!(
        c.ok(&["op", "dut.sp"]),
        "alter,v(out)\n0,1.5\n1,1.090909090909091\n2,1.5\n"
    );
    c.write(
        "dut.sp",
        "Ground only\nR1 0 0 1k\n.op\n.alter\nV2 y 0 1\n.end",
    );
    assert_eq!(c.ok(&["op", "dut.sp"]), "alter,v(y),i(v2)\n0,,\n1,1,0\n");
}
