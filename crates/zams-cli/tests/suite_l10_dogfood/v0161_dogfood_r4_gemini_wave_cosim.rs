//! Gemini Neon round 4. Exercise the public CLI and read back the published files.
#![forbid(unsafe_code)]
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
};

struct Case(PathBuf);

impl Case {
    fn new(deck: &str) -> Self {
        let c = Self(test_dir::create("gemini-r4"));
        c.write("case.sp", deck);
        c
    }
    fn write(&self, name: &str, text: &str) {
        fs::write(self.0.join(name), text).unwrap();
    }
    fn read(&self, name: &str) -> String {
        fs::read_to_string(self.0.join(name)).unwrap()
    }
    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap()
    }
    fn ok(&self, args: &[&str]) -> String {
        let out = self.run(args);
        assert!(out.status.success(), "{args:?}: {out:?}");
        String::from_utf8(out.stdout).unwrap()
    }
    fn cosim<'a>(extra: &[&'a str]) -> Vec<&'a str> {
        let mut args = vec![
            "cosim",
            "case.sp",
            "dut.sv",
            "--top",
            "dut",
            "--connect",
            "pins.json",
            "--digital-backend",
            "icarus",
        ];
        args.extend_from_slice(extra);
        args
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn close(value: f64, expected: f64) {
    assert!(
        (value - expected).abs() <= expected.abs() * 1e-8,
        "{value} != {expected}"
    );
}

#[test]
fn fixed_eye_centers_crossings_across_the_ui_cut() {
    let c = Case::new(
        r#"Eye jitter bug
Vp p 0 PWL(0 0 1.48n 0 1.50n 1 3.50n 1 3.52n 0 4.48n 0 4.50n 1 5.50n 1 5.52n 0 7.48n 0 7.50n 1 9.50n 1 9.52n 0 10.48n 0 10.50n 1 11.50n 1 11.52n 0 13.48n 0 13.50n 1 15.50n 1 15.52n 0 16n 0)
Rp p 0 1k
.tran 10p 16n
.end
"#,
    );
    c.ok(&["case.sp", "-o", "eye.zwf"]);
    for phase in ["0", "0.5e-9", "0.3e-9"] {
        let report = json::parse(&c.ok(&[
            "wave", "eye", "eye.zwf", "--probe", "v(p)", "--ui", "1e-9", "--phase", phase,
        ]));
        assert_eq!(report["crossings"].number(), 10.);
        close(report["eye_width"].number(), 980e-12);
        close(report["jitter_pp"].number(), 20e-12);
        close(report["jitter_rms"].number(), 10e-12);
        assert!(report["jitter_rms"].number() <= report["jitter_pp"].number() / 2.);
    }

    // Alternating sides of the cut must not turn consecutive transitions
    // into repeated crossings of the same bit in the BER fit.
    let mut trace = zams_cli::xwf2::Writer::new(
        fs::File::create(c.0.join("long.zwf")).unwrap(),
        &["time_s".into(), "v(p)".into()],
    )
    .unwrap();
    for i in 0..128 {
        let sign = if i % 2 == 0 { 1. } else { -1. };
        let t = f64::from(i) + 0.5 + sign / 64.;
        trace.row(&[t - 0.125, -sign]).unwrap();
        trace.row(&[t + 0.125, sign]).unwrap();
    }
    trace.finish().unwrap();
    let ber = json::parse(&c.ok(&[
        "wave",
        "eye",
        "long.zwf",
        "--probe",
        "v(p)",
        "--ui",
        "1",
        "--target-ber",
        "1e-12",
    ]));
    assert_eq!(ber["repeat_crossings"].number(), 0.);
    close(ber["dj_pp"].number(), 1. / 32.);
}

#[test]
fn uniform_transient_includes_bias_and_one_complete_period() {
    let deck = r#"Dropped t=0 test
V1 out 0 SIN(0 1 1e6)
V2 p 0 PWL(0 10 1n 0 1u 0)
R1 out 0 1k
R2 p 0 1k
.tran 10n 1u
.meas tran max_p MAX v(p)
.meas tran at0 FIND v(p) AT=0
.end
"#;
    let c = Case::new(deck);
    c.ok(&["case.sp", "-o", "trace.zwf"]);
    c.ok(&[
        "sim",
        "--netlist",
        "case.sp",
        "--probe",
        "v(p),v(out)",
        "--wave-out",
        "sim.zwf",
    ]);
    for wave in ["trace.zwf", "sim.zwf"] {
        let rows = c.ok(&["wave", "query", wave, "--probe", "v(p)"]);
        assert_eq!(rows.lines().count(), 102);
        assert_eq!(rows.lines().nth(1), Some("0,10"));
        for op in ["MAX v(p)", "FIND v(p) AT=0"] {
            let r = json::parse(&c.ok(&[
                "wave",
                "meas",
                wave,
                "--meas",
                &format!(".meas tran result {op}"),
            ]));
            assert_eq!(r["measurements"]["result"].number(), 10.);
        }
        let four = json::parse(&c.ok(&[
            "wave",
            "four",
            wave,
            "--probe",
            "v(out)",
            "--fundamental",
            "1e6",
        ]));
        assert!((four["harmonics"].array()[1]["amplitude"].number() - 1.).abs() < 0.001);
    }
    c.ok(&["case.sp", "-o", "out.csv"]);
    assert!(c
        .read("out.csv")
        .lines()
        .nth(1)
        .unwrap()
        .starts_with("0,0,10,"));
    c.write(
        "case.sp",
        &deck.replace(".end", ".control\nrun\nwrdata p.dat v(p)\n.endc\n.end"),
    );
    for args in [&["-b", "case.sp"][..], &["sim", "--netlist", "case.sp"]] {
        c.ok(args);
        let data = c.read("p.dat");
        assert_eq!(data.lines().count(), 101);
        let first: Vec<f64> = data
            .lines()
            .next()
            .unwrap()
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        assert_eq!(first, [0., 10.]);
        fs::remove_file(c.0.join("p.dat")).unwrap();
    }
    c.write(
        "case.sp",
        "late start\nV1 p 0 10\nRp p 0 1k\n.tran 10n 1u 20n\n.end",
    );
    c.ok(&["case.sp", "-o", "late.csv"]);
    assert!(c
        .read("late.csv")
        .lines()
        .nth(1)
        .unwrap()
        .starts_with("0.00000002,"));
}

#[test]
fn scoped_buses_are_atomic_in_live_and_replayed_vcd() {
    let c = Case::new(
        r#"VCD bus glitch
Vdd vdd 0 1.2
Vclk clk 0 PULSE(0 1.2 10p 1p 1p 9p 20p)
Rclk clk 0 10k
Rq0 q0 0 1k
Rq1 q1 0 1k
Rq2 q2 0 1k
.tran 1p 25p
.end
"#,
    );
    c.write(
        "pins.json",
        r#"{"schema_version":3,"structure":{
  "sample_ps": 1,"settings":{
  "vdd": "vdd"},"ports":{
  "a2d": [
    {
      "port": "clk",
      "node": "clk"
    }
  ],
  "d2a": [
    {
      "port": "q",
      "nodes": [
        "q0",
        "q1",
        "q2"
      ]
    }
  ]}},"observe":{
  "probes": [
    "clk",
    "q0",
    "q1",
    "q2"
  ]
}}"#,
    );
    c.write(
        "dut.sv",
        r#"`timescale 1ps/1fs
module dut(input logic clk, output logic [2:0] q);
  assign q = clk ? 3'b100 : 3'b001;
endmodule
"#,
    );
    c.ok(&Case::cosim(&[
        "--vcd-out",
        "live.vcd",
        "--wave-out",
        "w.xwf2",
        "--event-log",
        "e.events",
    ]));
    c.ok(&[
        "wave",
        "export",
        "w.xwf2",
        "--format",
        "vcd",
        "--events",
        "e.events",
        "--out",
        "replay.vcd",
    ]);
    for file in ["live.vcd", "replay.vcd"] {
        let data = c.read(file);
        assert!(data.contains("q[2:0]"));
        let mut stamp = "";
        let mut changes = vec![];
        for line in data.lines() {
            if line.starts_with('#') {
                stamp = line;
            }
            if line.starts_with('b') {
                changes.push((stamp, line.split_whitespace().next().unwrap()));
            }
        }
        assert_eq!(
            changes,
            [("#0", "b001"), ("#11000", "b100"), ("#21000", "b001")]
        );
    }
}

#[test]
fn island_sets_bind_to_the_right_deck_in_single_runs_and_sweeps() {
    let c = Case::new("");
    c.write(
        "tx.sp",
        r#"TX
Vdd vdd 0 1.2
Va a 0 1.2
Ra a 0 10k
.tran 1p 10p
.end
"#,
    );
    c.write(
        "rx.sp",
        r#"RX
.param rload=1k
Vdd vdd 0 1.8
Ry y 0 {rload}
.tran 1p 10p
.end
"#,
    );
    c.write(
        "dut.sv",
        r#"`timescale 1ps/1fs
module dut(input logic a, output logic y); assign y = a; endmodule
"#,
    );
    c.write(
        "pins.json",
        r#"{"schema_version":3,"structure":{
  "islands": {
    "tx": "tx.sp",
    "rx": "rx.sp"
  },
  "sample_ps": 1,"ports":{
  "a2d": [
    {
      "port": "a",
      "node": "tx.a",
      "vdd": "tx.vdd"
    }
  ],
  "d2a": [
    {
      "port": "y",
      "node": "rx.y",
      "vdd": "rx.vdd"
    }
  ]}},"observe":{
  "probes": [
    "rx.y"
  ]
}}"#,
    );
    let args = &[
        "cosim",
        "dut.sv",
        "--top",
        "dut",
        "--connect",
        "pins.json",
        "--digital-backend",
        "icarus",
        "--probe",
        "v(rx.y)",
        "--set",
    ][..];
    for key in ["rload", "rx.rload"] {
        let one = c.ok(&[args, &[&format!("{key}=2k"), "--no-wave"]].concat());
        let voltage = one
            .split_once("v(rx.y) = ")
            .unwrap()
            .1
            .lines()
            .next()
            .unwrap();
        close(voltage.parse().unwrap(), 1.8 * 2000. / 2050.);
        let sweep = c.ok(&[args, &[&format!("{key}=1k,2k"), "--sweep"]].concat());
        let mut lines = sweep.lines();
        assert!(lines.next().unwrap().starts_with("rx.rload,point,v(rx.y),"));
        for load in [1000., 2000.] {
            let row = lines.next().unwrap().split(',').collect::<Vec<_>>();
            assert_eq!(row[0].parse::<f64>().unwrap(), load);
            close(row[2].parse().unwrap(), 1.8 * load / (load + 50.));
        }
        assert!(lines.next().is_none());
    }
    for bad in ["missing=1", "tx.rload=1", "bad.rload=1"] {
        assert!(!c
            .run(&[args, &[bad, "--no-wave"]].concat())
            .status
            .success());
    }
    c.write(
        "tx.sp",
        &c.read("tx.sp")
            .replace("Ra a 0 10k", ".param rload=10k\nRa a 0 {rload}"),
    );
    let sweep = c.ok(&[args, &["rload=1k,2k", "--sweep"]].concat());
    assert!(sweep.starts_with("rx.rload,tx.rload,point,"));
    assert_eq!(sweep.lines().count(), 5);
}

#[test]
fn celox_dual_edge_process_has_a_user_facing_diagnostic() {
    let c = Case::new(
        r#"Dual edge
Vdd vdd 0 1.2
Vclk clk 0 PULSE(0 1.2 10p 1p 1p 9p 20p)
Rclk clk 0 10k
Rq q 0 10k
.tran 1p 40p
.end
"#,
    );
    c.write(
        "pins.json",
        r#"{"schema_version":3,"structure":{
  "sample_ps": 1,"settings":{
  "vdd": "vdd"},"ports":{
  "a2d": [
    {
      "port": "clk",
      "node": "clk"
    }
  ],
  "d2a": [
    {
      "port": "q",
      "node": "q"
    }
  ]}},"observe":{
  "probes": [
    "clk",
    "q"
  ]
}}"#,
    );
    c.write(
        "dut.sv",
        r#"`timescale 1ps/1fs
module dut(input logic clk, output logic q);
  logic r = 1'b0;
  always @(posedge clk) r <= 1'b1;
  always @(negedge clk) r <= 1'b0;
  assign q = r;
endmodule
"#,
    );
    let sibling = Path::new(env!("CARGO_BIN_EXE_zams")).parent().unwrap();
    let Some(bin) = std::iter::once(sibling.to_owned())
        .chain(std::env::split_paths(
            &std::env::var_os("PATH").unwrap_or_default(),
        ))
        .flat_map(|dir| ["zams-celox-cosim", "celox-cosim"].map(|name| dir.join(name)))
        .find(|p| p.is_file())
    else {
        eprintln!("Skipping Celox integration because the runner is unavailable");
        return;
    };
    c.write("sources.f", "dut.sv\n");
    for source in [&["dut.sv"][..], &["-f", "sources.f"]] {
        let out = c.run(
            &[
                &["cosim", "case.sp"],
                source,
                &[
                    "--top",
                    "dut",
                    "--connect",
                    "pins.json",
                    "--digital-backend",
                    "celox",
                    "--digital-bin",
                    bin.to_str().unwrap(),
                    "--probe",
                    "d(q)",
                    "--no-wave",
                ],
            ]
            .concat(),
        );
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !err.contains("Simulator") && !err.contains("unexpected EOF"),
            "{err}"
        );
        if out.status.success() {
            assert!(String::from_utf8_lossy(&out.stdout).contains("d(q) = 1.00000000000000000e0"));
        } else {
            assert!(
                err.contains("dual-edge") && err.contains("--digital-backend"),
                "{err}"
            );
        }
    }
}

#[test]
fn direct_deck_errors_are_distinct_from_numerical_failures() {
    for (input, code) in [
        (
            r#"Missing subckt
V1 a 0 5
X1 a 0 no_such_subckt
.op
.end
"#,
            3,
        ),
        (
            r#"Missing model
V1 a 0 5
D1 a 0 no_such_model
.op
.end
"#,
            3,
        ),
        (
            "bad meas\nV1 a 0 1\n.tran 1n 5n\n.meas tran bad WHEN v(a)=1 rise=0\n.end",
            3,
        ),
        ("conflict\nV1 a 0 1\nV2 a 0 2\n.op\n.end", 4),
    ] {
        let c = Case::new(input);
        for args in [&["case.sp"][..], &["case.sp", "--json"]] {
            let out = c.run(args);
            assert_eq!(out.status.code(), Some(code), "{out:?}");
            if args.contains(&"--json") {
                let r = json::parse(std::str::from_utf8(&out.stdout).unwrap());
                assert!(!r["diagnostics"].array().is_empty());
            }
        }
    }
}

#[test]
fn batch_distinguishes_analysis_binding_errors_from_solve_failures() {
    for (analysis, code, reason) in [
        (".tran 10n 2u\n.four 1meg v(missing)", 3, "missing"),
        (
            ".tran 10n 2u 1.5u\n.four 1meg v(a)",
            3,
            "complete fundamental period",
        ),
        (".tf v(missing) V1", 3, "missing"),
        (".tf i(Vmissing) V1", 3, "independent voltage source"),
        (".tf v(a) Vmissing", 3, "unknown independent source"),
        (".noise v(missing) V1 lin 2 10 20", 3, "missing"),
        (".sens v(missing) DC", 3, "missing"),
        (".sens i(Vmissing) DC", 3, "missing"),
        // A valid window on a constant signal fails during projection.
        (".tran 10n 2u\n.four 1meg v(a)", 4, "undefined THD"),
    ] {
        let c = Case::new(&format!(
            "Analysis binding\nV1 a 0 dc 1 ac 1\nR1 a 0 1k\n{analysis}\n.end"
        ));
        for args in [&["case.sp"][..], &["case.sp", "--json"]] {
            let out = c.run(args);
            assert_eq!(out.status.code(), Some(code), "{analysis}: {out:?}");
            assert!(
                String::from_utf8_lossy(&out.stderr).contains(reason),
                "{out:?}"
            );
        }
    }
}

#[test]
fn batch_four_uses_the_waveform_when_a_source_also_has_a_dc_value() {
    for analysis in [".four 1meg v(b)", ".control\nrun\nfourier 1meg v(b)\n.endc"] {
        let c = Case::new(&format!(
            r#"Series sinusoids
V1 a 0 dc 1 sin(0 1 1meg)
V2 b a sin(0 0.1 1meg)
R1 b 0 1k
.tran 10n 2u
{analysis}
.end
"#
        ));
        let report = json::parse(&c.ok(&["-b", "case.sp", "--json"]));
        close(
            report["runs"].array()[1]["results"]["h1(v(b))"].number(),
            1.1,
        );
    }
}

#[test]
fn four_results_accompany_the_transient_in_all_trace_formats() {
    let c = Case::new(
        r#"Tran plus four
V1 a 0 SIN(0 1 1e6)
R1 a 0 1k
.tran 10n 2u
.four 1e6 v(a)
.end
"#,
    );
    for file in ["tf.zwf", "tf.fst", "tf.vcd"] {
        let report = json::parse(&c.ok(&["case.sp", "-o", file, "--json"]));
        let runs = report["runs"].array();
        assert_eq!(runs[0]["points"].number(), 201.);
        close(runs[1]["results"]["h1(v(a))"].number(), 1.);
    }
    assert_eq!(
        c.ok(&["wave", "query", "tf.zwf", "--probe", "v(a)"])
            .lines()
            .count(),
        202
    );
    assert!(c.read("tf.vcd").contains("#2000000000\n"));
    assert_eq!(
        &fs::read(c.0.join("tf.fst")).unwrap()[17..25],
        &2_000_000_000u64.to_be_bytes()
    );
}

#[test]
fn when_can_compare_two_moving_probes_online_and_offline() {
    let c = Case::new(
        r#"Signal crossing
Va a 0 PWL(0 0 10n 2)
Vb b 0 PWL(0 2 10n 0)
Ra a 0 1k
Rb b 0 1k
.tran 100p 10n
.meas tran t_eq WHEN v(a)=v(b)
.end
"#,
    );
    let direct = json::parse(&c.ok(&["case.sp", "--json", "-o", "w.zwf"]));
    close(
        direct["runs"].array()[0]["measurements"]["t_eq"].number(),
        5e-9,
    );
    for (expr, time) in [
        ("v(a)=v(b)", 5e-9),
        ("v(b) = v(a) FALL=1", 5e-9),
        ("v(a)='2*v(b)' RISE=1", 20e-9 / 3.),
    ] {
        let report = json::parse(&c.ok(&[
            "wave",
            "meas",
            "w.zwf",
            "--meas",
            &format!(".meas tran t_eq WHEN {expr}"),
        ]));
        close(report["measurements"]["t_eq"].number(), time);
    }
}

#[test]
fn control_exports_use_only_saved_vectors_and_keep_the_scale() {
    let deck = r#"Save exclusion
V1 a 0 5
R1 a b 1k
R2 b 0 1k
.save v(b)
.control
set filetype=ascii
dc V1 0 2 1
write out.raw v(a)
wrdata out.txt v(a)
quit
.endc
.end
"#;
    for (command, probe) in [
        ("write out.raw", "v(a)"),
        ("wrdata out.txt", "v(a)"),
        ("print", "i(v1)"),
    ] {
        let c = Case::new(&deck.replace(
            "write out.raw v(a)\nwrdata out.txt v(a)",
            &format!("{command} {probe}"),
        ));
        let out = c.run(&["-b", "case.sp"]);
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains(probe),
            "{out:?}"
        );
        assert!(!c.0.join("out.raw").exists() && !c.0.join("out.txt").exists());
    }
    let c = Case::new(
        &deck
            .replace(" v(a)", "")
            .replace("set filetype=ascii", "set filetype=ascii wr_vecnames"),
    );
    c.ok(&["-b", "case.sp"]);
    let raw = c.read("out.raw");
    assert!(raw.contains("v(v-sweep)") && raw.contains("v(b)") && !raw.contains("v(a)"));
    assert_eq!(c.read("out.txt").lines().next(), Some("v-sweep v(b)"));
}

#[test]
fn pulse_violations_use_decimal_ticks_live_and_offline() {
    let c = Case::new(
        r#"Min pulse format
Vdd vdd 0 1.2
Vclk clk 0 PULSE(0 1.2 10p 100f 100f 5.4p 50p)
Rclk clk 0 10k
Rq q 0 1k
.tran 100f 30p
.end
"#,
    );
    c.write(
        "pins.json",
        r#"{"schema_version":3,"structure":{
  "sample_ps": 1,"settings":{
  "vdd": "vdd"},"ports":{
  "a2d": [
    {
      "port": "clk",
      "node": "clk"
    }
  ],
  "d2a": [
    {
      "port": "q",
      "node": "q"
    }
  ]}},"observe":{
  "probes": [
    "clk",
    "q"
  ]
}}"#,
    );
    c.write(
        "dut.sv",
        r#"`timescale 1ps/1fs
module dut(input logic clk, output logic q); assign q = clk; endmodule
"#,
    );
    let args = Case::cosim(&[
        "--tick",
        "100fs",
        "--wave-out",
        "w.xwf2",
        "--event-log",
        "e.events",
    ]);
    let live = c.run(&[args.as_slice(), &["--min-pulse-ps", "7"]].concat());
    c.ok(&args);
    let replay = c.run(&[
        "wave",
        "export",
        "w.xwf2",
        "--format",
        "vcd",
        "--events",
        "e.events",
        "--min-pulse-ps",
        "7",
        "--out",
        "bad.vcd",
    ]);
    for out in [live, replay] {
        assert!(!out.status.success());
        let err = String::from_utf8_lossy(&out.stderr);
        let interval = err
            .split_once("high pulse below --min-pulse-ps from ")
            .unwrap()
            .1;
        let (start, end) = interval.split_once(" to ").unwrap();
        let (end, _) = end.split_once(" (100 fs ticks)").unwrap();
        close(start.parse().unwrap(), 100. + 2. / 3.);
        close(end.parse().unwrap(), 155. + 2. / 3.);
    }
}
