//! Regression decks for the v0.18 mixed-signal and verification reports.
#[cfg(unix)]
#[path = "../support/executable.rs"]
mod executable;
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;
#[path = "../cosim/verilator.rs"]
mod verilator;

use std::{fs, path::PathBuf, process::Command};
use zams_cli::zwf::Reader;

struct Bench(PathBuf);

impl Drop for Bench {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

impl Bench {
    fn new(deck: &str) -> Self {
        let b = Self(test_dir::create("cosim13"));
        b.write("a.sp", &format!("regression\n{deck}\n.end\n"));
        b
    }
    fn write(&self, file: &str, data: &str) {
        fs::write(self.0.join(file), data).unwrap();
    }
    fn read(&self, file: &str) -> String {
        fs::read_to_string(self.0.join(file)).unwrap()
    }
    fn dut(&self, sv: &str, map: &str) {
        self.write("dut.sv", &format!("`timescale 1fs/1fs\n{sv}\n"));
        self.write("map.json", map);
    }
    fn run(&self, args: &[&str], code: i32) -> (String, String) {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0).args(args);
        if args.contains(&"verilator") {
            verilator::configure(&mut cmd);
        }
        let out = cmd.output().unwrap();
        assert_eq!(out.status.code(), Some(code), "{cmd:?} {out:?}");
        (
            String::from_utf8(out.stdout).unwrap(),
            String::from_utf8(out.stderr).unwrap(),
        )
    }
    fn cosim(&self, extra: &[&str]) -> String {
        self.run(&[COSIM, extra].concat(), 0).0
    }
    fn check(&self, args: &[&str], status: &str, code: i32) -> json::Json {
        let text = self.run(&[&["check", "--json"][..], args].concat(), code).0;
        let result = json::parse(&text);
        assert_eq!(
            result["summary"]["cases"].array()[0]["status"].string(),
            status
        );
        result
    }
}

const COSIM: &[&str] = &[
    "cosim",
    "a.sp",
    "dut.sv",
    "--top",
    "dut",
    "--connect",
    "map.json",
];
const IC: &[&str] = &["--digital-backend", "icarus"];
const DIRECT: &[&str] = &["--netlist", "a.sp"];
const FAIL: &str = "V1 a 0 PULSE(0 2 1n 1n 1n 5n 20n)
R1 a 0 1k
.tran 0.1n 10n
.assert v(a) 1.2
.meas tran vm MAX v(a)";

fn scalar(text: &str, name: &str) -> f64 {
    let mut values = text
        .lines()
        .filter_map(|s| s.split_once(" = "))
        .filter(|(k, _)| *k == name);
    let value = values
        .next()
        .unwrap_or_else(|| panic!("missing {name} in {text}"))
        .1
        .parse()
        .unwrap();
    assert!(values.next().is_none());
    value
}

#[test]
fn split_supply_absolute_norton_pair_uses_ground_821() {
    let b = Bench::new(
        "Vdd vdd 0 1.5
Vss vss 0 -1.5
R1 supply 0 100k
R2 zero_v 0 100k
R3 one_v 0 100k
R4 mixed 0 100k
.tran 10p 200p",
    );
    b.dut(
        "import zams_norton_pkg::*;
module dut(inout EEnet supply, inout EEnet zero_v, inout EEnet one_v, inout EEnet mixed);
assign supply=ee_supply(1,0.5,100.0,10e-15);
assign zero_v=ee_abs(1,0.0,100.0,10e-15);
assign one_v=ee_abs(1,1.0,100.0,10e-15);
assign mixed=ee_supply(0,0.5,100.0,10e-15);
assign mixed=ee_abs(1,1.0,100.0,10e-15);
endmodule",
        r#"{"schema_version":3,"structure":{"auto_connect":true,
           "domains":{"split":{"vdd":"vdd","vss":"vss","r_off":100000}}}}"#,
    );
    let out = b.cosim(
        &[
            IC,
            &[
                "--no-wave",
                "--probe",
                "v(supply),v(zero_v),v(one_v),v(mixed)",
            ],
        ]
        .concat(),
    );
    for (name, expected) in [
        ("supply", 0.),
        ("zero_v", 0.),
        ("one_v", 1000. / 1001.),
        ("mixed", 1000. / 1001.),
    ] {
        assert!(
            (scalar(&out, &format!("v({name})")) - expected).abs() < 1e-12,
            "{out}"
        );
    }
}

#[test]
fn mandatory_monitors_never_disappear_in_cosim_or_mc_812() {
    let b = Bench::new(
        "Vdd vdd 0 1
V1 x 0 PWL(0 0 1n 5 10n 5)
R1 x a 1k
R2 a 0 1k
.tran 0.1n 10n
.assert v(x) 1.2",
    );
    b.dut(
        "module dut(input logic a,output logic y);assign y=~a;endmodule",
        r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},"ports":{"a2d":[{"port":"a","node":"a"}]}}}"#,
    );
    let deck = b.read("a.sp");
    for card in [".assert", ".soa"] {
        b.write("a.sp", &deck.replace(".assert", card));
        for args in [
            COSIM,
            &[
                "mc",
                "--analysis",
                "cosim",
                "--netlist",
                "a.sp",
                "--sv",
                "dut.sv",
                "--top",
                "dut",
                "--connect",
                "map.json",
                "--runs",
                "2",
            ],
        ] {
            let (_, err) = b.run(&[args, IC, &["--probe", "v(x)"]].concat(), 3);
            assert!(err.contains(card) && err.contains("unsupported"), "{err}");
        }
    }
}

#[test]
fn assertions_require_a_transient_in_op_dc_and_compat_813() {
    for (mode, card) in [("op", ".op"), ("dc", ".dc V1 0 5 1")] {
        let b = Bench::new(&format!(
            "V1 out 0 5\nR1 out 0 1k\n{card}\n.assert v(out) 1.2"
        ));
        assert!(b.run(&["a.sp"], 3).1.contains(".assert"));
        assert!(b.run(&[mode, "--netlist", "a.sp"], 3).1.contains(".assert"));
        let text = b.run(&["compat", "a.sp", "--json"], 3).0;
        assert!(
            text.contains("unsupported") && text.contains("requires .tran"),
            "{text}"
        );
        if mode == "dc" {
            assert!(b
                .run(
                    &[
                        "mc",
                        "--analysis",
                        "dc",
                        "--runs",
                        "2",
                        "--netlist",
                        "a.sp",
                        "--probe",
                        "v(out)"
                    ],
                    3
                )
                .1
                .contains(".assert"));
        }
    }
}

#[test]
fn waveform_limits_keep_the_dc_operating_point_1204() {
    let b = Bench::new(
        ".param code=0
.subckt dv i o
R1 i o {1k+code*100}
R2 o 0 1k
.ends
V1 in 0 DC 1 AC 1 PULSE(1 2 1n 0.1n 0.1n 20n 40n)
Xdut in o dv
.tran 0.1n 10n
.assert v(o) max=0.6",
    );
    b.write("trim.json", r#"{"deck":"a.sp","analysis":"op","probe":"v(o)","code_param":"code","code_min":0,"code_max":3,"target":0.5,"tol":0.01}"#);
    b.write("faults.json", r#"{"deck":"a.sp","analysis":"op","probe":"v(o)","detect_delta":0.1,"faults":[{"name":"s","kind":"short_to_gnd","node":"o"}]}"#);
    b.write("study.json", r#"{"schema":"zams.study/1","seed":1,"runs":2,"variation":"all","dut":"xdut","corners":[],"temps":[27],"sets":{},
        "tests":[{"name":"bias","analysis":"dc","netlist":"a.sp","capture":["v(o)"],"calc":[]}],
        "specs":[{"name":"positive","test":"bias","calc":"v(o)","min":0}]}"#);
    for args in [
        &["sim", "a.sp", "--probe", "v(o)"][..],
        &["op", "a.sp"],
        &["dc", "a.sp", "--probe", "v(o)"],
        &["ac", "a.sp", "--probe", "v(o)", "--start", "1k"],
        &[
            "noise", "a.sp", "--probe", "v(o)", "--source", "V1", "--start", "1k",
        ],
        &[
            "mc",
            "a.sp",
            "--analysis",
            "op",
            "--runs",
            "2",
            "--probe",
            "v(o)",
        ],
        &[
            "mc",
            "a.sp",
            "--analysis",
            "dc",
            "--runs",
            "2",
            "--probe",
            "v(o)",
        ],
        &["study", "trim", "trim.json"],
        &["study", "faults", "faults.json"],
        &["study", "run", "study.json", "--out", "res"],
    ] {
        let (_, err) = b.run(args, 1);
        assert!(err.contains("a.sp:10: .assert violated"), "{args:?} {err}");
    }

    // The bias alone would exceed the limit. The pulse stays below it.
    let deck = b.read("a.sp");
    b.write(
        "a.sp",
        &deck.replace("DC 1 AC 1 PULSE(1 2", "DC 5 AC 1 PULSE(0 1"),
    );
    let (csv, _) = b.run(&["dc", "a.sp", "--probe", "v(o)"], 0);
    assert_eq!(csv, "v(o)\n2.5\n");
    let (csv, _) = b.run(&["ac", "a.sp", "--probe", "v(o)", "--start", "1k"], 0);
    assert!(csv.contains("1000,0.5,0,0.5,0"), "{csv}");

    b.write("a.sp", &deck.replace(".tran", ".step V1 list 0 1\n.tran"));
    let (csv, err) = b.run(&["dc", "a.sp", "--probe", "v(o)"], 1);
    assert_eq!(csv, "v1,v(o)\n0,0\n1,0.5\n");
    assert_eq!(err.matches(".assert violated").count(), 2, "{err}");
}

#[test]
fn spectre_assertions_use_the_pulse_alongside_the_bias() {
    let b = Bench::new("");
    let src = "simulator lang=spectre
v1 (i 0) vsource type=pulse val0=0 val1=4 delay=100n rise=1n fall=1n width=1u period=5u dc=1 mag=1
r1 (i o) resistor r=1k
r2 (o 0) resistor r=1k
t tran stop=1u step=10n
simulator lang=spice
.assert v(o) max=1.2";
    b.write("a.scs", src);
    // Terminate a separate port so it does not load the divider.
    b.write(
        "port.scs",
        &src.replace(
            ".assert",
            "P1 x 0 z0=50\nR3 x 0 1k\n.sp lin 4 10k 40k\n.assert",
        ),
    );
    for args in [
        &["op", "a.scs"][..],
        &["dc", "a.scs", "--probe", "v(o)"],
        &["ac", "a.scs", "--probe", "v(o)", "--start", "1k"],
        &["sens", "a.scs", "--probe", "v(o)"],
        &["sp", "port.scs"],
        &[
            "noise", "a.scs", "--probe", "v(o)", "--source", "v1", "--start", "1k",
        ],
        &[
            "mc",
            "a.scs",
            "--probe",
            "v(o)",
            "--analysis",
            "op",
            "--runs",
            "2",
        ],
    ] {
        let run = |n| b.run(&[args, &["--threads", n]].concat(), 1);
        let one = run("1");
        assert_eq!(one, run("4"));
        let (csv, err) = one;
        assert!(
            err.contains(".assert violated") && err.contains(r#""value":2,"#),
            "{args:?} {err}"
        );
        if args[0] == "mc" {
            assert_eq!(err.matches(".assert violated").count(), 2);
        }
        if args[0] == "dc" {
            assert_eq!(csv, "v(o)\n0.5\n");
        }
    }
    let embedded = src.replace(src.lines().nth(1).unwrap(),
        "simulator lang=spice\nv1 i 0 DC 1 AC 1 PULSE(0 4 100n 1n 1n 1u 5u)\nsimulator lang=spectre");
    b.write("a.scs", &embedded);
    let (csv, err) = b.run(&["dc", "a.scs", "--probe", "v(o)"], 1);
    assert_eq!(csv, "v(o)\n0.5\n");
    assert!(err.contains(".assert violated"));
    // A high DC bias must not cause a violation when the pulse is safe.
    b.write(
        "a.scs",
        &src.replace("dc=1", "dc=4").replace("val1=4", "val1=1"),
    );
    assert_eq!(b.run(&["dc", "a.scs", "--probe", "v(o)"], 0).0, "v(o)\n2\n");
}

#[test]
fn waveform_limits_follow_the_selected_source_1204() {
    let b = Bench::new("");
    b.write("drive.txt", "0 0\n1n 1\n");
    for source in [
        "V1 out 0 0 SIN(0 1 100meg)",
        "V1 out 0 EXP(0 1 1n .1n 9n .1n) DC 0",
        "V1 out 0 DC 0 PWL(0 0 1n 1)",
        "V1 out 0 DC 0 PWL FILE=\"drive.txt\"",
        "I1 0 out DC 0 PULSE(0 .5m 1n .1n .1n 20n 40n) m=2",
    ] {
        b.write(
            "a.sp",
            &format!("wave\n{source}\nR1 out 0 1k\n.tran .1n 10n\n.assert v(out) max=0.6\n.end\n"),
        );
        let (csv, err) = b.run(&["dc", "a.sp", "--probe", "v(out)"], 1);
        assert_eq!(csv, "v(out)\n0\n");
        assert!(err.contains(r#""violated":true"#), "{source}: {err}");
    }
}

#[test]
fn transient_noise_and_loop_search_enforce_limits_1236() {
    let b = Bench::new(
        "V1 in 0 PULSE(0 1 0 100p 100p 1u 2u) AC 1
R1 in out 1k
R2 out 0 1k
C1 out 0 1p
.assert v(out) max=0.1
.tran 10p 5n
.noise v(out) V1 dec 1 1k 10k",
    );
    let check = |args: &[&str]| {
        let (text, err) = b.run(&[args, &["--json"]].concat(), 1);
        assert!(err.contains(".assert violated"), "{err}");
        let doc = json::parse(&text);
        assert_eq!(doc["status"].string(), "FAIL");
        let checks = doc["checks"].array();
        assert_eq!(checks.len(), 1);
        assert_eq!(checks[0]["kind"].string(), "assert");
        assert_eq!(checks[0]["status"].string(), "FAIL");
        assert!(checks[0]["value"].number() > 0.49);
    };
    check(&["noise", "a.sp", "--probe", "v(out)", "--sample-phase", "4n"]);
    check(&[
        "noise",
        "a.sp",
        "--tdnoise",
        "--probe",
        "v(out)",
        "--threshold",
        ".25",
        "--direction",
        "rising",
    ]);
    b.write("a.sp", &b.read("a.sp").replace("max=0.1", "max=0.6"));
    let (text, _) = b.run(
        &[
            "noise",
            "a.sp",
            "--probe",
            "v(out)",
            "--sample-phase",
            "4n",
            "--json",
        ],
        0,
    );
    assert_eq!(
        json::parse(&text)["checks"].array()[0]["status"].string(),
        "PASS"
    );
    b.write(
        "loop.sp",
        "loop
Vin inp 0 DC 0 PULSE(0 1 5n 1n 1n 15u 30u)
E1 x 0 inp fb 100
R1 x y 1k
Vx y fb 0
C1 y 0 1n
.assert v(fb) max=0.1
.tran 10n 10u
.stb Vx dec 10 1k 100meg
.end",
    );
    check(&["stb", "loop.sp"]);
    check(&["stb", "--loops", "--netlist", "loop.sp"]);
}

#[test]
fn control_sweep_measurements_cannot_move_to_the_last_plot_862() {
    for (kind, deck, first, second) in [
        (
            "dc",
            "V1 a 0 0
V2 b 0 0
R1 a out 1k
R2 b out 2k
.control
dc V1 0 1 0.5
meas dc first find v(out) at=0.5
dc V2 0 1 0.5
meas dc second find v(out) at=0.5
.endc",
            1. / 3.,
            1. / 6.,
        ),
        (
            "ac",
            "V1 a 0 AC 1
R1 a out 1k
C1 out 0 159.15494309p
.control
ac lin 3 1meg 3meg
meas ac first max vm(out)
ac lin 3 10meg 30meg
meas ac second max vm(out)
.endc",
            1. / 2f64.sqrt(),
            1. / 101f64.sqrt(),
        ),
    ] {
        let b = Bench::new(deck);
        for args in [&["a.sp"][..], &["-b", "a.sp"]] {
            let (out, _) = b.run(args, 0);
            for (name, value) in [("first", first), ("second", second)] {
                let actual = scalar(&out, &format!("  .meas {name}"));
                assert!((actual - value).abs() < 1e-8, "{out}");
            }
        }
        let reject = |args: &[&str]| {
            let (out, err) = b.run(args, 3);
            assert!(out.is_empty() && !err.contains("first ="), "{out} {err}");
            assert!(
                err.contains(&format!("multiple .control {kind} sweeps")),
                "{err}"
            );
        };
        reject(&[kind, "a.sp", "--probe", "v(out)"]);
        if kind == "dc" {
            b.write(
                "a.sp",
                &b.read("a.sp")
                    .replace("V1 a 0 0", ".param d=agauss(0,1u,1)\nV1 a 0 {d}"),
            );
        }
        reject(&[
            "mc",
            "a.sp",
            "--analysis",
            kind,
            "--runs",
            "2",
            "--seed",
            "1",
            "--probe",
            "v(out)",
        ]);
    }

    // The disabled block and the active AC sweep do not compete for the DC plot.
    let b = Bench::new(
        "V1 out 0 AC 1
.if 0
.control
dc V1 0 1 0.5
.endc
.endif
.control
dc V1 0 2 1
meas dc peak max v(out)
ac lin 2 1k 2k
.endc",
    );
    let (_, err) = b.run(&["dc", "a.sp", "--probe", "v(out)"], 0);
    assert_eq!(scalar(&err, "peak"), 2.);
}

#[test]
fn study_counts_binding_cosim_checks_once_per_trial_899() {
    let b = Bench::new(
        ".subckt load a b
R1 a b 10k
.ends
Vdd vdd 0 1
Vclk clk 0 PULSE(0 1 5n 0.1n 0.1n 4.9n 10n)
Vd d 0 PULSE(0 1 4n 0.1n 0.1n 4.9n 10n)
Xdut q 0 load
.tran 20p 30n
.meas tran qmax max v(q)",
    );
    let map = r#"{"schema_version":3,
      "structure":{"settings":{"vdd":"vdd"},"timing_max_step_ps":20,
        "ports":{"a2d":[{"port":"clk","node":"clk"},{"port":"d","node":"d"}],"d2a":[{"port":"q","node":"q"}]}},
      "checks":{"setup_hold":[{"name":"cap","data":"d","clock":"clk","setup_ps":2000,"hold_ps":10}]}}"#;
    b.dut(
        "module dut(input wire clk, d, output reg q);
  initial q = 0;
  always @(posedge clk) q <= d;
endmodule",
        map,
    );
    let study = r#"{"schema":"zams.study/1","seed":1,"runs":2,"variation":"all","dut":"xdut","corners":[],"temps":[27],"sets":{},
       "tests":[{"name":"t","netlist":"a.sp",
         "analysis":{"kind":"cosim","top":"dut","connect":"map.json","sv":"dut.sv","digital_backend":"icarus"},
         "capture":[{"name":"q","kind":"measure","probe":"qmax"}],"calc":[]}],
       "specs":[{"name":"q high","test":"t","calc":"q","min":0.5}]}"#;
    b.write("study.json", study);
    let args = ["study", "run", "study.json", "--out", "res", "--json"];
    for cmd in [
        &args[..],
        &[&args[..], &["--resume"]].concat(),
        &["study", "report", "res", "--json"],
    ] {
        let (out, err) = b.run(cmd, 1);
        let doc = json::parse(&out);
        assert_eq!(doc["status"].string(), "FAIL");
        for check in ["cap_physical_setup", "cap_wire_setup"] {
            assert_eq!(err.matches(check).count(), 2, "{err}");
        }
        let report = json::parse(&b.read("res/report.json"));
        let overall = &report["overall"];
        assert_eq!(overall["joint_yield"].number(), 0.);
        // The independent qmax measurement remains available.
        assert_eq!(overall["specs"].array()[0]["passed"].number(), 2.);
        let point = &report["points"].array()[0];
        assert_eq!(point["solver_failed"].number(), 0.);
        let checks = point["cosim_checks"].array();
        assert_eq!(checks.len(), 1);
        assert_eq!(checks[0]["trials"].number(), 2.);
        assert!(checks[0]["reason"].string().contains("cap_wire_setup"));
    }

    b.write(
        "map.json",
        &map.replace("\"name\":\"cap\"", "\"name\":\"cap\",\"report_only\":true"),
    );
    let (out, _) = b.run(&["study", "run", "study.json", "--out", "advisory"], 0);
    assert_eq!(json::parse(&out)["overall"]["joint_yield"].number(), 1.);

    b.write("map.json", map);
    b.write(
        "a.sp",
        &b.read("a.sp")
            .replace("PULSE(0 1 5n 0.1n 0.1n 4.9n 10n)", "0"),
    );
    b.write("study.json", &study.replace("0.5", "-1"));
    let (out, err) = b.run(
        &["study", "run", "study.json", "--out", "quiet", "--json"],
        5,
    );
    let doc = json::parse(&out);
    assert_eq!(doc["status"].string(), "INCONCLUSIVE");
    assert_eq!(doc["summary"]["overall"]["joint_yield"].number(), 0.);
    assert_eq!(
        doc["summary"]["points"].array()[0]["unresolved"].number(),
        2.
    );
    assert!(err.contains("cap_wire_setup: INCONCLUSIVE"), "{err}");
    assert!(err.contains("no qualifying capture"), "{err}");

    // A definite pulse-width violation takes priority over a missing clock.
    b.write(
        "map.json",
        &map.replace(
            r#""setup_hold":"#,
            r#""pulse":[{"name":"wide","signal":"d","high_ps":7000,"low_ps":100}],"setup_hold":"#,
        ),
    );
    let (out, err) = b.run(&["study", "run", "study.json", "--out", "mixed"], 1);
    assert_eq!(json::parse(&out)["overall"]["joint_yield"].number(), 0.);
    assert!(err.contains("cap_wire_setup: INCONCLUSIVE"), "{err}");
    assert!(err.contains("wide_wire_high: FAIL"), "{err}");
}

#[test]
fn campaign_persists_failed_assertions_and_high_sigma_counts_solved_trials_814() {
    let b = Bench::new(
        "V1 out 0 {agauss(1,0.1,1)}\nR1 out 0 1k\n.tran 1n 10n\n.assert v(out) max=1.15",
    );
    let base = &[
        "study",
        "mc",
        "--netlist",
        "a.sp",
        "--analysis",
        "tran",
        "--probe",
        "v(out)",
        "--seed",
        "1",
    ][..];
    let (summary, diagnostic) = b.run(
        &[&base[1..], &["--runs", "64", "--report", "summary"]].concat(),
        1,
    );
    assert!(
        diagnostic.contains("MC failed or unknown assertions: 1"),
        "{diagnostic}"
    );
    assert!(!diagnostic.contains("MC solver failures"), "{diagnostic}");
    let mut lines = summary.lines();
    let fields = lines
        .next()
        .unwrap()
        .split(',')
        .zip(lines.next().unwrap().split(','))
        .collect::<std::collections::BTreeMap<_, _>>();
    assert_eq!(fields["solver_failures"], "0");
    assert_eq!(fields["unresolved"], "1");
    let regular = [
        base,
        &["--campaign", "camp", "--runs", "64", "--spec", "v(out) < 2"],
    ]
    .concat();
    b.run(&regular, 1);
    let text = b.read("camp/report.json");
    let report = json::parse(&text);
    let result = &report["overall"];
    assert_eq!(result["trials"].number(), 64.);
    assert_eq!(result["passed"].number(), 63.);
    assert_eq!(result["assertion_failures"].number(), 1.);
    assert_eq!(result["solver_failures"].number(), 0.);
    let csv = b.read("camp/report.csv");
    assert!(csv.contains("assertion_failures"));
    let (_, log) = b.run(&[regular.as_slice(), &["--resume"]].concat(), 1);
    assert!(log.contains("solved_chunks=0"), "{log}");
    assert_eq!(text, b.read("camp/report.json"));
    assert_eq!(csv, b.read("camp/report.csv"));
    b.run(
        &[
            base,
            &[
                "--campaign",
                "hi",
                "--runs",
                "2048",
                "--high-sigma",
                "--spec",
                "v(out) < 1.1",
            ],
        ]
        .concat(),
        1,
    );
    let high = json::parse(&b.read("hi/report.json"));
    let point = &high["points"].array()[0];
    assert_eq!(point["solver_failures"].number(), 0.);
    assert!(point["assertion_failures"].number() > 0.);
    assert_eq!(point["status"].string(), "verified");
}

#[test]
fn check_distinguishes_violation_from_unknown_815() {
    let b = Bench::new(FAIL);
    let result = b.check(DIRECT, "FAIL", 1);
    assert!(matches!(
        result["summary"]["cases"].array()[0]["soa"]["violated"],
        json::Json::True
    ));
    let unknown = Bench::new(
        "V1 a 0 1
R1 a 0 1k
Bopaque x 0 v=exp(-1e24*(time-2.345n)^2)
.tran 100p 10n
.assert v(x) 2",
    );
    let result = unknown.check(DIRECT, "INCONCLUSIVE", 5);
    assert!(matches!(
        result["summary"]["cases"].array()[0]["soa"]["violated"],
        json::Json::Null
    ));
}

#[test]
fn check_distinguishes_gated_unresolved_from_missing_measurement_815() {
    let b = Bench::new("V1 a 0 1\nR1 a 0 1k\n.tran 1n 5n\n.meas tran t_cross WHEN v(a)=5");
    for (name, status, code) in [("t_cross", "FAIL", 1), ("absent", "INCONCLUSIVE", 5)] {
        let manifest = r#"{"schema_version":2,"cases":[
            {"name":"gate","netlist":"a.sp","meas":[{"name":"METRIC","min":0}]}
        ]}"#;
        b.write("m.json", &manifest.replace("METRIC", name));
        b.check(&["--manifest", "m.json"], status, code);
    }
}

#[test]
fn advisory_soa_runs_in_direct_and_batch_816() {
    let b = Bench::new("V1 a 0 1\nR1 a b 1k\nR2 b 0 1k\n.tran 1n 5n\n.soa v(b) 0.4");
    b.run(&["compat", "a.sp"], 0);
    for args in [&["a.sp", "--json"][..], &["-b", "a.sp", "--json"]] {
        let result = json::parse(&b.run(args, 0).0);
        let run = &result["runs"].array()[0];
        assert_eq!(run["analysis"].string(), "tran");
        assert!((run["soa"]["value"].number() - 0.5).abs() < 1e-12);
        assert!(matches!(run["soa"]["violated"], json::Json::True));
    }
}

#[test]
fn compat_checks_monitor_sweep_transfer_and_fourier_bindings_818() {
    for card in [
        ".tran 1n 5n\n.assert v(nope) 1",
        ".tran 1n 5n\n.assert i(R1) 1m",
        ".dc V9 0 1 0.1",
        ".tf v(b) V9",
        ".tf v(nope) V1",
        ".four 1k v(b)",
    ] {
        let b = Bench::new(&format!("V1 a 0 1\nR1 a b 1k\nR2 b 0 1k\n{card}"));
        let text = b.run(&["compat", "a.sp"], 3).0;
        assert!(
            text.contains(&format!("unsupported {}", card.lines().last().unwrap())),
            "{text}"
        );
        b.run(&["a.sp"], 3);
    }
}

#[test]
fn direct_violation_retains_measurements_and_peak_evidence_820() {
    let b = Bench::new(FAIL);
    let result = json::parse(&b.run(&["a.sp", "--json"], 1).0);
    let run = &result["runs"].array()[0];
    assert_eq!(run["measurements"]["vm"].number(), 2.);
    let peak = &run["soa"];
    assert_eq!(peak["probe"].string(), "v(a)");
    assert!(peak["time_s"].number() > 0.);
    assert_eq!(peak["value"].number(), 2.);
    assert_eq!(peak["limit"].number(), 1.2);
    assert!(matches!(peak["violated"], json::Json::True));
}

fn available(program: &str, flag: &str) -> bool {
    Command::new(program)
        .arg(flag)
        .output()
        .is_ok_and(|o| o.status.success())
}

#[test]
fn real_input_delivers_dc_once_and_replays_across_peers_825() {
    let b = Bench::new(
        "Vin in 0 PWL(0 0.8 10p 0.2)
Vdd vdd 0 1.2
R0 c0 0 1k
R1 c1 0 1k
R2 c2 0 1k
.tran 1p 10p",
    );
    b.dut(
        "module dut(input real vin_obs, output logic [2:0] cnt=3'd0);
            always @(vin_obs) cnt=cnt+3'd1;
         endmodule",
        r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},"ports":{
           "a2d_real":[{"port":"vin_obs","node":"in","levels":[0.5],"direction":"fall"}],
           "d2a":[{"port":"cnt","nodes":["c0","c1","c2"]}]}}}"#,
    );
    let probe = &["--probe", "d(cnt[0]),d(cnt[1]),d(cnt[2])"][..];
    let reference = b.cosim(&[IC, probe, &["--save-at", "5ps", "--save-state", "ic.ckp"]].concat());
    assert_eq!(scalar(&reference, "d(cnt[0])"), 0.);
    assert_eq!(scalar(&reference, "d(cnt[1])"), 1.);
    assert_eq!(scalar(&reference, "d(cnt[2])"), 0.);
    let events = b.read("cosim.events");
    assert!(events.lines().nth(1).unwrap().ends_with("\td2a\tcnt[0]\t1"));
    assert!(events.lines().nth(2).unwrap().ends_with("\td2a\tcnt[1]\t0"));
    let hashes: Vec<_> = reference.lines().filter(|s| s.contains("_hash=")).collect();
    assert_eq!(hashes.len(), 2);
    let mut modes = vec![];
    if available("zams-xezim", "-V") || available("xezim", "-V") {
        modes.push(vec!["--digital-backend", "xezim", "--sync", "sv"]);
        b.cosim(&[
            "--digital-backend",
            "xezim",
            "--save-at",
            "5ps",
            "--save-state",
            "xe.ckp",
        ]);
        modes.push(vec!["--digital-backend", "xezim", "--restart", "xe.ckp"]);
        if cfg!(unix) {
            modes.push(vec!["--digital-backend", "xezim", "--sync", "vpi"]);
        }
    }
    if verilator::available() {
        modes.push(vec!["--digital-backend", "verilator"]);
        b.cosim(&[
            "--digital-backend",
            "verilator",
            "--save-at",
            "5ps",
            "--save-state",
            "vl.ckp",
        ]);
        modes.push(vec![
            "--digital-backend",
            "verilator",
            "--restart",
            "vl.ckp",
        ]);
    }
    for mode in modes {
        let out = b.cosim(&[mode.as_slice(), probe, &["--no-wave"]].concat());
        for &hash in &hashes {
            assert!(out.contains(hash), "{mode:?}: {out}");
        }
        assert_eq!(scalar(&out, "d(cnt[0])"), 0.);
        assert_eq!(scalar(&out, "d(cnt[1])"), 1.);
    }
}

#[test]
fn parameterized_packed_indices_require_literal_bounds_826() {
    let b =
        Bench::new("Vdd vdd 0 1.2\nR0 b0 0 1k\nR1 b1 0 1k\nR2 b2 0 1k\nR3 b3 0 1k\n.tran 1p 10p");
    for backend in ["icarus", "xezim"] {
        if backend == "xezim"
            && !available("zams-xezim", "--version")
            && !available("xezim", "--version")
        {
            continue;
        }
        for (dir, mapping) in [("output", "d2a"), ("input", "a2d")] {
            for span in ["[W:1]", "[0:W-1]", "[W-1:0]", "[0:4-1]"] {
                b.dut(
                    &format!("module dut #(parameter int W=4)({dir} logic {span} bus); endmodule"),
                    &format!(r#"{{"schema_version":3,"structure":{{"settings":{{"vdd":"vdd"}},"ports":{{"{mapping}":[{{"port":"bus","nodes":["b0","b1","b2","b3"]}}]}}}}}}"#),
                );
                let (_, err) = b.run(&[COSIM, &["--digital-backend", backend]].concat(), 3);
                assert!(
                    err.contains("COSIM-WIDTH")
                        && err.contains("dut.bus")
                        && err.contains("literal integer bounds"),
                    "{backend} {span}: {err}"
                );
            }
        }
    }
}

#[test]
fn packed_indices_survive_scalar_event_wave_and_vcd_paths_826() {
    let b =
        Bench::new("Vdd vdd 0 1.2\nR0 b0 0 1k\nR1 b1 0 1k\nR2 b2 0 1k\nR3 b3 0 1k\n.tran 1p 10p");
    for (default, span) in [
        ("2+2", "[0:W-1]"),
        ("32'd4", "[0:W-1]"),
        ("A", "[0:W-1]"),
        ("4", "[0:3][0:0]"),
        ("4", "[W:A?1:0]"),
        ("-3", "[W:0]"),
        ("4", "[1-W:0]"),
    ] {
        b.dut(
            &format!("module dut #(parameter A=4, W={default})(output logic {span} bus);assign bus=4'b0001;endmodule"),
            r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},"ports":{"d2a":[{"port":"bus","nodes":["b0","b1","b2","b3"]}]}}}"#,
        );
        let (_, err) = b.run(&[COSIM, IC].concat(), 3);
        assert!(err.contains("cannot resolve packed indices"), "{err}");
    }
    for (dut, port) in [
        ("module dut #(parameter W=1<<2)(output logic [W-1:0] bus); assign bus=4'b0001; endmodule", "bus"),
        ("module dac #(parameter N=1)(input [N-1:0] d); endmodule
          module dut; wire [3:0] x=4'b0001; dac #(.N(4)) u(.d(x)); endmodule", "u.d"),
    ] {
        b.dut(dut, &format!(r#"{{"schema_version":3,"structure":{{"settings":{{"vdd":"vdd"}},"ports":{{"d2a":[{{"port":"{port}","nodes":["b0","b1","b2","b3"]}}]}}}}}}"#));
        let (_, err) = b.run(&[COSIM, IC].concat(), 3);
        assert!(err.contains("literal integer bounds"), "{err}");
    }
    for (left, right) in [(0, 3), (4, 1)] {
        let range = format!("[{left}:{right}]");
        b.dut(
            &format!("module dut(output logic {range} bus);assign bus=4'b1000;endmodule"),
            r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},"ports":{"d2a":[{"port":"bus","nodes":["b0","b1","b2","b3"]}]}}}"#,
        );
        let msb = format!("d(bus[{left}])");
        let lsb = format!("d(bus[{right}])");
        let out = b.cosim(
            &[
                IC,
                &["--probe", &format!("{msb},{lsb}"), "--vcd-out", "bus.vcd"],
            ]
            .concat(),
        );
        assert_eq!(scalar(&out, &msb), 1.);
        assert_eq!(scalar(&out, &lsb), 0.);
        let events = b.read("cosim.events");
        assert!(events.contains(&format!("\td2a\tbus[{left}]\t1")));
        let mut wave = Reader::open(fs::File::open(b.0.join("cosim.zwf")).unwrap()).unwrap();
        let col = wave.labels().iter().position(|s| s == &msb).unwrap();
        assert_eq!(wave.samples(col, 0..1).unwrap(), [1.]);
        let vcd = b.read("bus.vcd");
        assert!(
            vcd.contains(&format!("\\bus{range} $end")) && vcd.contains("b1000 "),
            "{vcd}"
        );
        let (trials, _) = b.run(
            &[
                "mc",
                "--analysis",
                "cosim",
                "--runs",
                "2",
                "--netlist",
                "a.sp",
                "--sv",
                "dut.sv",
                "--top",
                "dut",
                "--connect",
                "map.json",
                "--digital-backend",
                "icarus",
                "--probe",
                &msb,
            ],
            0,
        );
        assert_eq!(trials.matches(",ok,1,").count(), 2, "{trials}");
        if available("zams-celox-cosim", "--protocol") {
            let out = b.cosim(&[
                "--digital-backend",
                "celox",
                "--no-wave",
                "--probe",
                &format!("{msb},{lsb}"),
            ]);
            assert_eq!(scalar(&out, &msb), 1.);
            assert_eq!(scalar(&out, &lsb), 0.);
        }
        if left == 4 {
            assert!(!events.contains("bus[0]"));
        }
    }
}

#[cfg(unix)]
fn logic() -> Bench {
    let b = Bench::new("Vdd vdd 0 1.2\nVin in 0 1.2\nR0 b0 0 1k\nR1 b1 0 1k\n.tran 10f 100f");
    b.dut(
        "module dut(input logic cmp,output logic [1:0] dac);
            assign dac=cmp?2'b10:2'b01;
         endmodule",
        r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},"ports":{"a2d":[{"port":"cmp","node":"in"}],"d2a":[{"port":"dac","nodes":["b0","b1"]}]}}}"#);
    b.write(
        "dut.veryl",
        "module dut (cmp: input logic, dac: output logic<2>,) {
            assign dac = if cmp ? 2'b10 : 2'b01;
        }\n",
    );
    b
}

#[test]
#[cfg(unix)]
fn one_fs_selects_vpi_or_native_framed_transport_827() {
    let b = logic();
    let mut modes = vec![("icarus", "dut.sv"), ("auto", "dut.sv")];
    if available("zams-celox-cosim", "--protocol") {
        modes.push(("celox", "dut.veryl"));
        modes.extend([("celox", "dut.sv"), ("cmd", "dut.sv")]);
    }
    for (backend, src) in modes {
        let mut args = vec![
            "cosim",
            "a.sp",
            src,
            "--top",
            "dut",
            "--connect",
            "map.json",
            "--tick",
            "1fs",
            "--no-wave",
            "--digital-backend",
            backend,
            "--probe",
            "d(dac[1])",
        ];
        if backend == "cmd" {
            args.extend(["--digital-bin", "zams-celox-cosim"]);
        }
        assert_eq!(scalar(&b.run(&args, 0).0, "d(dac[1])"), 1.);
        if matches!(backend, "celox" | "cmd") {
            b.run(&[args.as_slice(), &["--sync", "sv"]].concat(), 0);
        }
        for sync in ["auto", "vpi"] {
            b.run(&[args.as_slice(), &["--sync", sync]].concat(), 0);
        }
    }
}

#[test]
fn selected_measure_is_reported_once_including_sweeps_828() {
    let b = Bench::new(
        "Vdd vdd 0 1.2
R1 out 0 1k
.meas tran v_mid FIND v(out) AT=5p
.tran 1p 10p",
    );
    b.dut(
        "module dut(output logic y);assign y=1'b1;endmodule",
        r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},"ports":{"d2a":[{"port":"y","node":"out"}]}}}"#,
    );
    let args = [IC, &["--probe", "v(out),v_mid"]].concat();
    let out = b.cosim(&[args.as_slice(), &["--no-wave"]].concat());
    assert!((scalar(&out, "v(out)") - scalar(&out, "v_mid")).abs() < 1e-12);
    let sweep = b.cosim(&[args.as_slice(), &["--sweep"]].concat());
    assert_eq!(sweep.matches("v_mid").count(), 1);
}

#[test]
#[cfg(unix)]
fn packaged_names_win_on_path_with_unprefixed_fallback_829() {
    let b = logic();
    // Sibling runners precede PATH. Keep both the built companions and
    // the PATH stubs out of the directory containing the CLI.
    let bin = b.0.join("bin");
    fs::create_dir(&bin).unwrap();
    let zams = bin.join("zams");
    // Keep the writable descriptor in the child so a concurrent fork
    // cannot inherit it and make exec fail with ETXTBSY.
    assert!(Command::new("cp")
        .arg(env!("CARGO_BIN_EXE_zams"))
        .arg(&zams)
        .status()
        .unwrap()
        .success());
    for (backend, program, source) in [
        ("xezim", "xezim", "dut.sv"),
        ("auto", "celox-cosim", "dut.veryl"),
        ("celox", "celox-cosim", "dut.sv"),
    ] {
        for name in [program.to_string(), format!("zams-{program}")] {
            executable::write(
                &b.0.join(&name),
                &format!("#!/bin/sh\necho {name} > \"$PATH/selected\"\nexit 1\n"),
            )
            .unwrap();
            let output = Command::new(&zams)
                .current_dir(&b.0)
                .env_remove("ZAMS_DIGITAL_BIN")
                .env_remove("ZAMS_VERYL_RUNNER")
                .env_remove("ZAMS_SV_BIN")
                .env_remove("XEZIM_BIN")
                .env("PATH", &b.0)
                .args([
                    "cosim",
                    "a.sp",
                    source,
                    "--top",
                    "dut",
                    "--connect",
                    "map.json",
                    "--digital-backend",
                    backend,
                    "--tick",
                    "100fs",
                    "--no-wave",
                ])
                .output()
                .unwrap();
            assert!(!output.status.success());
            assert_eq!(b.read("selected").trim(), name);
            fs::remove_file(b.0.join("selected")).unwrap();
        }
        fs::remove_file(b.0.join(format!("zams-{program}"))).unwrap();
    }
}
