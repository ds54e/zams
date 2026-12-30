//! Characterization and the test-only mutation audit. Run the audit with the
//! Rust test filter `teeth`. All mutations are confined to private deck copies.
#![forbid(unsafe_code)]

#[path = "../support/cace_limits.rs"]
mod cace_limits;
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{fs, path::PathBuf, process::Command};

struct Fixture(PathBuf);

impl Fixture {
    fn new(deck: &str) -> Self {
        let dir = Self(test_dir::create("characterization"));
        dir.write("dut.sp", deck);
        dir
    }

    fn write(&self, name: &str, text: &str) {
        fs::write(self.0.join(name), text).unwrap();
    }

    fn run(&self, args: &[&str], code: i32) -> (String, String) {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(code), "{args:?} {output:?}");
        (
            String::from_utf8(output.stdout).unwrap(),
            String::from_utf8(output.stderr).unwrap(),
        )
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

const SUPPLY: &str = "supply
.param supply=5 offset=1 process=0
.temp -5 50
V1 out 0 {supply+offset+temper+process}
R1 out 0 1k
.tran 1n 2n
.meas tran level find v(out) at=2n
.end";

#[test]
fn pvt_cartesian_sweep_is_ordered_and_bit_exact() {
    let f = Fixture::new(SUPPLY);
    f.write("SS.sp", &SUPPLY.replace("process=0", "process=3"));
    let run = |n| {
        f.run(
            &[
                "study",
                "sim",
                "--corner",
                "TT=dut.sp",
                "--corner",
                "SS={corner}.sp",
                "--temp",
                "-40,27",
                "--temp",
                "125",
                "--set",
                "Supply=1,2",
                "--set",
                "offset=10",
                "--jobs",
                n,
                "--threads",
                n,
                "--json-out",
                "-",
            ],
            0,
        )
        .0
    };
    let serial = run("1");
    assert_eq!(serial, run("4"), "1T and 4T must agree at 0 ULP");
    let report = json::parse(&serial);
    let corners = report["corners"].array();
    assert_eq!(corners.len(), 2);
    for (corner, (name, process)) in corners.iter().zip([("TT", 0.), ("SS", 3.)]) {
        assert_eq!(corner["name"].string(), name);
        let runs = corner["runs"].array();
        assert_eq!(runs.len(), 6);
        for (i, row) in runs.iter().enumerate() {
            let temp = [-40., 27., 125.][i / 2];
            let supply = [1., 2.][i % 2];
            assert_eq!(row["coordinates"]["temp"].number(), temp);
            assert_eq!(row["coordinates"]["supply"].number(), supply);
            assert_eq!(
                row["measurements"]["level"].number(),
                temp + supply + 10. + process
            );
        }
    }
    assert_eq!(fs::read_to_string(f.0.join("dut.sp")).unwrap(), SUPPLY);
}

#[test]
fn scalar_overrides_replace_deck_axes_and_reject_bad_values() {
    let f = Fixture::new(&SUPPLY.replace(".temp", ".step param supply list 7 8\n.temp"));
    let flags = [
        "--temp",
        "25",
        "--set",
        "supply=1500m",
        "--set",
        "offset=10",
    ];
    let sim = f
        .run(
            &[&["sim", "dut.sp", "--json-out", "-"][..], &flags].concat(),
            0,
        )
        .0;
    assert_eq!(
        json::parse(&sim)["runs"].array()[0]["measurements"]["level"].number(),
        36.5
    );
    let dc = f
        .run(
            &[&["dc", "dut.sp", "--probe", "v(out)"][..], &flags].concat(),
            0,
        )
        .0;
    assert_eq!(dc.trim(), "v(out)\n36.5");
    let batch = f.run(&[&["dut.sp", "--json"][..], &flags].concat(), 0).0;
    assert_eq!(
        json::parse(&batch)["runs"].array()[0]["measurements"]["level"].number(),
        36.5
    );
    for (key, value) in [
        ("--temp", "-273.15"),
        ("--temp", "NaN"),
        ("--temp", "1,,2"),
        ("--set", "x"),
        ("--set", "=1"),
        ("--set", "x=Inf"),
        ("--set", "x=1\n.end"),
    ] {
        let (out, err) = f.run(&["sim", "dut.sp", key, value, "--json-out", "-"], 3);
        assert!(
            json::parse(&out)["exit_code"].number() == 3. && err.contains(key),
            "{err}"
        );
    }
}

#[test]
fn set_uses_spice_scalars_and_requires_a_parameter_or_reference() {
    let f = Fixture::new("supply\nV1 out 0 {vdd}\nR1 out 0 1k\n.end");
    let run = |pair: &str, code| f.run(&["dc", "dut.sp", "--set", pair, "--probe", "v(out)"], code);
    for literal in ["1000a", "1A"] {
        let (out, err) = run(&format!("vdd={literal}"), 3);
        assert!(
            out.is_empty()
                && err.contains("--set")
                && err.contains("ambiguous")
                && err.contains(literal)
                && err.contains("1amp"),
            "{err}"
        );
    }
    for (literal, expected) in [
        ("1e-15", 1e-15),
        ("1amp", 1.),
        ("1mA", 1e-3),
        ("1k", 1e3),
        ("1u", 1e-6),
    ] {
        let (out, _) = run(&format!("VDD={literal}"), 0);
        assert_eq!(
            out.lines().last().unwrap().parse::<f64>().unwrap(),
            expected
        );
    }
    f.write(
        "dut.sp",
        "supply\n.param vdd=1\nV1 vddd 0 {vdd}\nR1 vddd out 1k\nR2 out 0 1k\n.end",
    );
    let (out, err) = run("vddd=5", 3);
    assert!(
        out.is_empty() && err.contains("--set") && err.contains("vddd"),
        "{err}"
    );
}

#[test]
fn set_selects_conditional_output_cards() {
    for output in [".save", ".print tran"] {
        let f = Fixture::new(&format!(
            "Conditional outputs
.param q=0
V1 a 0 {{supply}}
R1 a o 1k
R2 o 0 1k
.tran 1n 1n
.if (q==1)
{output} v(o)
.else
{output} v(a)
.endif
.end"
        ));
        let run = |flag, code| f.run(&["sim", "dut.sp", "--set", "supply=2", "--set", flag], code);
        for (flag, column, value) in [("q=1", "v(o)", 1.), ("q=0", "v(a)", 2.)] {
            let csv = run(flag, 0).0;
            let (header, row) = csv.trim().split_once('\n').unwrap();
            assert_eq!(header, format!("time_s,{column}"));
            assert_eq!(
                row.split_once(',').unwrap().1.parse::<f64>().unwrap(),
                value
            );
        }
        assert!(run("q=0,1", 3)
            .1
            .contains("conditional output cards change"));
        assert!(run("missing=1", 3).1.contains("unknown --set parameter"));
    }
}

#[test]
fn set_preserves_a_same_named_independent_source_sweep() {
    let f = Fixture::new(
        "separate namespaces
.param V2=1000
V2 out 0 1
R1 out 0 {V2}
.step V2 list 1 2
.end",
    );
    let run = |probe| {
        f.run(&["dc", "dut.sp", "--set", "V2=2000", "--probe", probe], 0)
            .0
    };
    assert_eq!(run("v(out)"), "v2,v(out)\n1,1\n2,2\n");
    assert_eq!(run("i(V2)"), "v2,i(v2)\n1,-0.0005\n2,-0.001\n");
}

#[test]
fn set_resolves_bare_steps_against_active_sources() {
    let f = Fixture::new(
        "source only in the alternate case
.param V2=9
.step V2 list 1 2
.if 0
V2 supply 0 5
.endif
V1 out 0 {V2}
R1 supply 0 1k
.alter included
.if 1
.include source.inc
.endif
.end",
    );
    f.write("source.inc", "V2 supply 0 5");
    let run = |probe| {
        f.run(&["dc", "dut.sp", "--set", "V2=7", "--probe", probe], 0)
            .0
    };
    assert_eq!(run("v(out)"), "alter,v2,v(out)\n0,,7\n1,1,7\n1,2,7\n");
    assert_eq!(run("v(supply)"), "alter,v2,v(supply)\n0,,0\n1,1,1\n1,2,2\n");
}

#[test]
fn set_preserves_a_source_sweep_selected_at_a_later_deck_point() {
    let f = Fixture::new(
        "guarded source
.param V2=1000
.step param mode list 0 1
.if mode == 1
.include hot.inc
.endif
R1 out 0 {V2}
.step V2 list 1 2
.end",
    );
    f.write("hot.inc", "V2 out 0 5");
    let (out, _) = f.run(
        &["dc", "dut.sp", "--set", "V2=2000", "--probe", "v(out)"],
        0,
    );
    assert_eq!(out, "mode,v2,v(out)\n0,1,0\n0,2,0\n1,1,1\n1,2,2\n");
}

#[test]
fn set_recognizes_a_reference_selected_at_a_later_cli_point() {
    let f = Fixture::new(
        "guarded reference
.param mode=0
.if mode == 1
.include hot.inc
.else
V1 out 0 0
.endif
.end",
    );
    f.write("hot.inc", "V1 out 0 {gain}");
    let args = [
        "dc", "dut.sp", "--probe", "v(out)", "--set", "mode=0,1", "--set", "gain=3",
    ];
    assert_eq!(f.run(&args, 0).0, "mode,v(out)\n0,0\n1,3\n");
    let (out, err) = f.run(&[&args[..], &["--set", "bogus=3"]].concat(), 3);
    assert!(
        out.is_empty() && err.contains("unknown --set parameter \"bogus\""),
        "{err}"
    );
}

#[test]
fn set_rejects_analysis_and_source_keywords_as_parameters() {
    let f = Fixture::new(include_str!("../schema_v1/bridge.sp"));
    for name in ["lin", "dc", "ac"] {
        let pair = format!("{name}=1,2");
        let (out, err) = f.run(&["ac", "dut.sp", "--set", &pair, "--probe", "v(a)"], 3);
        assert!(
            out.is_empty() && err.contains(&format!("unknown --set parameter {name:?}")),
            "{err}"
        );
    }
}

#[test]
fn set_recognizes_only_selected_include_declarations_and_expressions() {
    let f = Fixture::new(
        "guarded parameters
.if 1
.include values.inc
.else
.param inactive=1
.endif
.end",
    );
    f.write(
        "values.inc",
        ".param bias=1\n.if bias>1\nV1 out 0 {bias+trim}\n.else\nV1 out 0 0\n.endif",
    );
    let (out, _) = f.run(
        &[
            "dc", "dut.sp", "--probe", "v(out)", "--set", "bias=2", "--set", "trim=3,4",
        ],
        0,
    );
    assert_eq!(out, "trim,v(out)\n3,5\n4,6\n");
    let (_, err) = f.run(&["dc", "dut.sp", "--set", "inactive=2"], 3);
    assert!(
        err.contains("unknown --set parameter \"inactive\""),
        "{err}"
    );
}

#[test]
fn set_recognizes_included_parameters_and_unambiguous_step_declarations() {
    let f = Fixture::new("included\n.include values.inc\nV1 out 0 {bias+trim+gain}\n.end");
    f.write(
        "values.inc",
        ".param bias=1\n.step param trim list 1 2\n.step gain list 3 4",
    );
    let (out, _) = f.run(
        &[
            "dc", "dut.sp", "--probe", "v(out)", "--set", "bias=2", "--set", "trim=3", "--set",
            "gain=4",
        ],
        0,
    );
    assert_eq!(out, "v(out)\n9\n");
}

#[test]
fn scalar_temp_wins_in_every_alter_and_keeps_nominal_temperature() {
    let f = Fixture::new(
        "temperature override
.temp 5 10
.option temp=60 tnom=25
V1 out 0 {temper}
I1 0 ref 1
R1 ref 0 100 tc1=0.01
.alter hot
.options temp=85 tnom=30
.alter cold
.option temp = -40 tnom = 0
.end",
    );
    let run = |probe| {
        f.run(&["dc", "dut.sp", "--temp", "25", "--probe", probe], 0)
            .0
    };
    assert_eq!(run("v(out)"), "alter,v(out)\n0,25\n1,25\n2,25\n");
    // At 1 A the measured voltage equals 100 * (1 + 0.01 * (25 - tnom)).
    assert_eq!(run("v(ref)"), "alter,v(ref)\n0,100\n1,95\n2,125\n");
}

fn field(table: &json::Json, row: usize, name: &str) -> f64 {
    let index = table["columns"]
        .array()
        .iter()
        .position(|s| s.string() == name)
        .unwrap();
    table["rows"].array()[row].at(index)
}

#[test]
fn yield_gate_uses_each_corners_joint_yield_and_publishes_failures() {
    let f = Fixture::new(SUPPLY);
    let run = |pct, threads, code| {
        f.run(
            &[
                "mc",
                "dut.sp",
                "--runs",
                "32",
                "--probe",
                "v(out)",
                "--temp",
                "-40,27",
                "--set",
                "supply=2",
                "--spec",
                "v(out) > 0",
                "--spec",
                "v(out) < 31",
                "--min-yield",
                pct,
                "--format",
                "json",
                "--threads",
                threads,
            ],
            code,
        )
    };
    run("0", "1", 0);
    let (report, err) = run("99.5", "1", 1);
    assert!(err.contains("--min-yield"), "{err}");
    assert_eq!(report, run("99.5", "4", 1).0);
    let table = json::parse(&report);
    assert_eq!(table["rows"].array().len(), 2);
    for i in 0..2 {
        assert_eq!(field(&table, i, "min_yield_pct"), 99.5);
        assert_eq!(field(&table, i, "spec_2_yield"), 1.);
        assert_eq!(field(&table, i, "yield"), i as f64);
    }
    let (csv, _) = f.run(
        &[
            "mc",
            "dut.sp",
            "--temp",
            "27",
            "--runs",
            "4",
            "--probe",
            "v(out)",
            "--spec",
            "v(out) >= 33",
            "--min-yield",
            "100",
        ],
        0,
    );
    assert!(csv.lines().next().unwrap().ends_with("yield,min_yield_pct"));
    assert!(csv.trim().ends_with(",1,100"));
}

#[test]
fn exact_joint_threshold_passes_but_a_fraction_more_fails() {
    let f = Fixture::new(SUPPLY);
    let run = |pct, code| {
        let (report, _) = f.run(
            &[
                "mc",
                "dut.sp",
                "--temp",
                "25",
                "--source",
                "V1",
                "--mean",
                "0",
                "--sigma",
                "1",
                "--runs",
                "20",
                "--probe",
                "v(out)",
                "--spec",
                "v(out) > -1",
                "--spec",
                "v(out) < 1",
                "--min-yield",
                pct,
                "--format",
                "json",
            ],
            code,
        );
        let table = json::parse(&report);
        assert_eq!(field(&table, 0, "spec_1_passed"), 19.);
        assert_eq!(field(&table, 0, "spec_2_passed"), 17.);
        assert_eq!(field(&table, 0, "passed"), 16.);
    };
    run("80", 0);
    run("80.01", 1);
}

#[test]
fn invalid_yield_gate_is_a_usage_error() {
    let f = Fixture::new(SUPPLY);
    for pct in ["-0.1", "100.01", "NaN", "inf", "bogus", ""] {
        let (out, err) = f.run(
            &[
                "mc",
                "dut.sp",
                "--runs",
                "1",
                "--spec",
                "v(out) >= 0",
                "--min-yield",
                pct,
            ],
            2,
        );
        assert!(out.is_empty() && err.contains("--min-yield"), "{err}");
    }
    let (out, err) = f.run(&["mc", "dut.sp", "--runs", "1", "--min-yield", "50"], 2);
    assert!(out.is_empty() && err.contains("--spec"));
}

#[test]
fn oversized_grids_fail_before_expansion() {
    let f = Fixture::new("");
    for (cmd, card, extra) in [
        ("sim", ".tran 1p 100", &[][..]),
        ("sim", ".tran 1p 200u", &[]),
        // The invalid third case must never be elaborated once the second
        // would exceed the shared budget.
        (
            "dc",
            ".step param x 1 600000 1\n.alter second\n.alter third\n.step param y 0 1 0",
            &[],
        ),
        ("sim", ".tran 1 100 0 1p", &[]),
        ("mc", ".dc V1 0 10 1p", &["--analysis", "dc", "--runs", "5"]),
        ("dc", ".param inc=1p\n.step param x 0 1 {inc}", &[]),
        ("dc", ".step dec x 1 100 1000000000", &[]),
        ("dc", ".step x 1 2000 1\n.step y 1 2000 1", &[]),
        ("dc", ".dc V1 0 10 1p", &[]),
        ("dc", ".dc V1 0 2000 1 V2 0 2000 1", &[]),
        ("ac", ".ac lin 1000000000 1 10", &[]),
        ("ac", ".ac dec 100000000 1 100", &[]),
        (
            "ac",
            "",
            &["--start", "1", "--stop", "10", "--points", "1000000000"],
        ),
        ("mc", "", &["--runs", "1000000000"]),
        ("mc", ".temp 25 50", &["--runs", "600000"]),
    ] {
        f.write(
            "dut.sp",
            &format!("bounded\nV1 out 0 1 AC 1\nV2 b 0 0\nR1 out 0 1k\n{card}\n.end"),
        );
        let (out, err) = f.run(
            &[&[cmd, "dut.sp", "--probe", "v(out)"][..], extra].concat(),
            if cmd == "mc" && card.is_empty() { 2 } else { 3 },
        );
        assert!(
            out.is_empty() && err.len() < 512 && err.contains("point limit"),
            "{card} {err}"
        );
    }
}

#[test]
fn live_dc_rejects_oversized_ranges_and_lists_before_solving() {
    let f = Fixture::new("");
    for sweep in [
        "0 1000000 1".into(),
        "0 1000 1 V2 0 1000 1".into(),
        format!("list {{undefined}} {}", "0 ".repeat(1_000_000)),
    ] {
        f.write(
            "dut.sp",
            &format!("bounded\nV1 out 0 1\nV2 b 0 0\nR1 out 0 1k\n.dc V1 {sweep}\n.end"),
        );
        let (out, err) = f.run(&["why", "--live", "--netlist", "dut.sp"], 4);
        assert!(
            out.is_empty() && err.contains("point limit"),
            "{}",
            &err[..err.len().min(512)]
        );
    }
}

const RC: &str = "charge
.param drive=1
V1 in 0 {drive}
R1 in out 1k
C1 out 0 1n ic=0
.tran 5n 1u uic
.meas tran level find v(out) at=1u
.end";

#[test]
fn teeth_check_and_mc_reject_both_directions_of_each_mutation() {
    // Vout at one nominal time constant is 1-exp(-1) V.
    let f = Fixture::new(RC);
    f.write("gate.json",r#"{"schema_version":2,"cases":[{"name":"charge","netlist":"dut.sp","meas":[{"name":"level","min":0.627,"max":0.637}]}]}"#);
    let audit = |code| {
        let (report, err) = f.run(&["check", "--manifest", "gate.json", "--json"], code);
        if code == 0 {
            assert!(report.contains(r#""status":"PASS""#));
        } else {
            assert!(
                report.contains(r#""status":"FAIL""#) && err.contains("outside"),
                "{err}"
            );
        }
        let (report, _) = f.run(
            &[
                "mc",
                "dut.sp",
                "--analysis",
                "tran",
                "--runs",
                "4",
                "--spec",
                "level >= 0.627",
                "--spec",
                "level <= 0.637",
                "--min-yield",
                "100",
                "--format",
                "json",
            ],
            code,
        );
        let table = json::parse(&report);
        assert_eq!(field(&table, 0, "converged"), 4.);
        assert_eq!(field(&table, 0, "unresolved"), 0.);
        assert_eq!(field(&table, 0, "yield"), if code == 0 { 1. } else { 0. });
    };
    audit(0);
    for factor in [0.95, 1.05] {
        for (nominal, altered) in [
            ("drive=1", format!("drive={factor}")),
            ("1k", format!("{factor}k")),
            ("1n", format!("{factor}n")),
            ("{drive}", format!("{{drive*{factor}}}")),
        ] {
            f.write("dut.sp", &RC.replace(nominal, &altered));
            audit(1);
        }
    }
}

#[test]
fn teeth_cace_ota_limits_detect_resistor_capacitor_and_input_step_mutations() {
    const OTA: &str = include_str!("../../../../integrations/cace/ota_tb.spice");
    let f = Fixture::new(OTA);
    for (mode, name, check, original, value, unit) in [
        (
            "ac",
            "dc_gain",
            cace_limits::gain_ok as fn(f64) -> bool,
            "1meg",
            1.,
            "meg",
        ),
        ("ac", "gbw", cace_limits::gbw_ok, "10p", 10., "p"),
        (
            "sim",
            "settled",
            cace_limits::settled_ok,
            "pulse(0 100u",
            100.,
            "u",
        ),
    ] {
        for factor in [1., 0.95, 1.05] {
            let prefix = if mode == "sim" { "pulse(0 " } else { "" };
            let mutated = OTA.replacen(original, &format!("{prefix}{}{unit}", value * factor), 1);
            f.write("dut.sp", &mutated);
            let (_, log) = f.run(&[mode, "dut.sp"], 0);
            let value: f64 = log
                .lines()
                .find_map(|line| line.strip_prefix(&format!("{name} = ")))
                .unwrap()
                .parse()
                .unwrap();
            assert!(value.is_finite());
            assert_eq!(
                check(value),
                factor == 1.,
                "{name} factor {factor} returned {value}"
            );
        }
    }
}
